# 13_build_farm_invest.R
# Builds quarterly measures of actual farm investment / input use from two Stats NZ Infoshare downloads:
#   (1) Building consents by region, New Zealand, farm buildings (BLD468602): number, value ($, incl. GST)
#       and floor area of new farm buildings, value of alterations. Only "Actual" series are populated;
#       Infoshare's SA and trend columns are empty, so seasonality is handled at the estimation stage.
#   (2) Harmonised Trade - Imports (quarterly): Fertilizers (HS ch. 31) and Tractors (HS 8701), CIF value,
#       by country group. There is no all-countries total, and the groups overlap.
# Infoshare saves .xls as HTML; R/html_table_to_csv.py converts them to the CSVs read here:
#   python -I R/html_table_to_csv.py data/raw_new/<file>.xls data/raw_new/<file>.csv
#
# Country aggregation for imports. Groups supplied: APEC, ASEAN, Asia, EU, GCC, OECD, South America.
# Overlaps: ASEAN is inside Asia; APEC includes 7 ASEAN members, China, Japan, Korea, Chile, Peru;
# OECD includes 22 EU members, Japan, Korea, Chile, Colombia. Without country detail, inclusion-exclusion
# is impossible, so we sum groups that are mutually disjoint. Data check: Asia < ASEAN + GCC in 63% of
# fertiliser quarters, so Stats NZ's "Asia" excludes the Gulf states. Disjoint candidates:
#   A  Asia + EU + GCC + South America
#   B  APEC + EU + GCC            (no APEC member is in the EU or GCC)
#   E  OECD + ASEAN + GCC         (no ASEAN or GCC member is in the OECD)
# Each is a lower bound on total imports; the largest is the best proxy.
#   Fertiliser: B is largest in 80% of quarters (covers China, Russia, Australia, US, Canada, ASEAN,
#               Gulf, EU; misses Morocco, India, Belarus, UK). E kept as the alternative.
#   Tractors:   E is largest in every quarter (covers Japan, Korea, US, UK, Turkey, EU, Australia;
#               misses China and India). B kept as the alternative.
# The aggregations' quarterly log changes correlate 0.96 (fertiliser) and 0.98 (tractors), so the
# choice matters for levels, not for dynamics.

suppressWarnings(num <- function(x) suppressWarnings(as.numeric(gsub(",", "", x))))

# ---- (1) farm building consents -------------------------------------------------------------
r  <- read.csv(file.path("data", "raw_new", "statsnz_farm_building_consents_BLD468602.csv"),
               header = FALSE, colClasses = "character")
nc <- ncol(r)
lab <- apply(sapply(4:6, function(i) unlist(r[i, 1:(nc - 1)])), 1, paste, collapse = "|")  # header rows lack the stub cell
col <- function(l) { j <- which(lab == l); stopifnot(length(j) == 1); j + 1 }
d  <- r[grepl("^\\d{4}Q\\d$", r[, 1]), ]
fb <- data.frame(quarter = sub("Q", " Q", d[, 1]),
                 fb_n_new     = num(d[, col("New|Actual|Number")]),
                 fb_val_new   = num(d[, col("New|Actual|Value")]) / 1e6,
                 fb_floor_new = num(d[, col("New|Actual|Floor area")]) / 1e3,
                 fb_val_alt   = num(d[, col("Altered|Actual|Value")]) / 1e6,
                 fb_val_tot   = num(d[, col("New plus altered|Actual|Value")]) / 1e6)
stopifnot(all(abs(fb$fb_val_tot - fb$fb_val_new - fb$fb_val_alt) < 1e-5, na.rm = TRUE))

# ---- (2) imports of fertiliser and tractors -------------------------------------------------
r  <- read.csv(file.path("data", "raw_new", "statsnz_hs_imports_fert_tractors.csv"),
               header = FALSE, colClasses = "character")
nc <- ncol(r)
grp  <- unlist(r[2, 2:nc]); prod <- unlist(r[3, 1:(nc - 1)]); meas <- unlist(r[4, 1:(nc - 1)])
d  <- r[grepl("^\\d{4}Q\\d$", r[, 1]), ]
short <- c("A.P.E.C. Member Countries" = "APEC", "A.S.E.A.N. Member Countries" = "ASEAN", "Asia" = "Asia",
           "European Union Member Countries" = "EU", "Gulf Cooperation Council (GCC)" = "GCC",
           "O.E.C.D Member Countries" = "OECD", "South America" = "SthAm")
stopifnot(all(grp %in% names(short)))
imp <- function(p) { m <- sapply(names(short), function(g)
  num(d[, 1 + which(grp == g & grepl(p, prod) & meas == "Cost including insurance and freight")]))
  colnames(m) <- short; m / 1e6 }
fe <- imp("^Fertilizers"); tr <- imp("^Tractors")
combo <- function(m, g) rowSums(m[, g, drop = FALSE])
B <- c("APEC", "EU", "GCC"); E <- c("OECD", "ASEAN", "GCC"); A <- c("Asia", "EU", "GCC", "SthAm")
im <- data.frame(quarter = sub("Q", " Q", d[, 1]),
                 fert_cif = combo(fe, B), fert_cif_alt = combo(fe, E), fert_cif_A = combo(fe, A),
                 trac_cif = combo(tr, E), trac_cif_alt = combo(tr, B), trac_cif_A = combo(tr, A))

# ---- (3) farm expense price index, fertiliser (Stats NZ FPI, base Dec 2013 = 1000) ------------
# "Fertiliser, lime and seeds" (all farms) runs from 1982; fertiliser alone only from 2013Q4.
r  <- read.csv(file.path("data", "raw_new", "statsnz_farm_expense_price_FPI436001.csv"),
               header = FALSE, colClasses = "character")
hd <- unlist(r[2, ])
d  <- r[grepl("^\\d{4}Q\\d$", r[, 1]), ]
fp <- data.frame(quarter   = sub("Q", " Q", d[, 1]),
                 fpi_fls   = num(d[, which(hd == "All farms - Fertiliser, lime and seeds")]),
                 fpi_fert  = num(d[, which(hd == "All farms - Fertiliser")]),
                 fpi_all   = num(d[, which(hd == "All farms - ALL INPUTS INCLUDING LIVESTOCK")]))
stopifnot(ncol(fp) == 4, !anyNA(fp$fpi_fls[fp$quarter >= "1999 Q1"]))

# ---- merge and save ---------------------------------------------------------------------------
fi <- merge(merge(fb, im, by = "quarter", all = TRUE), fp, by = "quarter", all.x = TRUE)
fi <- fi[order(fi$quarter), ]
fi <- fi[fi$quarter >= "1999 Q1", ]
write.csv(fi, file.path("data", "farm_invest.csv"), row.names = FALSE)

w  <- fi[fi$quarter >= "2000 Q1" & fi$quarter <= "2025 Q4", ]
yr <- substr(w$quarter, 1, 4)
ann <- rowsum(w[, c("fb_n_new", "fb_val_tot", "fb_floor_new", "fert_cif", "fert_cif_alt", "trac_cif", "trac_cif_alt")], yr)
cat("Annual totals ($m; floor area 000 m2):\n")
print(round(ann[as.character(c(2000, 2005, 2008, 2010, 2015, 2020, 2022, 2024, 2025)), ], 1))
big <- function(cs) round(colMeans(cs == apply(cs, 1, max)), 2)
cat("\nShare of quarters each disjoint aggregation is largest (2000-2025):\n")
cat("  fertiliser B/E/A:", big(w[, c("fert_cif", "fert_cif_alt", "fert_cif_A")]), "\n")
cat("  tractors   E/B/A:", big(w[, c("trac_cif", "trac_cif_alt", "trac_cif_A")]), "\n")
lc <- function(a, b) round(cor(diff(log(a)), diff(log(b))), 3)
cat(sprintf("corr of q/q log changes, main vs alternative: fertiliser %.3f, tractors %.3f\n",
            lc(w$fert_cif, w$fert_cif_alt), lc(w$trac_cif, w$trac_cif_alt)))
cat(sprintf("Wrote data/farm_invest.csv: %d rows, %s to %s\n", nrow(fi), fi$quarter[1], fi$quarter[nrow(fi)]))
