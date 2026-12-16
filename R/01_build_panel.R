# 01_build_panel.R
# Merge Sophie Coley's dissertation spreadsheets into one tidy quarterly panel.
# Source files are read-only; output is data/panel.csv.
#
# Notes
# - All files share the same quarters (2000Q1-2025Q4, 104 obs) and the same CPU
#   series (differences across files are < 1e-7, i.e. rounding).
# - macro_data_Agconfidence.xlsx stores the CPI *index level*, which the original
#   business-confidence script used as a control. We take inflation from
#   macro_data.xlsx for every model instead.
# - Phase B series (EPU, commodity prices, drought, ag-only GDP) are merged here
#   once supplied, from data/raw_new/.

suppressMessages(library(readxl))

RAW_DIR <- file.path("..", "final", "Climate Policy Dissertation")
stopifnot(dir.exists(RAW_DIR))

read_x <- function(f) {
  d <- as.data.frame(read_excel(file.path(RAW_DIR, f)))
  d[!is.na(d$quarter), , drop = FALSE]
}

base   <- read_x("macro_data.xlsx")
aff    <- read_x("macro_data_Agextension.xlsx")
lend   <- read_x("macro_data_Aglending.xlsx")
anz    <- read_x("macro_data_ANZAG.xlsx")
conf   <- read_x("macro_data_Agconfidence.xlsx")
covid  <- read_x("macro_data_COVID.xlsx")

for (x in list(aff, lend, anz, conf, covid)) {
  stopifnot(identical(x$quarter, base$quarter))
  stopifnot(max(abs(x$cpu - base$cpu)) < 1e-6)
}

panel <- data.frame(
  quarter      = base$quarter,
  year         = as.integer(substr(base$quarter, 1, 4)),
  qtr          = as.integer(substr(base$quarter, 7, 7)),
  cpu          = base$cpu,
  inv          = base$Investment_growth,      # private investment, QoQ %
  gdp          = base$gdp_growth,             # real GDP, QoQ %
  infl         = base$inflation,              # CPI inflation, QoQ %
  unemp        = base[["Unemployment rate"]],
  ocr          = base$ocr,
  aff          = aff$Agriculture,             # AFF real output, QoQ %
  aglend       = lend$Aglending,              # ag lending, QoQ %
  ag_conf      = conf[["Ag Confidence"]],     # ANZ ag business confidence (net %)
  ag_activity  = anz$AGActivity_Outlook,      # ANZ ag own-activity (net %)
  ag_invint    = anz$AGInvestment_Inentions,  # ANZ ag investment intentions (net %)
  ag_export    = anz$AGExport_Intentions,     # ANZ ag export intentions (net %)
  covid        = covid$Covid,
  cpi_level    = conf$cpi                     # replication of original confidence model ONLY
)

stopifnot(nrow(panel) == 104, !anyNA(panel))
stopifnot(abs(mean(panel$cpu)) < 1e-6, abs(sd(panel$cpu) - 1) < 1e-6)

dir.create("data", showWarnings = FALSE)
write.csv(panel, file.path("data", "panel.csv"), row.names = FALSE)
cat("Wrote data/panel.csv:", nrow(panel), "rows,", ncol(panel), "cols\n")

# =====================================================================================
# Phase B panel: adds EPU, ANZ commodity prices, sector GDP and the drought index.
# Rows run 2000Q1-2026Q2: regressors end 2025Q4 (CPU), but sector-GDP outcomes run to
# 2026Q2, so the extra rows supply leads y_{t+h} only (lp_la drops rows with NA regressors).
# =====================================================================================
NEW_DIR <- file.path("..", "final")
qlab <- function(y, q) sprintf("%d Q%d", y, q)

# --- sector GDP (Stats NZ, SA chain volume, QoQ %)
sg <- read.csv(file.path(NEW_DIR, "sector_gdp.csv"), check.names = FALSE)
sg <- sg[, c("quarter", "gdp_agriculture", "gdp_forestry", "gdp_fishing_aff_support", "gdp_mfg_food_beverage")]
names(sg) <- c("quarter", "gdp_ag", "gdp_forestry", "gdp_fish", "gdp_foodbev")

# --- ANZ commodity price indices (monthly) -> quarterly average -> log growth x 100
cp <- read.csv(file.path(NEW_DIR, "commodity prices.csv"), skip = 3, header = FALSE,
               check.names = FALSE, fileEncoding = "UTF-8-BOM")
mon <- match(sub("-.*", "", cp[, 1]), c("Jan","Feb","Mar","Apr","May","Jun","Jul","Aug","Sept","Oct","Nov","Dec"))
yy  <- as.integer(sub(".*-", "", cp[, 1])); yy <- ifelse(yy >= 50, 1900 + yy, 2000 + yy)
stopifnot(!anyNA(mon), !anyNA(yy))
cpm <- data.frame(year = yy, q = (mon - 1) %/% 3 + 1,
                  w_all = as.numeric(cp[, 2]),  w_dairy = as.numeric(cp[, 4]),   # world-price indices
                  n_all = as.numeric(cp[, 11]), n_dairy = as.numeric(cp[, 13]))  # NZD indices
cpq <- aggregate(cbind(w_all, w_dairy, n_all, n_dairy) ~ year + q, data = cpm, FUN = mean)
cpq <- cpq[order(cpq$year, cpq$q), ]
ncount <- aggregate(w_all ~ year + q, data = cpm, FUN = length)
cpq <- cpq[merge(cpq[, c("year","q")], ncount, sort = FALSE)$w_all == 3, ]   # complete quarters only
lg <- function(x) c(NA, 100 * diff(log(x)))
cpq <- data.frame(quarter = qlab(cpq$year, cpq$q),
                  dairy_w = lg(cpq$w_dairy), comm_w = lg(cpq$w_all),
                  dairy_n = lg(cpq$n_dairy), comm_n = lg(cpq$n_all))

# --- NZ EPU (news-based, monthly) -> quarterly average
ep <- as.data.frame(read_excel(file.path(NEW_DIR, "New_Zealand_EPU_Data (1).xlsx")))[, 1:3]
names(ep) <- c("year", "month", "epu"); ep <- ep[!is.na(ep$year), ]
ep$q <- (ep$month - 1) %/% 3 + 1
epq <- aggregate(epu ~ year + q, data = ep, FUN = mean)
epq <- epq[aggregate(epu ~ year + q, data = ep, FUN = length)$epu == 3, ]
epq <- data.frame(quarter = qlab(epq$year, epq$q), epu_raw = epq$epu)

# --- drought: ERA5 soil-dryness index, RBNZ AN2026 Fig. 3 (quarterly, extracted)
dr <- read.csv(file.path("data", "raw_new", "soil_dryness_RBNZ_AN2026_fig3.csv"))
dr <- data.frame(quarter = sub("Q", " Q", dr$quarter), drought_raw = dr$soil_dryness_z)

# --- assemble 2000Q1-2026Q2
grid <- expand.grid(q = 1:4, year = 2000:2026)
grid <- grid[!(grid$year == 2026 & grid$q > 2), ]
pb <- data.frame(quarter = qlab(grid$year, grid$q), year = grid$year, qtr = grid$q)
pb <- merge(pb, panel[, setdiff(names(panel), c("year", "qtr", "cpi_level"))], by = "quarter", all.x = TRUE)
for (x in list(sg, cpq, epq, dr)) pb <- merge(pb, x, by = "quarter", all.x = TRUE)
pb <- pb[order(pb$year, pb$qtr), ]
pb$covid[pb$year == 2026] <- 0          # no alert-level 3-4 quarters in 2026 (outcome-date control)
pb$y2020 <- as.numeric(pb$year == 2020)  # calendar-2020 indicator (alternative outcome-date control)

# standardise EPU (log) and drought over the 2000Q1-2025Q4 estimation sample
est <- pb$year <= 2025
z <- function(x) (x - mean(x[est])) / sd(x[est])
pb$epu     <- z(log(pb$epu_raw))
pb$drought <- z(pb$drought_raw)

stopifnot(nrow(pb) == 106, !anyNA(pb[est, ]))
write.csv(pb, file.path("data", "panel_b.csv"), row.names = FALSE)
cat("Wrote data/panel_b.csv:", nrow(pb), "rows (2000Q1-2026Q2),", ncol(pb), "cols\n")
