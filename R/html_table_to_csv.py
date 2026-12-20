import sys, csv, html.parser
class P(html.parser.HTMLParser):
    def __init__(s):
        super().__init__(); s.rows=[]; s.row=None; s.cell=None; s.span=1
    def handle_starttag(s, tag, attrs):
        if tag=='tr': s.row=[]
        elif tag in ('td','th'):
            s.cell=''; s.span=int(dict(attrs).get('colspan','1') or 1)
    def handle_endtag(s, tag):
        if tag in ('td','th') and s.row is not None:
            s.row += [' '.join(s.cell.split())]*s.span; s.cell=None
        elif tag=='tr' and s.row is not None:
            s.rows.append(s.row); s.row=None
    def handle_data(s, d):
        if s.cell is not None: s.cell += d
p=P(); p.feed(open(sys.argv[1], encoding='latin-1').read())
with open(sys.argv[2],'w',newline='',encoding='utf-8') as f: csv.writer(f).writerows(p.rows)
print(len(p.rows), 'rows; max cols', max(len(r) for r in p.rows))
