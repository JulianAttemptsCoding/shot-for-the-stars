"""Parse Brouwer's mixed binary/ternary code table (23codes.html) into a CSV.
usage: python -I parse_mixed.py 23codes.html out.csv
N(m,n,d): m binary + n ternary coordinates, minimum distance d.
Colours on the page: red = later improvement, blue = revised (smaller) lower bound,
purple = Litjens 2018 SDP upper bound, black = Brouwer-Hamalainen-Ostergard-Sloane 1998."""
import sys, re, html, csv
src = open(sys.argv[1], encoding='utf8', errors='replace').read()
src = re.sub(r'(?s)<!--.*?-->', '', src)
secs = re.split(r'(?i)<h2><a name="d(\d+)">', src)
rows = []
for i in range(1, len(secs), 2):
    d = int(secs[i]); body = secs[i+1]
    for tab in re.findall(r'(?is)<table.*?</table>', body):
        trs = re.findall(r'(?is)<tr.*?</tr>', tab)
        ns = [int(x) for x in re.findall(r'(?is)<th>\s*(\d+)\s*</th>', trs[0])]
        for tr in trs[1:]:
            mm = re.search(r'(?is)<th>\s*(\d+)\s*</th>', tr)
            if not mm: continue
            m = int(mm.group(1))
            cells = re.findall(r'(?is)<td[^>]*>(.*?)(?=<td|</tr|$)', tr)
            for j, c in enumerate(cells):
                if j >= len(ns): break
                n = ns[j]
                c = c.replace('</td>', '')
                txt = html.unescape(re.sub(r'<[^>]+>', '', c)).strip().replace(' ', '')
                if not txt: continue
                parts = txt.split('-')
                lo_part = re.split(r'-', c, maxsplit=1)[0]
                col = re.search(r'color="(\w+)"', lo_part)
                lo = int(parts[0]); hi = int(parts[1]) if len(parts) > 1 and parts[1] else lo
                rows.append(dict(d=d, m=m, n=n, lower=lo, upper=hi, lower_colour=col.group(1) if col else 'black',
                                 gap=hi - lo, raw=txt))
with open(sys.argv[2], 'w', newline='', encoding='utf8') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
print(len(rows), 'cells,', sum(r['gap'] > 0 for r in rows), 'open')
