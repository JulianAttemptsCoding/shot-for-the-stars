"""Parse Brouwer's constant-weight code table (Andw.html) into a CSV.
usage: python -I parse_andw.py Andw.html out.csv
Each row: section, d, n, w, lower, upper, label(s), file link, cell background (yellow = first given there)."""
import sys, re, html, csv
src = open(sys.argv[1], encoding='utf8', errors='replace').read()
# split into sections at <h1>/<h3> headings
parts = re.split(r'(?i)(<h[1-3][^>]*>.*?</h[1-3]>)', src)
rows = []
head = ''
for p in parts:
    if re.match(r'(?i)<h[1-3]', p):
        head = re.sub(r'<[^>]+>', '', p).strip(); continue
    for tab in re.findall(r'(?is)<table.*?</table>', p):
        trs = re.findall(r'(?is)<tr.*?</tr>', tab)
        if not trs: continue
        cols = [re.sub(r'<[^>]+>', '', c).strip() for c in re.findall(r'(?is)<th[^>]*>(.*?)</th>', trs[0])]
        m = re.search(r'A\(n,(\d+),w\)', head) or re.search(r'A\(n,(\d+),(\d+)\)', head)
        for tr in trs[1:]:
            cells = re.findall(r'(?is)<(t[hd])([^>]*)>(.*?)</t[hd]>', tr)
            if not cells: continue
            first = re.sub(r'<[^>]+>', '', cells[0][2]).strip()
            for j, (tag, attr, body) in enumerate(cells[1:], start=1):
                link = re.search(r'href="([^"]+)"', body)
                sup = ' '.join(re.sub(r'<[^>]+>', '', s).strip() for s in re.findall(r'(?is)<sup>(.*?)</sup>', body))
                txt = html.unescape(re.sub(r'(?is)<sup>.*?</sup>', '', body))
                txt = re.sub(r'<[^>]+>', '', txt).strip()
                bg = re.search(r'(?i)bgcolor="?([#\w]+)', attr)
                rows.append(dict(section=head, colhead=cols[j] if j < len(cols) else '', rowhead=first,
                                 value=txt, label=sup, link=link.group(1) if link else '', bg=bg.group(1) if bg else ''))
with open(sys.argv[2], 'w', newline='', encoding='utf8') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
print(len(rows), 'cells')
