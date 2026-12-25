"""Summaries of the downloaded pages: last change, title, open-case wording, finder credits."""
import sys,os,re,html
from email.utils import parsedate_to_datetime as pd
d=sys.argv[1]; rows=[]
for l in open(os.path.join(d,'_urls.txt'),encoding='utf-8'):
    fn,u=l.rstrip('\n').split('\t')
    t=open(fn,encoding='utf-8',errors='replace').read()
    lm=open(fn+'.lm').read() if os.path.exists(fn+'.lm') else ''
    ti=re.search(r'<title>(.*?)</title>',t,re.S|re.I); ti=re.sub(r'\s+',' ',ti.group(1)).strip() if ti else ''
    x=re.sub(r'<(script|style).*?</\1>','',t,flags=re.S|re.I)
    x=re.sub(r'\s+',' ',html.unescape(re.sub(r'<[^>]+>',' ',x)))
    rows.append((pd(lm).strftime('%Y-%m-%d') if lm else '?',u.replace('https://sicherman.net/',''),ti,x))
rows.sort(reverse=True)
print('pages',len(rows),'changed in 2026:',sum(r[0].startswith('2026') for r in rows))
print('--- newest 70'); 
for r in rows[:70]: print(r[0],r[1],'|',r[2][:70],'|',len(r[3]))
