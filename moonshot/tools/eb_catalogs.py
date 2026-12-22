"""Cone search in eclipsing-binary catalogues (VizieR CfA mirror), always with a positive control drawn from each catalogue.
usage: eb_catalogs.py ra dec [radius_arcsec]"""
import sys,requests
from concurrent.futures import ThreadPoolExecutor
U='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'; ra,dec=map(float,sys.argv[1:3]); rad=sys.argv[3] if len(sys.argv)>3 else '20'
def rows(src,**kw):
    r=requests.get(U,params={'-source':src,'-out.add':'_RAJ2000,_DEJ2000','-out.max':'5',**kw},timeout=50).text
    L=[l for l in r.splitlines() if l.strip() and not l.startswith('#')]
    i=next((k for k,l in enumerate(L) if set(l.strip())<=set('-\t ')),None)
    return ([dict(zip(L[0].split('\t'),l.split('\t'))) for l in L[i+1:]] if i is not None else []),r
def cone(src,a,d): return rows(src,**{'-c':f'{a} {d:+f}','-c.rs':rad})[0]
def one(src):
    try:
        s,raw=rows(src)
        if not s: return f'{src}: NO SAMPLE ROW, unusable: '+' '.join(raw.split())[-150:]
        a,d=float(s[0]['_RAJ2000']),float(s[0]['_DEJ2000']); return f'{src}: control ({a},{d}) -> {len(cone(src,a,d))} rows | target -> {len(cone(src,ra,dec))} rows {cone(src,ra,dec)[:1]}'
    except Exception as e: return f'{src}: ERROR {type(e).__name__} {str(e)[:120]}'
with ThreadPoolExecutor(5) as ex:
    for x in ex.map(one,['J/ApJS/258/16','I/358/veb','J/ApJS/279/50','J/A+A/691/A242','I/358/vclassre']): print(x)
