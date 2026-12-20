"""Separate source queries avoid losing a whole cone to an unavailable table."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import requests
import pandas as pd
from extend import CD, FAR, extras
from fetch import CACHE, OUT


def fetch_one(job):
    sid,ra,dec,cat=job
    name,columns={'eb':('J/MNRAS/506/2269/catalog','Source1,Source2,RA_ICRS,DE_ICRS'),
                  'wds':('B/wds/wds','WDS,Disc,RAJ2000,DEJ2000'),
                  'theia':('J/AJ/158/109','**')}[cat]
    f=OUT/f'checks/more_{sid}_{cat}.tsv'
    if f.exists():
        return
    try:
        if sid==FAR and cat=='eb' and (CACHE/'cd77_vizier.cfa.harvard.edu.tsv').exists():
            data=(CACHE/'cd77_vizier.cfa.harvard.edu.tsv').read_bytes()
        else:
            r=requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params={
                '-source':name,'-c':f'{ra:.8f} {dec:+.8f}','-c.rs':60,
                '-out.max':50,'-out':columns},timeout=45)
            r.raise_for_status()
            data=r.content
        s=data.decode('utf8')
        if '#Name: '+name not in s or 'error=' in s.lower() or 'truncated' in s.lower():
            print('invalid',sid,cat,s[-120:].encode('ascii','replace'),flush=True)
            return
        f.write_bytes(data)
        print('OK',sid,cat,len(data),flush=True)
    except requests.RequestException as exc:
        print('unavailable',sid,cat,str(exc)[:90],flush=True)


if __name__=='__main__':
    jobs=[]
    c=pd.read_csv(OUT/'checks/colors.csv').set_index('source_id')
    for sid in [FAR,CD]:
        for cat in ('eb','wds'):
            jobs.append((sid,c.at[sid,'ra'],c.at[sid,'dec'],cat))
    t=pd.read_csv(OUT/'matches.csv')
    ctrl=t[t.known5 & (t.wds_arcsec<5)].iloc[:1]
    for x in pd.concat([ctrl,extras()]).itertuples():
        jobs.append((x.primary,x.ra,x.dec,'eb'))
        if x.primary in set(ctrl.primary):
            jobs.append((x.primary,x.ra,x.dec,'wds'))
    with ThreadPoolExecutor(2) as executor:
        list(executor.map(fetch_one,jobs))
