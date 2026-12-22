"""Is an eclipsing system already known? 5 EB catalogues (each with a positive control), VSX, Gaia DR4 EB + classifier + planetary-transit tables, TOI/CTOI lists.
usage: known_check.py list.csv ticmap.csv out.csv   (list needs source_id; run from worktree root)"""
import sys,re,subprocess,requests,pandas as pd,os
from concurrent.futures import ThreadPoolExecutor
d=pd.read_csv(sys.argv[1]).drop_duplicates('source_id').set_index('source_id'); T=pd.read_csv('moonshot/selflens/targets_front.csv').set_index('source_id'); M=pd.read_csv(sys.argv[2]).drop_duplicates('gaia').set_index('gaia').tic; I=list(d.index)
def vz(g):
    s=subprocess.run(['python','moonshot/tools/eb_catalogs.py',str(T.ra[g]),str(T.dec[g])],capture_output=True,text=True).stdout; m=re.findall(r'(\S+): control .*?-> (\d+) rows \| target -> (\d+) rows',s); v='fail'
    for _ in range(3):
        try: x=requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params={'-source':'B/vsx/vsx','-c':f'{T.ra[g]} {T.dec[g]:+}','-c.rs':'5','-out':'Name,Type,Period'},timeout=60).text; v=';'.join(' '.join(l.split()) for l in [l for l in x.splitlines() if l and l[0]!='#'][3:]); break
        except Exception: pass
    return g,len(m)==5 and all(int(c) for _,c,_ in m),'+'.join(n for n,_,t in m if int(t)),v
with ThreadPoolExecutor(6) as ex: R=list(ex.map(vz,I))
o=pd.DataFrame(R,columns=['source_id','ctrl_ok','ebcat','vsx']).set_index('source_id'); o['tic']=M.reindex(o.index).astype('Int64')
toi=pd.read_csv('moonshot/gaia_transits/data/toi.txt',sep='|',low_memory=False); cto=pd.read_csv('moonshot/gaia_transits/data/ctoi.txt',sep='|',low_memory=False); o['toi']=[','.join(map(str,toi.TOI[toi['TIC ID']==t]))+','.join('C'+str(x) for x in cto.CTOI[cto['TIC ID']==t]) if pd.notna(t) else '' for t in o.tic]
def gq(a): tab,out=a; f=f'../.moonshot-local/kc_{out}_{os.getpid()}.csv'; os.path.exists('moonshot/'+f) and os.remove('moonshot/'+f); subprocess.run(['python','hidden_wd/gaia_async.py',f,f"SELECT * FROM gaiadr4.{tab} WHERE source_id IN ({','.join(map(str,I))})"],cwd='moonshot',capture_output=True); return pd.read_csv('moonshot/'+f) if os.path.exists('moonshot/'+f) else None
with ThreadPoolExecutor(3) as ex: E,C,P=ex.map(gq,(('vari_eclipsing_binary','eb'),('vari_classifier_result','cl'),('vari_planetary_transit','pt')))
print('gaia tables ok',[x is not None for x in (E,C,P)]); k=[c for c in C if 'class_name' in c][0]; o['dr4_eb']=o.index.isin(E.source_id); o['dr4_class']=C.groupby('source_id')[k].first().reindex(o.index).fillna(''); o['dr4_transit']=o.index.isin(P.source_id)
o['new']=o.ctrl_ok&(o.ebcat=='')&(o.vsx=='')&(o.toi=='')&~o.dr4_eb&~o.dr4_transit&~o.dr4_class.str.contains('ECL'); o=o.join(d,how='left'); o.to_csv(sys.argv[3]); print(len(o),'checked, controls ok',int(o.ctrl_ok.sum()),'vsx fails',(o.vsx=='fail').sum(),'| in none:',int(o.new.sum()))
