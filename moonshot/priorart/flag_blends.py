"""Add to every drafted ExoFOP comment a caution when the host has an imaging companion (<1.5", dmag<3) or observers call the spectrum composite/double-lined, and mark TOIs/CTOIs already covered in Badul's records."""
import re,html,pandas as pd
X='.moonshot-local/exofop/'; C=pd.read_csv(X+'download_stellarcomp.txt',sep='|',low_memory=False); C['s']=pd.to_numeric(C['Separation (arcsec)'],errors='coerce'); C['m']=pd.to_numeric(C['Delta Mag'],errors='coerce'); C=C[(C.s<1.5)&(C.m<3)]
B=C.sort_values('m').groupby('TIC ID').first()[['s','m','Filter']]
P={}
for l in open(X+'obs_all.txt',encoding='utf-8',errors='ignore').read().splitlines():
    p=l.split('|',6)
    if len(p)>6 and p[1].strip().isdigit(): P.setdefault(int(p[1]),[]).append(html.unescape(re.sub('<[^>]+>',' ',p[6])))
comp=lambda t: any(re.search(r'spectrum is composite|composite spectr|double-lined|SB2|double lined',x) and not re.search(r'not (a )?(composite|double-lined|SB2)',x) for x in P.get(t,[]))
import glob,os
bad=' '.join(open(f,encoding='utf-8',errors='ignore').read() for f in glob.glob('.moonshot-local/zen_sweep/24969301_RVEPH_cand*')+glob.glob('.moonshot-local/zen_sweep/24974694_*cand*')+glob.glob('.moonshot-local/zen_sweep/24988002_*cand*'))
print('controls: 2597 blend',220139435 in B.index,'| 3529 blend',326203952 in B.index,'| 4775 composite',comp(412521892),'| 6244 composite',comp(431216437),'| 7728 in Badul','7728.01' in bad)
for f,k,n in (('moonshot/toi_orbits/exofop_notes.csv','toi','exofop_note'),('moonshot/toi_orbits/exofop_notes_epoch.csv','toi','note'),('moonshot/ctoi_rv/exofop_notes_ctoi.csv','ctoi','note')):
    d=pd.read_csv(f,dtype={k:str}); d['blend']=[f'{B.s[t]:.2f}" dmag {B.m[t]:.1f} ({B.Filter[t]})' if t in B.index else '' for t in d.tic]; d['composite_per_observers']=[comp(t) for t in d.tic]; d['already_posted']=[('Badul 2026 (Zenodo)' if re.search(rf'(?<![\d.]){re.escape(x)}(?!\d)',bad) else '') for x in d[k]]
    base=d[n].str.replace(r' Caution: .*$','',regex=True); d[n]=[s+(' Caution: the host is blended ('+(b or 'composite spectrum')+'), so K and the companion mass are lower limits.' if b or c else '') for s,b,c in zip(base,d.blend,d.composite_per_observers)]; d.to_csv(f,index=False)
    print(f.split('/')[-1],len(d),'blend',(d.blend!='').sum(),'composite',d.composite_per_observers.sum(),'already posted',(d.already_posted!='').sum(),'| BD-labelled and blended:',d[k][d[n].str.contains('brown dwarf',case=False)&((d.blend!='')|d.composite_per_observers)].tolist())
q=pd.read_csv('moonshot/selflens/front_final.csv'); q=q[~q.listed_elsewhere]; print('unlisted EBs with imaging companion:',q.tic[q.tic.isin(B.index)].tolist(),'| with observer notes:',[t for t in q.tic if t in P])
