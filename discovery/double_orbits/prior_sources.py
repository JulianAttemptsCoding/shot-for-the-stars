"""Test coordinates as well as source numbers. A positional hit alone cannot prove 2+2."""
import hashlib,tarfile,json,re
from pathlib import Path
import numpy as np
import pandas as pd
import astropy.units as u
from astropy.io import fits
from astropy.coordinates import SkyCoord
from gaia_export import ROOT,get

CACHE=ROOT.parents[1]/'search/groups'
def coords(data,epoch):
    dt=epoch-2017.5
    return SkyCoord((data.ra+data.pmra*dt/3600000/np.cos(np.deg2rad(data.dec))).to_numpy(),
                    (data.dec+data.pmdec*dt/3600000).to_numpy(),unit='deg')

def outer(left,right):
    # Match at epoch 2016.0 both ways. Query components in each pair, preserving row identity.
    a,b=coords(left,2016),coords(right,2016)
    result=[]
    with fits.open(CACHE/'jul5.fits',memmap=True) as hd:
        d=hd[1].data
        assert len(d)==3286529
        x=SkyCoord(d['ra1'],d['dec1'],unit='deg')
        y=SkyCoord(d['ra2'],d['dec2'],unit='deg')
        for flip,(p,q) in enumerate([(a,b),(b,a)]):
            ii,jj,sep,_=x.search_around_sky(p,2*u.arcsec)
            error2=y[jj].separation(q[ii]).arcsec
            for i,j,s,t in zip(ii,jj,sep.arcsec,error2):
                if t>2:continue
                ia,ib=(str(d['source_id2'][j]),str(d['source_id1'][j])) if flip else (str(d['source_id1'][j]),str(d['source_id2'][j]))
                result.append(dict(row=int(i),old1=ia,old2=ib,position_error=max(float(s),float(t)),
                    both_ids=ia==left.index[i] and ib==right.index[i],chance=float(d['R_chance_align'][j])))
    return pd.DataFrame(result,columns='row old1 old2 position_error both_ids chance'.split())

def msc(a,b):
    with tarfile.open(CACHE/'newmsc-20260619.tar.gz') as pack:
        tables={k:[x.decode('latin1').strip().split('|') for x in pack.extractfile(k+'.tsv')] for k in ['comp','orb','sys','notes']}
    c=tables['comp']
    ref=SkyCoord([float(x[1]) for x in c],[float(x[2]) for x in c],unit='deg')
    result=[]
    for side,pos in [('a',a),('b',b)]:
        i,j,s,_=ref.search_around_sky(pos,15*u.arcsec)
        for x,y,z in zip(i,j,s.arcsec):
            result.append(dict(row=int(x),side=side,dist=round(float(z),3),system=c[y][0],label=c[y][8].strip(),component='|'.join(c[y])))
    keys=set(row['system'] for row in result)
    (ROOT/'msc_detail.txt').write_text('\n'.join(k+' '+'|'.join(row) for k,items in tables.items() for row in items if row[0] in keys)+'\n',encoding='utf8')
    return pd.DataFrame(result,columns='row side dist system label component'.split())

def wds(a,b):
    lines=[]
    coords_list=[]
    for n in range(1,5):
        for line in (CACHE/f'jul_wdsnewerweb{n}.txt').read_text(encoding='latin1').splitlines():
            m=re.search(r'(\d{2})(\d\d)(\d\d\.\d\d)([+-])(\d\d)(\d\d)(\d\d\.\d)\s*$',line)
            if not m:continue
            hr,mn,sec,sign,de,dm,ds=m.groups()
            coords_list.append([15*(int(hr)+int(mn)/60+float(sec)/3600),(int(de)+int(dm)/60+float(ds)/3600)*(-1 if sign=='-' else 1)])
            lines.append(line)
    out=[]
    print('WDS parsed',len(lines))
    assert len(lines)>145000
    ra,dec=np.array(coords_list).T
    ref=SkyCoord(ra,dec,unit='deg')
    for side,pos in [('a',a),('b',b)]:
        ii,jj,sep,_=ref.search_around_sky(pos,10*u.arcsec)
        for i,j,d in zip(ii,jj,sep.arcsec):
            line=lines[j]
            out.append(dict(row=int(i),side=side,dist=round(float(d),3),system=line[:10],discoverer=line[10:17].strip(),
                             components=line[17:22].strip(),record=line))
    return pd.DataFrame(out,columns='row side dist system discoverer components record'.split())

def main():
    sample=pd.read_csv(ROOT/'compared.csv',dtype={'source1':str,'source2':str})
    data=get().set_index('source_id')
    left,right=(data.loc[sample[k].tolist()] for k in ['source1','source2'])
    a,b=coords(left,2000),coords(right,2000)
    sample.insert(0,'row',np.arange(len(sample)))
    for tag,table in [('wide',outer(left,right)),('msc',msc(a,b)),('wds',wds(a,b))]:
        table.to_csv(ROOT/f'{tag}_matches.csv',index=False)
        sample['near_'+tag]=sample.row.isin(table.row)
        print(tag,len(table),table.row.nunique())
    sample.to_csv(ROOT/'prior_screen.csv',index=False)
    print(sample.groupby(['nominal','near_wide','near_wds','near_msc']).size())
    print('no archive match',sample.loc[~sample.near_wide&~sample.near_wds&~sample.near_msc,'row'].tolist())
if __name__=='__main__':
    main()
