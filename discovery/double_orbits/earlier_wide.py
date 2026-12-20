import requests
url='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
base={'-source':'J/MNRAS/506/2269/catalog','-out.max':1}
from fields import *
def by_id():
    s=pd.read_csv(ROOT/'prior_screen.csv',dtype={'source1':str,'source2':str})
    d=pd.read_csv(FOLDER/'dr3_neighbourhood.csv',dtype=str).set_index('source_id')
    keys=d.loc[d.probable_match=='true','dr3_source_id'].tolist()
    output=ROOT/'identities/eb21.tsv'
    if not output.exists():
        parms={**base,'-out.max':500,'-out':'Source1,Source2,RA_ICRS,DE_ICRS,RA2deg,DE2deg,theta,sepAU,R','Source1':','.join(keys)}
        r=requests.get(url,params=parms,timeout=75)
        r.raise_for_status()
        assert 'Source1\tSource2' in r.text
        output.write_bytes(r.content)
    t=pd.read_csv(output,sep='\t',comment='#',dtype=str,encoding='latin1')
    for k in ['Source1','Source2']:t[k]=t[k].str.strip()
    t=t[t.Source1.str.isdigit()&t.Source2.str.isdigit()]
    assert 0<len(t)<500 and set(t.Source1)<=set(keys)
    pairs={frozenset((a,b)):r for a,b,r in zip(t.Source1,t.Source2,t.R)}
    s['R21']=[pairs.get(frozenset([d.dr3_source_id.get(a),d.dr3_source_id.get(b)])) for a,b in zip(s.source1,s.source2)]
    s[['row','source1','source2','R21']].to_csv(ROOT/'identities/eb21_matches.csv',index=False)
    print(len(t),s[s.R21.notna()].row.to_list(),s.loc[[0,12,15,28],'R21'].to_list())
if __name__=='__main__':by_id()
