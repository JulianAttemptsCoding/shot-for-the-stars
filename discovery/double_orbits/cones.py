from earlier_wide import *
def main():
    s=pd.read_csv(ROOT/'prior_screen.csv',dtype={'source1':str,'source2':str})
    for i in [0,15,12,28]:
        p=ROOT/'identities'/f'cone{i}.tsv'
        x=s.loc[i]
        if not p.exists():
            params={**base,'-c':f'{x.ra1:.8f} {x.dec1:+.8f}','-c.rs':85,'-out.max':250,'-out':'Source1,Source2,theta,sepAU,R'}
            r=requests.get(url,params=params,timeout=35)
            r.raise_for_status()
            assert 'J/MNRAS/506/2269' in r.text and '#ERROR' not in r.text
            p.write_bytes(r.content)
        t=p.read_text(encoding='latin1')
        print(i,x.source1 in t and x.source2 in t,[line.strip()[:90] for line in t.splitlines() if x.source1 in line or x.source2 in line],len(t),flush=True)
if __name__=='__main__':main()
