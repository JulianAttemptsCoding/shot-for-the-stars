from fields import *
def main():
    t=pd.read_csv(ROOT/'prior_screen.csv',dtype={'source1':str,'source2':str})
    ids=[t.loc[i,k] for i in [15,12,28,0] for k in ('source1','source2')]+['6185430931253573376']
    for sid in ids:
        p=ROOT/'identities'/f'{sid}.txt'
        if p.exists(): continue
        r=requests.get('https://simbad.cfa.harvard.edu/simbad/sim-id',params={'Ident':'Gaia DR3 '+sid,'output.format':'ASCII'},timeout=45)
        if r.status_code in (429,503,403,504):
            print('Unavailable',r.status_code);break
        if r.status_code==200 and sid in r.text and not r.text.lstrip().startswith('<'):
            print(sid,'ok',len(r.content),r.text.strip().splitlines()[0][:60],flush=True)
            p.write_bytes(r.content)
        else:
            print(r.status_code,'incomplete'); break
        time.sleep(3)
if __name__=='__main__':main()
