import requests, json, time
from fields import *
def main():
    t=pd.read_csv(ROOT/'prior_screen.csv',dtype={'source1':str,'source2':str})
    for i in [15,12,28,0,13]:
        row=t.loc[i]
        p=ROOT/'identities'/f'tic{i}.csv'
        if p.exists():continue
        q=dict(service='Mast.Catalogs.Filtered.Tic.Position',params=dict(columns='ID,ra,dec,Tmag,GAIA,TYC,HIP,TWOMASS,KIC,UCAC,disposition',filters=[dict(paramName='Tmag',values=[dict(min=0,max=17)])],ra=(row.ra1+row.ra2)/2,dec=(row.dec1+row.dec2)/2,radius=.025),format='json',pagesize=10000,page=1)
        r=requests.post('https://mast.stsci.edu/api/v0/invoke',data={'request':json.dumps(q)},timeout=55)
        if not r.ok or 'data' not in r.json():
            print(r.status_code,r.text[:140])
            break
        data=pd.DataFrame(r.json()['data'])
        print(i,len(data),flush=True)
        data.to_csv(p,index=False)
        time.sleep(2)
if __name__=='__main__':main()
