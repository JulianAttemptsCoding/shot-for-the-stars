from fields import *
folder=ROOT/'identities'
def main():
    a=pd.concat([pd.read_csv(FOLDER/f'{k}.csv',dtype=str) for k in ['dr3_neighbourhood','extra_d3']]).drop_duplicates('source_id')
    d=a[a.probable_match=='true'].set_index('dr3_source_id')
    ids=','.join(d.index)
    for k,table in [('tyc','tycho2tdsc_merge'),('twomass','tmass_psc_xsc'),('hip','hipparcos2'),('allwise','allwise')]:
        try:
            s=fetch(k,'SELECT source_id,original_ext_source_id,angular_distance FROM gaiadr3.'+table+'_best_neighbour WHERE source_id IN ('+ids+')')
            d[k]=s.set_index('source_id').original_ext_source_id
        except Exception as e:print(k,str(e)[:110])
    d.to_csv(folder/'alias_ids.csv')

if __name__=='__main__':main()
