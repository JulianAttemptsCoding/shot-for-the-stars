"""New checks on the distant CD-77 721 neighbor and every remaining broad match."""
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace
import pandas as pd
import requests
from fetch import OUT
from links import jobs, query, viz
from supplement import region

CD, NEAR, FAR = 5779382867667792128, 5779382867668852864, 5779383451783347328


def extras():
    d = pd.read_csv(OUT/'matches.csv')
    t = d[~d.shortlist & (d.wds_arcsec>45) & ~d.component5 & (d.near5_arcsec>20)].copy()
    assert len(t)==10
    return t


def check_wdss(rows):
    path = OUT/'extra_wdss.csv'
    done = pd.read_csv(path).to_dict('records') if path.exists() else []
    for row in rows:
        if row.primary in {r['primary'] for r in done}:
            continue
        try:
            done.append(region(row))
            pd.DataFrame(done).to_csv(path,index=False)
            print('supplement',row.primary,done[-1]['hits60'],flush=True)
        except (requests.RequestException, AssertionError) as exc:
            print('incomplete supplement',row.primary,exc,flush=True)


def main():
    d=extras()
    stars=pd.read_csv(OUT/'checks/colors.csv').set_index('source_id')
    outer=SimpleNamespace(primary=FAR,ra=stars.at[FAR,'ra'],dec=stars.at[FAR,'dec'])
    allrows=[outer,*d.itertuples()]
    ids=pd.concat([d[['primary','secondary']],pd.DataFrame(dict(primary=[CD,NEAR],secondary=[FAR,FAR]))])
    with ThreadPoolExecutor(3) as pool:
        work=[pool.submit(check_wdss,allrows)]
        work.extend(pool.submit(viz,row) for row in allrows)
        work.extend(pool.submit(query,('extra_'+key,q)) for key,q in jobs(ids))
        for w in work:
            try:
                w.result()
            except requests.RequestException as exc:
                print('incomplete',exc)


if __name__=='__main__':
    main()
