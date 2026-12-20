"""Post-screen public prior checks with a previously linked positive control."""
import pandas as pd
from freeze import OUT,read
from cones import cones
from screen import priors


def main():
    d=pd.read_csv(OUT/'decisions.csv',dtype={'primary':str,'secondary':str})
    a=read()
    b=cones(a)
    candidates=d[d.broad_floor & d.field.eq('target')].merge(
        a[['source_id','ra','dec','period']],left_on='primary',right_on='source_id',validate='many_to_one'
    ).drop(columns='source_id').merge(
        b[['source_id','ra','dec','ruwe','bp_rp']].rename(columns={'ra':'ra2','dec':'dec2'}),
        left_on='secondary',right_on='source_id',validate='many_to_one').drop(columns='source_id')
    assert len(candidates)==d.broad_floor.sum()
    control=dict(primary='2660434860632206976',secondary='2660434860632206720',
                 ra=352.669548,dec=5.246405,preferred=True)
    pairs=pd.concat([candidates,pd.DataFrame([control])],ignore_index=True)
    for col in ('primary','secondary'):
        ids=pairs[col].astype('int64')
        assert ids.astype(str).equals(pairs[col])
        pairs[col]=ids
    checked=priors(pairs)
    assert checked.iloc[-1].known5 and abs(checked.iloc[-1].wds_arcsec-10.989)<.02
    out=checked.iloc[:-1]
    out.to_csv(OUT/'prior_checks.csv',index=False)
    print(out[['primary','wds_arcsec','known5','component5','near5_arcsec','shortlist']].round(2).to_string(index=False))


if __name__=='__main__':
    main()
