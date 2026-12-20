"""Finite two-noise recovery experiment, 8192 pairs each. A single local CPU process."""
from calibrate import np,pd,HERE,simulate,summarize
def main():
    out=HERE/'trials'
    out.mkdir(exist_ok=True)
    for n in range(32):
        for scale in (15,25):
            part=n+2
            target=out/f'batch-{part:03d}-{scale:g}.csv'
            if target.exists():
                prev=pd.read_csv(target)
                assert len(prev)==512 and (prev.jitter==scale).all() and (prev.part==part).all()
                continue
            print('Part',part,'extra scatter',scale,flush=True)
            d=simulate(256,part,float(scale),4)
            assert np.all(np.isfinite(d[['score1','score5','delta']].values))
            tmp=target.with_suffix('.partial')
            d.to_csv(tmp,index=False)
            tmp.replace(target)
    summarize()
if __name__=='__main__':
    main()
