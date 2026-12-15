from pathlib import Path
import pandas as pd
import numpy as np
files=sorted(Path(__file__).resolve().parent.glob('permp*.csv'))
assert len(files)==11
d=pd.concat([pd.read_csv(f).assign(patch=f.stem[4:]) for f in files])
for n,b in [(12,75),(14,75),(14,60),(14,46),(15,71),(13,49)]:
    q=d[(d.n>=n)&(d.b<=b)]
    counts=q.groupby('trial').size().reindex(range(16),fill_value=0)
    print(n,b,'real',counts[0],'target',q.target[q.trial==0].sum(),'mock mean',counts[1:].mean(),'by trial',counts[1:].to_list())
