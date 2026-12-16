"""Rotate the entire corridor, including the assumed motion gradient and flanking controls."""
from west_bridge import link,root
import pandas as pd
import numpy as np

def run():
    e=pd.read_csv(root/'west_endpoints.csv')
    d,l=link(e)
    u=d.along-l/2
    d=d[~d.candidate&~d.known&(np.hypot(u,d.across)<.94)&(abs(d.pl-.34)<.16)]
    rows=[]
    for deg in range(360):
        theta=np.radians(deg)
        a,b=np.cos(theta),np.sin(theta)
        along=(d.along.values-l/2)*a+d.across.values*b
        across=np.abs(d.across.values*a-(d.along.values-l/2)*b)
        keep=abs(along)<l/2-.25
        for model,t in [('west',0),('linear',.5+along/l),('known',1)]:
            dist=np.hypot(d.pmra.values-(e.pmra[1]+t*(e.pmra[2]-e.pmra[1])),d.pmdec.values-(e.pmdec[1]+t*(e.pmdec[2]-e.pmdec[1])))
            for width in [.12,.20,.28]:
                for pm in [.10,.16]:
                    main=dist<pm
                    ctrl=(dist>=.18)&(dist<.30)
                    n=0
                    var=0
                    for i in [0,1]:
                        h=keep&(d.faint.values==i)
                        inner=h&(across<width)
                        outer=h&(across>=width)&(across<3*width)
                        k,j,m,r=[np.count_nonzero(x&y) for x in [inner,outer] for y in [main,ctrl]]
                        total=k+j+m+r
                        expected=(k+j)*(k+m)/total
                        var+=(k+j)*(k+m)*(m+r)*(j+r)/(total**2*(total-1))
                        n+=k-expected
                    rows.append([deg,model,width,pm,n/np.sqrt(var)])
    a=pd.DataFrame(rows,columns=['angle','model','width','pm','score'])
    maxima=a.groupby('angle').score.max()
    q=a[a.angle==0].copy()
    ranks=[]
    for r in q.itertuples():
        h=a[(a.model==r.model)&(a.width==r.width)&(a.pm==r.pm)]
        ranks.append([sum(h.score>=r.score-1e-9),sum(maxima>=r.score-1e-9),h.loc[h.score.idxmax(),'angle']])
    q[['rank','max_rank','best_angle']]=ranks
    q.to_csv(root/'west_link_angles.csv',index=False,float_format='%.6f')
    print(q.sort_values('score',ascending=False).head(4).round(3).to_string(index=False))
    print(q[(q.model=='linear')&(q.width==.20)&(q.pm==.16)].round(3).to_string(index=False))
if __name__=='__main__':run()
