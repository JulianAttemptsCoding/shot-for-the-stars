"""Edge-on, circular, synchronous Roche surface integration. Illustrative, not an inference."""
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from hat import here,geometry,fit

def model(m,N,critical):
    # Length units a, mass units M1, rotating frame centered on M1, companion at +x.
    q=m.m2/m.m1
    k=np.arange(N)+.5; z=1-2*k/N
    phi=np.pi*(3-np.sqrt(5))*k; rxy=np.sqrt(1-z*z)
    x,y=rxy*np.cos(phi),rxy*np.sin(phi)
    l1=brentq(lambda r:-r**-2+q/(1-r)**2+(1+q)*r-q,.001,.999)
    def pot(r,nx,nz):
        return 1/r+q/np.sqrt(1-2*r*nx+r*r)+(1+q)*.5*r*r*(1-nz*nz)-q*r*nx
    level=pot(l1,1,0)+1e-6
    def equipotential(value):
        lo=np.zeros(N); hi=lo+l1
        assert np.max(pot(hi,x,z))<value
        for _ in range(33):
            r=.5*(lo+hi)
            inner=pot(r,x,z)>value
            lo[inner]=r[inner]
            hi[~inner]=r[~inner]
        return .5*(lo+hi)
    if not critical:
        target=(m.R/m.a)**3
        level=brentq(lambda a: np.mean(equipotential(a)**3)-target,level,level+30)
    r=equipotential(level)
    radius=np.mean(r**3)**(1/3)*m.a
    assert abs(radius/m.R-1)<(.02 if critical else 1e-6)
    # Outward surface normal from the negative gradient of the positive potential.
    dist3=(1-2*r*x+r*r)**1.5
    gx=x/r**2+q*(r*x-1)/dist3-(1+q)*r*x+q
    gy=y/r**2+q*(r*y)/dist3-(1+q)*r*y
    gz=z/r**2+q*(r*z)/dist3
    g=np.sqrt(gx*gx+gy*gy+gz*gz)
    area=r**2*g/(gx*x+gy*y+gz*z)
    assert np.all(area>0)
    phase=np.arange(96)/96; theta=2*np.pi*phase
    mu=np.maximum((np.outer(gx/g,np.cos(theta))+np.outer(gy/g,np.sin(theta))),0)
    for u,beta in ((.65,.32),(.45,.2),(.85,.6)):
        w=area*(g/np.mean(g))**beta
        flux=w@(mu*(1-u+u*mu))
        a,_=fit(flux,phase,8)
        yield dict(m1=m.m1,m2=m.m2,radius=radius,critical=critical,N=N,u=u,beta=beta,A2=np.hypot(a[3],a[4])/a[0],sine=a[4]/a[0],depth_diff=(flux[48]-flux[0])/a[0])

def main():
    rows=[]
    for N in (8192,32768):
        for i,m in geometry().iterrows():
            rows.extend(model(m,N,bool(i%2)))
    df=pd.DataFrame(rows)
    diff=np.max(np.abs(np.diff(df.A2.values.reshape(2,-1),axis=0)))
    print('Maximum A2 grid change',diff,'sine leakage',df.sine.abs().max())
    assert diff<.0001 and df.sine.abs().max()<.0001
    out=df[df.N==32768]
    print(out[['m1','m2','radius','u','beta','A2']].round(5).to_string(index=False))
    df.to_csv(here/'surface.csv',index=False)
if __name__=='__main__': main()
