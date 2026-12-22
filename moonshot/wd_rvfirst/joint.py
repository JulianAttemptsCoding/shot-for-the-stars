"""Inclination, companion mass and temperature from K1, dip duration/depth and GALEX FUV. Blackbody companion."""
import numpy as np
h,c,k=6.626e-34,2.998e8,1.381e-23; B=lambda l,T:2*h*c**2/l**5/(np.exp(h*c/l/k/T)-1); rng=np.random.default_rng(2); N=20000
M1=rng.normal(1.03,.06,N); R1=rng.normal(1.00,.04,N); K=rng.normal(42.2,.65,N); P=10.2869; dist=rng.normal(3.4336,.02,N)
D=rng.normal(2.9,.15,N)/24
f=1.0361e-7*K**3*P; m2=np.full(N,.6); inc=np.ones(N)
for _ in range(60):
    a=215.03*((M1+m2)*(P/365.25)**2)**(1/3); b=np.sqrt(np.clip(1-(D*np.pi/P*a/R1)**2,0,None)); s=np.sqrt(1-(b*R1/a)**2); m2=(f*(M1+m2)**2)**(1/3)/s
q=lambda x:'%.3g [%.3g, %.3g]'%tuple(np.percentile(x,[50,16,84])); print('impact b',q(b),'| M2',q(m2),'| expected T14 b=0 h',q(P/np.pi*R1/a*24))
Rw=.0114*np.sqrt((1.44/m2)**(2/3)-(m2/1.44)**(2/3))*rng.uniform(1.03,1.12,N); lt=np.linspace(600e-9,1000e-9,41)[:,None]
g=np.exp(np.linspace(np.log(6000),np.log(60000),300)); tb=(B(lt,g)*lt).mean(0); star=(B(lt,5976.)*lt).mean()
Ft=2.5; ex=rng.uniform(0,.08,N)*8.0; m=17.655+rng.normal(0,.1,N)-ex; ld=153.9e-9
Fnu=10**(-.4*(m+56.1)); surf=Fnu*c/ld**2/np.pi*(1000/dist*3.0857e16/(Rw*6.957e8))**2; Tuv=np.interp(np.log(surf),np.log(B(ld,g)),g)
print('R2 Rsun',q(Rw),'| T from FUV',q(Tuv),'-> predicted dip ppm',q(1e6*np.interp(Tuv,g,tb)/star*(Rw/R1)**2))
for d in (1200,1500,1800,2100): print('dip',d,'ppm -> T',q(np.interp(d*1e-6*(R1/Rw)**2*star,tb,g)))
