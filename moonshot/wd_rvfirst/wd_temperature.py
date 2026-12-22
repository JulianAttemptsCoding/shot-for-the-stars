"""Two independent companion temperatures (blackbodies, no extinction): (a) TESS occultation depth, (b) GALEX FUV flux at the Gaia distance."""
import numpy as np
from scipy.optimize import brentq
h,c,k=6.626e-34,2.998e8,1.381e-23; B=lambda l,T:2*h*c**2/l**5/(np.exp(h*c/l/k/T)-1)
Rs,d=1.002*6.957e8,1000/3.43361*3.0857e16; lt=np.linspace(600e-9,1000e-9,81); tess=lambda T:np.mean(B(lt,T)*lt)
M=.60; Ch=1.44; Rw=.0114*np.sqrt((Ch/M)**(2/3)-(M/Ch)**(2/3))*6.957e8; print('WD radius (Nauenberg/Eggleton, cold) Rsun',round(Rw/6.957e8,4))
def ab(T,R,l): F=np.pi*B(l,T)*(R/d)**2; return -2.5*np.log10(F*l**2/c)-56.1
for f in (1.0,1.15):
    R=Rw*f
    for D in (1000e-6,1250e-6,1500e-6):
        T=brentq(lambda T:tess(T)*R**2/(tess(5950)*Rs**2+tess(T)*R**2)-D,3000,200000); print(f'R x{f}: depth {D*1e6:.0f} ppm -> T {T:.0f} K -> predicted FUV {ab(T,R,153.9e-9):.2f} NUV {ab(T,R,231.6e-9):.2f}')
    print(f'R x{f}: observed FUV 17.66 -> T {brentq(lambda T:ab(T,R,153.9e-9)-17.655,5000,200000):.0f} K; for A_FUV=0.4: {brentq(lambda T:ab(T,R,153.9e-9)-17.255,5000,200000):.0f} K')
print('host alone, 5950 K blackbody: FUV',round(ab(5950,Rs,153.9e-9),1),'(real G stars are much fainter still, line-blanketed)')
