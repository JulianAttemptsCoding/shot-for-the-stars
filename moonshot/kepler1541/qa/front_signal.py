"""Expected light change when the white dwarf is in front: it blocks (R_wd/R1)^2 and lenses 2(R_E/R1)^2 (Agol 2003; disc-averaged, limb darkening ignored).
R_wd from the Bedard et al. 2020 cooling tables is ~5% above the zero-temperature radius of Nauenberg 1972, used here; both quoted."""
import numpy as np
G,c,M,R=6.6743e-11,2.99792458e8,1.98841e30,6.957e8
def nau(m,mu=2.): x=m/(5.816/mu**2); return .0225/mu*np.sqrt(1-x**(4/3))/x**(1/3)
for n,P,m1,r1,m2,em,twarm in (('Kepler-1541',8.406943,.85,.81,.553,.065,1.03),('CTOI 290048573',1.483388,.318,.336,.577,.026,1.03),('TIC 238067278',10.286913,1.05,.99,.602,.023,1.06)):
    for q in (m2-em,m2,m2+em):
        a=(G*(m1+q)*M*(P*86400)**2/4/np.pi**2)**(1/3); re=np.sqrt(4*G*q*M*a/c**2)/R; rw=nau(q)*twarm; b=(rw/r1)**2*1e6; l=2*(re/r1)**2*1e6
        print(f'{n:15s} M2 {q:.3f} a {a/R:.1f} Rsun R_wd {rw:.4f} R_E {re:.4f} | blocks {b:.0f} ppm, lensing {l:.0f} ppm, net dimming {b-l:+.0f} ppm')
    rd={'Kepler-1541':.55,'CTOI 290048573':.57,'TIC 238067278':.60}[n]; print(f'    a main-sequence companion of radius {rd} would block up to {min(1,(rd/r1)**2):.0%}')
