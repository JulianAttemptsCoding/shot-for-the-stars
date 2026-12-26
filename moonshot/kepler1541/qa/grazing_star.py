"""Could an ordinary star in a grazing, slightly eccentric orbit imitate the dip? If a star passes behind and is grazed so little that the dip has the
observed depth, how long does the dip last, and how deep is the eclipse half an orbit later? Uniform discs, black-body surface brightness in the band.
e cos w, e sin w: drawn from the velocity posteriors in rv_report.txt; impact parameter uniform; radius and temperature of the star from BHAC15 (5 Gyr)."""
import numpy as np, re, os
H = os.path.dirname(os.path.abspath(__file__)); T = open(H+'/../../../.moonshot-local/bhac.txt').read(); b = re.split(r'!\s+t \(Gyr\) =\s+', T)[1:]; b = min(b, key=lambda q: abs(float(q.split()[0])-5)); B = np.array([[float(v) for v in l.split()] for l in b.splitlines() if re.match(r'^\s*[01]\.\d+\s', l) and len(l.split()) >= 9])
rng = np.random.default_rng(1); N = 4000000
def cap(z, k):                                     # area shared by discs of radius 1 and k, over pi
    o = np.zeros_like(z); o[z <= abs(1-k)] = min(1, k*k); m = (z > abs(1-k)) & (z < 1+k); q = z[m]
    o[m] = (k*k*np.arccos((q*q+k*k-1)/(2*q*k))+np.arccos((q*q+1-k*k)/(2*q))-.5*np.sqrt(np.clip((-q+k+1)*(q+k-1)*(q-k+1)*(q+k+1), 0, None)))/np.pi; return o
#        name, P, M1, R1, T1, M2, band um, depth, err, observed length h, e cos w (mean, sd), e sin w (mean, sd)
for nm, P, M1, R1, T1, M2, lam, D, eD, dur, ec, es in (('Kepler-1541', 8.406934, .85, .81, 5300, .55, .64, 168, 15, 1.866, (.024, .055), (-.020, .062)), ('CTOI 290048573', 1.4833884, .318, .336, 3400, .58, .80, 5900, 400, .53, (0, .03), (0, .03)), ('TIC 238067278', 10.286921, 1.05, .99, 5800, .60, .80, 1560, 90, 2.9, (0, .02), (0, .02))):
    R2, T2 = np.interp(M2, B[:, 0], B[:, 4]), np.interp(M2, B[:, 0], B[:, 1]); a = 4.2083*((M1+M2)*P*P)**(1/3)/R1; k = R2/R1; S = np.expm1(14388/lam/T1)/np.expm1(14388/lam/T2); l2 = S*k*k
    x, y = rng.normal(*ec, N), rng.normal(*es, N); e2 = x*x+y*y; bb = rng.uniform(0, 1.6*(1+k), N); zb, zf = bb/(1-y), bb/(1+y)
    back, front = 1e6*S*cap(zb, k)/(1+l2), 1e6*cap(zf, k)/(1+l2); m = np.abs(back-D) < 3*eD; v = 2*np.pi*a/(P*24)*(1-y)/np.sqrt(1-e2); t14 = 2*np.sqrt(np.clip((1+k)**2-zb**2, 0, None))/v
    q = np.percentile(t14[m], [.15, 50, 99.85]); print(f'{nm}: star of {M2} Msun R {R2:.2f} T {T2:.0f}, light share {l2/(1+l2):.1%}, full dip when hidden {1e6*l2/(1+l2):.0f} ppm, full front eclipse {1e2*min(1,k*k)/(1+l2):.0f}% | grazing cases with the observed depth: {m.mean():.2%} of all orbits; first-to-last contact {q[0]:.2f}-{q[2]:.2f} h (median {q[1]:.2f}), observed {dur} h | front eclipse median {np.median(front[m]):.0f} ppm, below 100 ppm in {np.mean(front[m]<100):.0%} | both short enough and hidden: length within 20% of observed {np.mean(np.abs(t14[m]/dur-1)<.2):.3%}')
