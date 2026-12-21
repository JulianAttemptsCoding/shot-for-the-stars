"""WD temperature from an occultation depth (blackbodies over the TESS band 600-1000 nm) and the predicted
net signal at the WD transit (disk occultation minus self-lensing, Agol 2003). Usage: python wd_physics.py
P_d M1 R1 Teff1 M2 depth_ppm"""
import sys, numpy as np
P, M1, R1, T1, M2, dep = map(float, sys.argv[1:7])
Rsun, AU = 6.957e8, 1.496e11
Rwd = 0.0112 * Rsun * np.sqrt((M2 / 1.44) ** (-2 / 3) - (M2 / 1.44) ** (2 / 3))     # Nauenberg 1972
a = ((M1 + M2) * (P / 365.25) ** 2) ** (1 / 3) * AU
lam = np.linspace(600e-9, 1000e-9, 400); B = lambda T: 1 / (lam ** 5 * (np.exp(1.4388e-2 / (lam * T)) - 1))
Ts = np.linspace(3000, 60000, 5701); ratio = np.array([np.trapezoid(B(T) * lam, lam) for T in Ts]) / np.trapezoid(B(T1) * lam, lam) * (Rwd / (R1 * Rsun)) ** 2
print(f'R_wd {Rwd/Rsun:.4f} Rsun, a {a/AU:.4f} au; occultation {dep:.0f} ppm -> T_wd {Ts[np.argmin(np.abs(ratio - dep*1e-6))]:.0f} K')
RE2 = 4 * 6.674e-11 * M2 * 1.989e30 * a / 2.998e8 ** 2
print(f'WD transit: disk {1e6*(Rwd/(R1*Rsun))**2:.0f} ppm, lensing {1e6*2*RE2/(R1*Rsun)**2:.0f} ppm, net {1e6*((Rwd/(R1*Rsun))**2 - 2*RE2/(R1*Rsun)**2):+.0f} ppm (positive = dip)')
v = 2 * np.pi * a / (P * 86400); print(f'orbital speed {v/1e3:.0f} km/s; WD ingress {2*Rwd/v/60:.1f} min; T14(b=0) {2*R1*Rsun/v/3600:.2f} h')
