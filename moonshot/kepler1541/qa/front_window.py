"""Is there any dip at another orbital phase, not only at exactly 0.5? An eccentric orbit moves the other eclipse.
usage: front_window.py SYSTEM FACTOR [PIPELINE]   (dip length searched = FACTOR x the length of the known dip)
Measures the mean depth of a box-like dip at every phase from 0.06 to 0.94 with the per-event fits of phot_lib.py. Errors = scatter over phase."""
import sys, os, json; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, phot_lib as L
E = {'Kepler-1541': (8.406934, 2455714.6434, 1.866, 'Kepler', 168), 'CTOI-290048573': (1.4833884, 2460173.4784, .53, 'TSPOC', 5900), 'TIC-238067278': (10.286921, 2460004.1569, 2.9, 'TSPOC', 1560)}
W3 = {'Kepler-1541': (76.7, 107.6), 'CTOI-290048573': (17.8-1.6, 17.8+1.6), 'TIC-238067278': (123.4-7.9, 123.4+7.9)}   # hours after the dip: 99.7% range of the other conjunction (rv_report.txt); for the two others 2/pi e P with the 95% limit of e
s, fac = sys.argv[1], float(sys.argv[2]); P, T0, dur, pipe, D0 = E[s]; pipe = (sys.argv[3:] or [pipe])[0]; T14 = dur*fac/24; lc = L.load(s, pipe); W = max(2.2*T14, 5/24)
ph = np.arange(.06, .94, max(T14/4/P, 1/600)); d, n = np.array([L.combine(L.events(lc, P, T0, c, T14, .15*T14, W, 1, clip=5, minin=2), cut=2.5) for c in ph]).T
known = L.combine(L.events(lc, P, T0, 0., dur/24, .15*dur/24, W, 1, clip=5, minin=2), cut=2.5)
ok = np.isfinite(d); sc = 1.4826*np.median(np.abs(d[ok]-np.median(d[ok]))); m = np.nanargmax(d); h = ph*P*24
o = dict(system=s, pipeline=pipe, length_h=round(T14*24, 2), sectors=len(lc), known_dip_ppm=round(known[0]*1e6), phases=int(ok.sum()), empty_phases=int((~ok).sum()), least_events=int(n[ok].min()), scatter_ppm=round(sc*1e6, 1), deepest_ppm=round(d[m]*1e6), deepest_sigma=round(d[m]/sc, 1), deepest_phase=round(ph[m], 3))
if s in W3: u = (h > W3[s][0]) & (h < W3[s][1]); o['window'] = dict(hours=W3[s], deepest_ppm=round(np.nanmax(d[u])*1e6), at_h=round(h[u][np.nanargmax(d[u])], 1), limit95_ppm=round((np.nanmax(d[u])+1.64*sc)*1e6))
print(json.dumps(o))
