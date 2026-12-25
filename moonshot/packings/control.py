"""Control: search small sizes from scratch, refine, compare with the listed 12-decimal value. usage: python control.py [seconds per entry]"""
import sys, subprocess, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import boxes, run_batch, refine
mp = refine.mp; sec = float(sys.argv[1]) if len(sys.argv) > 1 else 4; S = boxes.SCRATCH; (S/'control').mkdir(exist_ok=True); out = []
for n in (20, 30, 40, 48, 56):
    for kind in ('chp', 'coc', 'cno', 'cdc', 'chd', 'cdd'):
        L = boxes.table(kind)[n]; o = S/'control'/f'{kind}{n}.txt'; j = S/'control'/f'{kind}{n}.job'
        boxes.job(kind, n, o.as_posix(), float(L), sec, 77, j, quiet=1, stall=200)
        w = subprocess.run([str(run_batch.EXE), str(j)], capture_output=True, text=True).stdout.split(); d = dict(zip(w[1::2], w[2::2]))
        X, r, nc, res = refine.refine(kind, n, o); rel = float(r/mp.mpf(L)-1); out.append((n, kind, L, mp.nstr(r, 15), rel, int(d['hits']), int(d['starts'])))
        print(f"{kind}{n} listed {L} mine {mp.nstr(r, 15)} rel {rel:+.1e} hits {d['hits']}/{d['starts']}{'' if abs(rel) < 1e-10 else '   NOT EQUAL'}", flush=True)
(pathlib.Path(__file__).parent/'control.csv').write_text('N,container,listed,mine,relative_difference,hits,starts\n'+'\n'.join(f'{a},{b},{c},{d},{e:.2e},{f},{g}' for a, b, c, d, e, f, g in out)+'\n')
print('reached the listed value to 1e-10:', sum(abs(o[4]) < 1e-10 for o in out), 'above it:', sum(o[4] >= 1e-10 for o in out), 'below it:', sum(o[4] <= -1e-10 for o in out), 'of', len(out))
