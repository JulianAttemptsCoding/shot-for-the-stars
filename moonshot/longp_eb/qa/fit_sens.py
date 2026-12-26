"""Two sensitivity tests of fit_joint.py. usage (venv python): fit_sens.py <light-curve folder> <tic> nosec|noprior
nosec   : the secondary eclipses are found but not fitted      noprior : no Gaia prior on the period of the star with one eclipse
The program is fit_joint.py itself with one line changed; results go to separate files, never over the originals."""
import sys, os, subprocess
H = os.path.dirname(os.path.abspath(__file__)); d, tic, how = sys.argv[1:4]; s = open(H+'/fit_joint.py', encoding='utf-8').read()
def sub(a, b):
    global s; assert a in s, a; s = s.replace(a, b)
sub("HERE=os.path.dirname(os.path.abspath(__file__))", f"HERE={H!r}"); sub("LOC+f'/fit_{tic}.npz'", f"LOC+f'/sens_{how}_{{tic}}.npz'"); sub("LOC+f'/fit_{tic}.csv'", f"LOC+f'/sens_{how}_{{tic}}.csv'")
if how == 'nosec': sub('if sec and sec[1]/sec[2]>6 and', 'if False and sec[1]/sec[2]>6 and')
if how == 'noprior': sub('PSIG={67669587:.035}', 'PSIG={}')
w = os.environ['LOCALAPPDATA']+'/moonshot-work/sens'; os.makedirs(w, exist_ok=True); f = f'{w}/{how}_{tic}.py'; open(f, 'w', encoding='utf-8').write(s)
sys.exit(subprocess.run([sys.executable, f, d, tic], env=dict(os.environ, RUNS='none')).returncode)
