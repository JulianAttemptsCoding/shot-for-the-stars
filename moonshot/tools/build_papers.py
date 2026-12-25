"""Build the three papers in the format of CAOSP. usage: python build_papers.py OUTDIR [--email ADDRESS]
Needs tectonic and the journal's files caosp310.cls and caosp310.bst (https://www.astro.sk/caosp/files/caosp310.zip) in .moonshot-local/caosp.
Result for each paper: OUTDIR/<name>/ with .tex, .bib, figure and .pdf, and OUTDIR/<name>.zip ready to attach."""
import concurrent.futures as cf, os, re, shutil, subprocess, sys, zipfile
T = os.path.dirname(os.path.abspath(__file__)); M = os.path.dirname(T); C = os.path.dirname(M) + '/.moonshot-local/caosp'; O = os.path.abspath(sys.argv[1]); mail = sys.argv[2:]
def one(a):
    p, n, fig = a; d = f'{O}/{n}'; os.makedirs(d, exist_ok=True); w = f'{d}/tmp'; shutil.rmtree(w, ignore_errors=True); os.makedirs(w)
    r = subprocess.run([sys.executable, T + '/md2caosp.py', p, T + '/refs.json', w] + mail, capture_output=True, text=True); assert r.returncode == 0, r.stderr
    for f in ('caosp310.cls', 'caosp310.bst', 'logo_orcid.pdf'): shutil.copy(f'{C}/{f}', w)
    if fig: shutil.copy(f'{M}/{fig}', w)
    q = subprocess.run(['tectonic', '-X', 'compile', '--keep-logs', n + '.tex'], cwd=w, capture_output=True, text=True, timeout=110); log = open(f'{w}/{n}.log', errors='replace').read()
    keep = [n + '.tex', n + '.bib', n + '.pdf'] + ([os.path.basename(fig)] if fig else [])
    for f in keep: shutil.copy(f'{w}/{f}', d)
    with zipfile.ZipFile(f'{O}/{n}.zip', 'w', zipfile.ZIP_DEFLATED) as z: [z.write(f'{d}/{f}', f) for f in keep]
    shutil.rmtree(w); return n, 'exit', q.returncode, 'undefined or too wide:', sorted(set(re.findall(r'undefined[^\n]*|Overfull .hbox[^\n]*', log)))[:5], r.stdout.strip()
with cf.ThreadPoolExecutor(3) as ex:
    for x in ex.map(one, [('paper1', 'juan_white_dwarfs', 'kepler1541/kepler1541.pdf'), ('paper2', 'juan_low_mass_stars', 'longp_eb/longp_eb.pdf'), ('paper3', 'juan_gaia_orbits', None)]): print(*x)
