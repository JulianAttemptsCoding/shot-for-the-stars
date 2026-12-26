"""Refine in isolation. Refuse stale, duplicate or invalid entries."""
import pathlib, subprocess, sys, csv, zipfile, collections, time
from search import HERE, S, boxes, batch, first, refresh
import refine, check50

out=HERE/'pck'
work=S/'trial'
work.mkdir(exist_ok=True)
kinds=['cno','cdd']
if sys.argv[1]=='refine':
    sys.argv=['refine.py','--out',str(work),'all']
    refine.main()
elif sys.argv[1]=='check':
    refresh(kinds)
    out.mkdir(exist_ok=True)
    files=[]
    for p in sorted(work.glob('*.pck')):
        k,n,r,ok,*_=check50.check(p)
        assert ok and p.stem not in first
        if r/check50.D(boxes.table(k)[n])-1<=check50.D('1e-9'):continue
        dest=out/p.name
        lines=p.read_text().splitlines()
        lines[1]='Julian Juan'
        dest.write_text('\n'.join(lines)+'\n')
        files.append(str(dest))
    assert files and set(files)==set(map(str,out.glob('*.pck')))
    def run(name,*args):
        return subprocess.check_output([sys.executable,'-I',str(HERE.parent/name),*args,*files],text=True)
    print(run('check50.py','--csv',str(HERE/'records.csv'),'--live',str(batch.LIVE)))
    report=run('lead_check.py',str(batch.LIVE))
    print(report)
    assert report.startswith(f'{len(files)} of {len(files)} valid')
    # A known optimum for a single central layer, and the same file corrupted.
    for k in kinds:
        src=S/(k+'20.txt')
        j=src.with_suffix('.job')
        old=float(boxes.table(k)[20])
        boxes.job(k,20,src.as_posix(),old,3,77,j,quiet=1,stall=200)
        subprocess.run([batch.EXE,j],check=True,capture_output=True)
        X,r,*_=refine.refine(k,20,src)
        print(k,20,'relative difference',float(r)/old-1)
        assert abs(float(r)/old-1)<1e-10
        bad=S/(k+'20.pck')
        bad.write_text(str(r)+'\ncontrol\n'+('0 0\n'*20))
        assert not check50.check(bad)[3]
    rows=list(csv.DictReader((HERE/'records.csv').open()))
    print(collections.Counter(q['container'] for q in rows))
    for col in ('N','relative_gain'):
        a=[float(q[col]) for q in rows]
        print(col,min(a),max(a))
    with zipfile.ZipFile(S/'batch2.zip','w',compression=zipfile.ZIP_DEFLATED) as z:
        for p in map(pathlib.Path,files):z.write(p,p.name)
    with zipfile.ZipFile(S/'batch2.zip') as z:
        assert z.testzip() is None and len(z.namelist())==len(files)
        assert all(z.read(name)==(out/name).read_bytes() for name in z.namelist())
else: raise ValueError('refine or check')
