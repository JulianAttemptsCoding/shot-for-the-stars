"""Long unattended search for range-2 outer-totalistic ships: short r2search runs, each followed by the independent check.
usage: python unattended.py HOURS R2SEARCH_EXE DATA_DIR WORK_DIR      stop and restart at any time; WORK_DIR/checked_auto.csv holds the verified finds"""
import sys,time,subprocess,pathlib,csv,random
from verify import *
H,exe,data,W=float(sys.argv[1]),sys.argv[2],sys.argv[3],pathlib.Path(sys.argv[4]); W.mkdir(parents=True,exist_ok=True); csvf=W/'checked_auto.csv'; db=database(data); best={k:v[0] for k,v in db.items()}
for f in [csvf,pathlib.Path(__file__).with_name('finds.csv')]:
    if f.exists():
        for r in csv.DictReader(open(f,encoding='utf8')):
            k=tuple(map(int,re.findall(r'\d+',r['speed']))); best[k]=min(best.get(k,999),int(r['cells']))
MODES=[(200,50,3,5,5,4000),(120,60,5,11,5,3000),(300,40,3,6,4,8000),(80,70,8,16,7,1500),(60,60,4,9,4,1000)]; end=time.time()+3600*H; chunk=min(300,3600*H/2); i=0
while time.time()<end-5:
    known=W/'known.txt'; known.write_text(''.join('%d %d %d %d\n'%(*k,v) for k,v in best.items())); raw=W/f'raw_{int(time.time())}_{i%5}.txt'
    subprocess.run([exe,str(known),str(int(max(2,min(chunk,end-time.time())))),str(random.getrandbits(60)),str(raw),*map(str,MODES[i%5])]); i+=1; new=0
    for l in (open(raw) if raw.exists() else []):
        a=l.split('\t'); B={n for n in range(25) if int(a[5],16)>>n&1}; S={n for n in range(25) if int(a[7],16)>>n&1}; r=analyse(parse_rle(a[9]),B,S)
        if not r or 0 in B: print('rejected by the second simulator:',l.strip()); continue
        k=(r['dx'],r['dy'],r['p'])
        if r['pop']>=best.get(k,999): continue
        best[k]=r['pop']; new+=1; head=not csvf.exists()
        with open(csvf,'a',newline='',encoding='utf8') as f:
            w=csv.writer(f); head and w.writerow(['speed','cells','cells_5s','rule_min','rule_max','rle']); w.writerow(['(%d,%d)c/%d'%k,r['pop'],db[k][0] if k in db else '',rulestr(r['Bmin'],r['Smin']),rulestr(r['Bmax'],r['Smax']),rle(r['cells'])])
        if k[1] and k[0]!=k[1]: print('OBLIQUE (%d,%d)c/%d'%k,r['pop'],'cells')
    raw.exists() and raw.unlink(); print(time.strftime('%H:%M'),'round',i,'mode',MODES[(i-1)%5],'new or smaller:',new,flush=True)
