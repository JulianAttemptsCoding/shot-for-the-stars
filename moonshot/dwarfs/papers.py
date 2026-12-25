"""Download arXiv PDFs and LaTeX sources of the listed papers into SCRATCH/dwarfs/papers (read as data only)."""
import requests,sys,time,pathlib,tarfile,io,gzip,fitz
P=pathlib.Path(sys.argv[1])
for i in sys.argv[2:]:
    f=P/(i+'.txt')
    if not f.exists():
        for k in range(4):
            r=requests.get('https://arxiv.org/pdf/'+i,timeout=90)
            if r.status_code==200 and r.content[:4]==b'%PDF': break
            time.sleep(8*(k+1))
        else: print(i,'PDF failed',r.status_code); continue
        f.write_text('\n'.join(p.get_text() for p in fitz.open(stream=r.content,filetype='pdf')),encoding='utf8'); time.sleep(3)
    d=P/i
    if not d.exists():
        r=requests.get('https://arxiv.org/e-print/'+i,timeout=90); time.sleep(3)
        if r.status_code==200:
            d.mkdir()
            try:
                t=tarfile.open(fileobj=io.BytesIO(r.content))
                for m in t.getmembers():
                    if m.isfile() and m.size<8e6 and m.name.lower().endswith(('.tex','.txt','.csv','.dat','.tbl','.bbl')): (d/m.name.replace('/','__')).write_bytes(t.extractfile(m).read())
            except tarfile.ReadError:
                try: (d/'main.tex').write_bytes(gzip.decompress(r.content))
                except OSError: (d/'raw.bin').write_bytes(r.content[:2000])
    print(i,f.stat().st_size,[x.name for x in d.iterdir()][:12] if d.exists() else 'no source',flush=True)
