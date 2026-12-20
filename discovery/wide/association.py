"""Public position queries around both ends of CD-77 721 and two controls."""
import csv
from pathlib import Path
import requests

OUT = Path(__file__).resolve().parent
URL = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
TABLES = ('J/ApJ/954/134/table1','J/MNRAS/506/2269/catalog','B/wds/wds')
POSITIONS = {'orion':(78.31043884,-4.91618779),'stf1861':(219.17638685,12.1696),
             'inner':(230.69852745,-78.43366103),'outer':(230.95314119,-78.39596306)}


def parse(data):
    assert not any(x in data.lower() for x in ('error=', 'truncated','no server','overflow'))
    tables={}
    for segment in data.split('#Table')[1:]:
        name=segment.split('#Name: ')[1].splitlines()[0].strip()
        lines=[s for s in segment.splitlines()[1:] if s.strip() and not s.startswith('#')]
        assert '#Column\t_r\t' in segment
        if lines:
            assert len(lines)>=3 and lines[2].startswith('---')
            rows=list(csv.DictReader([lines[0]]+lines[3:],delimiter='\t'))
        else:
            rows=[]
        assert len(rows)<100
        tables[name]=rows
    assert set(tables)==set(TABLES)
    return tables


def main():
    cones={}
    for key,(ra,dec) in POSITIONS.items():
        f=OUT/f'checks/cd77_{key}.tsv'
        if not f.exists():
            params={'-source':','.join(TABLES),'-c':f'{ra:.8f} {dec:+.8f}',
                    '-c.rs':60,'-out.max':100,'-out.add':'_r',
                    '-out':'Gaia,SCYA,Pyoung,Pmem,Found,Source1,Source2,WDS,Disc'}
            r=requests.get(URL,params=params,timeout=40)
            r.raise_for_status()
            parse(r.text)
            f.write_bytes(r.content)
        cones[key]=parse(f.read_text(encoding='utf8'))
        print(key,[len(cones[key][t]) for t in TABLES],flush=True)
    spy,eb,wds=TABLES
    assert any(r['Gaia'].strip()=='3211811457739333248' and int(r['Found'])==1
               for r in cones['orion'][spy])
    assert any({r['Source1'].strip(),r['Source2'].strip()}=={'1179022403117574272','1179022398821921664'}
               for r in cones['stf1861'][eb])
    assert any(r['WDS'].strip()=='14367+1210' for r in cones['stf1861'][wds])
    print('Three positive controls recovered.')
    for k in ('inner','outer'):
        for name,rows in cones[k].items():
            if rows:
                print(k,name,rows[:3])


if __name__=='__main__':
    main()
