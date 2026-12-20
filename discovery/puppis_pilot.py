"""Run 16's prespecified comparison, including centers with zero neighbors."""
import csv
from math import asin, cos, degrees, hypot, isfinite, radians, sin, sqrt
from field import ROOT, catalog, compare

OUT=ROOT/'discovery'
PAIR=dict(catalog('triples/astrometry.csv'))
A='3033874742246494848'
B='3033874742246495744'
REF=PAIR[A]


def sep(r,s):
    x,y=map(radians,(r['dec'],s['dec']))
    a=sin((x-y)/2)**2+cos(x)*cos(y)*sin(radians(r['ra']-s['ra'])/2)**2
    return 7200*degrees(asin(sqrt(a)))


def wilson(k,n):
    z=1.959963984540054
    center=(k+z*z/2)/(n+z*z)
    delta=z*sqrt(k*(1-k/n)+z*z/4)/(n+z*z)
    return center-delta,center+delta


def choose(field):
    def crowd(r):
        return sum(33<sep(r,s)<90 for s in field.values())
    ref=crowd(REF)
    kept={}
    before=0
    for sid in sorted(field,key=lambda k:(abs(field[k]['phot_g_mean_mag']-10.852528),int(k))):
        r=field[sid]
        if abs(r['phot_g_mean_mag']-10.852528)>1:
            break
        if not 120<=sep(r,REF)<=600:
            continue
        before+=1
        count=crowd(r)
        if abs(count-ref)<=ref*.25 and all(sep(r,field[j])>12 for j in kept):
            kept[sid]=count
        if len(kept)==100:
            break
    print('reference density, brightness-matched, retained',ref,before,len(kept))
    return kept


def evaluate(center,field):
    weighted=sum(r['parallax']/r['parallax_error']**2 for r in PAIR.values())/sum(
        1/r['parallax_error']**2 for r in PAIR.values())
    hits=[[],[]]
    missing=total=0
    for k,s in field.items():
        if k==center or not 17.086<=s['phot_g_mean_mag']<18 or sep(field[center],s)>6:
            continue
        total+=1
        if not all(isfinite(s.get(q,float('nan'))) for q in ('pmra','pmdec','parallax','parallax_error')) or s['parallax_error']<=0:
            missing+=1
            continue
        if hypot(s['pmra']-REF['pmra'],s['pmdec']-REF['pmdec'])>=1:
            continue
        for out,(pi,err) in zip(hits,[(REF['parallax'],REF['parallax_error']),(weighted,.03)]):
            if abs(s['parallax']-pi)<3*hypot(s['parallax_error'],err):
                out.append(k)
    return total,missing,*hits


def main():
    cached=dict(catalog(f'doubles/cache/field_{A}.csv'))
    extra=dict(catalog('discovery/puppis_missing.csv'))
    assert set(cached).isdisjoint(extra) and max(sep(REF,s) for s in cached.values())>899
    field={k:s for k,s in cached.items() if k not in PAIR and s['phot_g_mean_mag']<18 and sep(REF,s)<720}
    print('parallax-only sensitivity')
    first=choose(field)
    field.update(extra)
    print('full photometric sample, added',len(extra))
    centers=choose(field)
    assert centers
    frozen=OUT/'puppis_centers.csv'
    data='source_id,crowding\n'+''.join(f'{k},{v}\n' for k,v in centers.items())
    if frozen.exists():
        assert frozen.read_text()==data
    else:
        with frozen.open('x') as f:
            f.write(data)
    print('changed IDs',len(set(first)^set(centers)))
    assert evaluate(A,cached)[2:]==([B],[B])
    assert [v[6] for v in compare() if v[:3]==('annulus',18,1.0) and v[4]==3]==[0,1]
    rows=[(k,*evaluate(k,field)) for k in centers]
    print('eligible-magnitude neighbors, missing',sum(r[1] for r in rows),sum(r[2] for r in rows))
    for j in (3,4):
        k=sum(bool(r[j]) for r in rows)
        print(k,len(rows),wilson(k,len(rows)))
    with (OUT/'puppis_pilot.csv').open('w',newline='') as out:
        writer=csv.writer(out)
        writer.writerow(['source_id','neighbors','missing','primary_hits','weighted_hits'])
        for k,n,m,a,b in rows:
            writer.writerow([k,n,m,' '.join(a),' '.join(b)])


if __name__=='__main__':
    main()
