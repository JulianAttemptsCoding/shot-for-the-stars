"""Physical consistency scenarios, without inferring a binding probability."""
from pathlib import Path
from math import hypot, sqrt, pi, sin, radians, isclose
import csv
from astropy.constants import GM_sun, au
from scipy.optimize import brentq

root = Path(__file__).resolve().parent

def rows(name):
    with (root/name).open(newline='', encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))

def run():
    gm = GM_sun.value/1e9  # km^3 / s^2
    au_km = au.value/1000
    masses = {r['source_id']:r for r in rows('cache/recheck_masses.csv')}
    orbit = {r['source_id']:r for r in rows('cache/orbits.csv')}
    stars = {r['source_id']:r for r in rows('cache/stars.csv')}
    out = []
    for a in rows('pairs.csv'):
        primary = a['sb1']
        companion = a['B'] if primary == a['A'] else a['A']
        m, o, c = masses[primary], orbit[primary], stars[companion]
        assert m['combination_method']=='SB1_M1'
        outer = float(a['mass_B' if primary==a['A'] else 'mass_A'])
        k = float(o['semi_amplitude_primary'])
        f = float(o['period'])*86400*k**3*(1-float(o['eccentricity'])**2)**1.5/(2*pi*gm)
        has_rv = bool(c['radial_velocity'])
        if has_rv:
            delta = float(c['radial_velocity'])-float(o['center_of_mass_velocity'])
            error = hypot(float(c['radial_velocity_error']),float(o['center_of_mass_velocity_error']))
            assert isclose(delta,float(a['drv']),abs_tol=.0001)
            assert isclose(error,float(a['edrv']),abs_tol=.0001)
        vt = float(a['vt'])
        s = float(a['s_au'])
        for model in ['catalog_low','edge_on','inclined_60']:
            m1 = float(m['m1_lower' if model=='catalog_low' else 'm1'])
            inc = 60 if model=='inclined_60' else 90
            m2 = float(m['m2_lower']) if model=='catalog_low' else brentq(
                lambda x:(x*sin(radians(inc)))**3/(m1+x)**2-f,0,50)
            total = m1+m2+outer
            for factor in [1,2,4]:
                esc = sqrt(2*gm*total/(s*factor*au_km))
                room = sqrt(max(0,esc**2-vt**2))
                out.append(dict(field=a['wds'],model=model,r_over_projected=factor,
                    mass_function=f,m1=m1,m2=m2,outer_est=outer,total_mass=total,vt=vt,
                    escape=esc,max_abs_radial=room,vt_too_large=vt>=esc,
                    radial=delta if has_rv else None,radial_sigma=error if has_rv else None,
                    speed=hypot(vt,delta) if has_rv else None,
                    speed_exceeds_escape=hypot(vt,delta)>=esc if has_rv else None))
    assert len(out)==54
    for field in {a['field'] for a in out}:
        group = [a for a in out if a['field']==field]
        assert group[0]['escape']<group[3]['escape']<group[6]['escape']
        assert isclose(group[3]['escape'],2*group[5]['escape'])
        if field=='07351-1212':
            assert all(t['speed'] is None and not t['vt_too_large'] for t in group)
        if field=='05178+5402':
            assert not group[3]['speed_exceeds_escape'] and group[5]['speed_exceeds_escape']
    with (root/'binding.csv').open('w',newline='') as dst:
        writer = csv.DictWriter(dst,fieldnames=out[0],lineterminator='\n')
        writer.writeheader()
        for r in out:
            writer.writerow({k:round(v,6) if isinstance(v,float) else v for k,v in r.items()})
    for t in out[3::9]:
        print(t['field'], *(round(t[k],3) for k in ['total_mass','escape','max_abs_radial']))

if __name__=='__main__':
    run()
