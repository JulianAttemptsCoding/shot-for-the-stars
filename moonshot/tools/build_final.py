"""Collect the finished work in moonshot/FINAL. Run from anywhere: python moonshot/tools/build_final.py
The originals stay in their folders; edit those, then run this again. FINAL/README.md is written by hand and kept."""
import os, re, shutil, zipfile
M = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); F = M + '/FINAL'; os.makedirs(F, exist_ok=True)
for f in os.listdir(F):
    if f != 'README.md' and os.path.isfile(F + '/' + f): os.remove(F + '/' + f)
for src, dst in (('kepler1541', 'paper1_white_dwarfs'), ('longp_eb', 'paper2_red_dwarfs'), ('rv_first', 'paper3_false_gaia_orbits')):
    shutil.copy(f'{M}/{src}/note.pdf', f'{F}/{dst}.pdf')
    with zipfile.ZipFile(f'{F}/{dst}_latex.zip', 'w', zipfile.ZIP_DEFLATED) as z:
        t = open(f'{M}/{src}/note.tex', encoding='utf-8').read(); z.writestr('note.tex', t); z.write(M + '/tools/aastex701.cls', 'aastex701.cls')
        for g in re.findall(r'\{([\w.-]+\.(?:png|pdf))\}', t): z.write(f'{M}/{src}/{g}', g)
with zipfile.ZipFile(F + '/circle_packings.zip', 'w', zipfile.ZIP_DEFLATED) as z:
    for f in sorted(os.listdir(M + '/packings/pck')): z.write(f'{M}/packings/pck/{f}', f)
shutil.copy(M + '/packings/records.csv', F + '/circle_packings_list.csv')
for a, b in (('julian_ships.zip', 'moving_patterns.zip'), ('named_ships.png', 'moving_patterns_named.png'), ('lines_5s.txt', 'moving_patterns_5s_lines.txt')): shutil.copy(f'{M}/ca_ships/{a}', f'{F}/{b}')
for f in sorted(os.listdir(F)): print(f'{os.path.getsize(F + "/" + f) / 1024:8.0f} KB  {f}')
