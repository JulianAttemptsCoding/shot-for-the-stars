"""Collect the finished work in moonshot/FINAL. Run from anywhere: python moonshot/tools/build_final.py
The originals stay in their folders; edit those, then run this again. FINAL/README.md is written by hand and kept."""
import os, re, shutil, zipfile
M = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); F = M + '/FINAL'; os.makedirs(F, exist_ok=True)
for f in os.listdir(F):
    if f != 'README.md' and os.path.isfile(F + '/' + f): os.remove(F + '/' + f)
# papers in the journal's format, without the author's e-mail address (this folder is public)
import subprocess, sys, tempfile
W = tempfile.mkdtemp(); print(subprocess.run([sys.executable, M + '/tools/build_papers.py', W], capture_output=True, text=True).stdout)
for src, dst in (('juan_white_dwarfs', 'paper1_white_dwarfs'), ('juan_low_mass_stars', 'paper2_red_dwarfs'), ('juan_gaia_orbits', 'paper3_false_gaia_orbits')):
    shutil.copy(f'{W}/{src}/{src}.pdf', f'{F}/{dst}.pdf'); shutil.copy(f'{W}/{src}.zip', f'{F}/{dst}_latex.zip')
shutil.rmtree(W)
with zipfile.ZipFile(F + '/circle_packings.zip', 'w', zipfile.ZIP_DEFLATED) as z:
    for f in sorted(os.listdir(M + '/packings/pck')): z.write(f'{M}/packings/pck/{f}', f)
shutil.copy(M + '/packings/records.csv', F + '/circle_packings_list.csv')
for a, b in (('julian_ships.zip', 'moving_patterns.zip'), ('named_ships.png', 'moving_patterns_named.png'), ('lines_5s.txt', 'moving_patterns_5s_lines.txt')): shutil.copy(f'{M}/ca_ships/{a}', f'{F}/{b}')
for f in sorted(os.listdir(F)): print(f'{os.path.getsize(F + "/" + f) / 1024:8.0f} KB  {f}')
