"""Put the finder's name into every packing file and rebuild FINAL/. usage: python set_name.py "Your Name" """
import sys, os, glob, subprocess
H = os.path.dirname(os.path.abspath(__file__)); name = ' '.join(sys.argv[1:]).strip(); assert name, __doc__
F = sorted(glob.glob(H + '/pck/*.pck'))
for f in F:
    L = open(f, encoding='utf-8').read().split('\n'); L[1] = name; open(f, 'w', encoding='utf-8', newline='\n').write('\n'.join(L))
print(len(F), 'files now carry the name', name); subprocess.run([sys.executable, H + '/../tools/build_final.py'], check=True)
