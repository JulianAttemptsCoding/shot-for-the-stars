"""Run in an extracted review copy with Python 3.10+."""
from hashlib import sha256
from pathlib import Path
import subprocess, sys
root=Path(__file__).resolve().parent

def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    def integrity():
        if (root/'LAB-SHA256SUMS').exists():
            for entry in (root/'LAB-SHA256SUMS').read_text().splitlines():
                h,f=entry.split('  ',1)
                assert sha256((root/f).read_bytes()).hexdigest()==h,f
    integrity()
    tasks=['knight_collisions/check.py','knight_collisions/prove.py',
           'knight_circuit/check.py','knight_fanout/check.py','knight_adder/half.py',
           'knight_adder/full.py','knight_adder/width.py','knight_adder/arithmetic.py',
           'knight_adder/independent.py','knight_adder/audit_engine.py',
           'knight_adder/stream_bound.py','knight_adder/word_stream.py',
           'knight_adder/stream_slope.py','knight_adder/audit_slope.py',
           'knight_adder/stream_limit.py','knight_adder/window_update.py',
           'knight_review/verify.py',
           'knight_isolation/check.py','knight_three/verify.py']
    if '--full' in sys.argv:
        tasks+=['knight_adder/alignment.py','knight_collisions/scatter.py','knight_collisions/six_census.py',
                'knight_isolation/census.py','knight_isolation/check.py --full',
                'knight_three/verify.py --full','knight_review/census.py']
    for task in tasks:
        print('Checking',task,flush=True)
        subprocess.run([sys.executable,'-X','utf8',*task.split()],cwd=root,check=True)
    integrity()
    print('PASS all requested checks')

if __name__=='__main__':
    main()
