"""Independent checker for mixed binary/ternary codes. Reads only the code file.
usage: python -I check_mixed.py codefile m n d
A line is one codeword: m symbols from {0,1} followed by n symbols from {0,1,2} (spaces ignored).
Prints the number of distinct words, the minimum pairwise Hamming distance, and PASS/FAIL against d."""
import sys
import numpy as np

path, m, n, d = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
words = []
for line in open(path, encoding='ascii'):
    s = line.strip().replace(' ', '')
    if not s:
        continue
    if len(s) != m + n:
        sys.exit(f'FAIL: word of length {len(s)} (expected {m + n}): {s}')
    if any(c not in '01' for c in s[:m]) or any(c not in '012' for c in s[m:]):
        sys.exit(f'FAIL: bad symbol in {s}')
    words.append([int(c) for c in s])
A = np.array(words, dtype=np.int8)
distinct = len({tuple(r) for r in A.tolist()})
mind = m + n + 1
for i in range(0, len(A), 512):
    blk = A[i:i + 512]
    dd = (blk[:, None, :] != A[None, :, :]).sum(axis=2)
    for k in range(len(blk)):
        dd[k, i + k] = m + n + 1  # ignore self
    mind = min(mind, int(dd.min()))
ok = distinct == len(A) and mind >= d
print(f'{path}: {len(A)} words, {distinct} distinct, min distance {mind}, required {d}: {"PASS" if ok else "FAIL"}')
sys.exit(0 if ok else 1)
