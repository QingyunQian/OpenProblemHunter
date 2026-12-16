"""Positive control for the PC-90107 search. Run python3 positive.py.

Only change the weight cutoff. The schedule is still the weight-30
schedule, so this is a detection check on one orbit, not a weight-31
exclusion. An actual weight-31 support must be recovered and validated.
"""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import re
import resource
import signal
import subprocess
import tempfile

if not __debug__:
    raise RuntimeError("Enable assertions")

resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
source = Path('bound30.cpp').read_text()
token = 'Lim=X?39:30;'
assert source.count(token) == 1
with tempfile.TemporaryDirectory() as tmp:
    src = Path(tmp) / 'positive.cpp'
    exe = Path(tmp) / 'positive'
    src.write_text(source.replace(token, 'Lim=X?39:31;'))
    subprocess.run(['g++', '-std=c++20', '-O3', '-march=native', str(src),
                    '-o', str(exe)], check=True)
    # Zero-based orbit 298 under the left vertex ordering.
    with open('gen8.txt') as f:
        result = subprocess.run([str(exe), '298', '1225', '1225', '0', '0'],
                                stdin=f, text=True, capture_output=True)
    assert result.returncode == -signal.SIGABRT, (result.stdout, result.stderr)
    print('Expected positive detection at raised cutoff 31')
    print(result.stderr.strip())
match = re.fullmatch(r'low weight completion Fmask=(\d+) budget=(\d+) '
                     r'floor=(\d+) tag=(\d+)\s+((?:\d+\s+){4})',
                     result.stderr)
assert match and tuple(map(int, match.groups()[:3])) == (312320, 25, 3)
mask = int(match[1])
tag = int(match[4])
blocks = [j for j in range(20) if mask >> j & 1]
masks = list(map(int, match[5].split()))
base = sum(1 << (20*j+u) for u,m in zip(blocks,masks)
           for j in range(56) if m >> j & 1)
assert base.bit_count() == 25
with open('gen8.txt') as f:
    assert f.readline().split() == ['20', '16', '56', '4']
    for _ in range(1120):
        f.readline()
    assert f.readline().split() == ['20', '12', '56', '4']
    columns = []
    for _ in range(1120):
        u,v,a,b,t = map(int, f.readline().split())
        columns.append(t | (a << (4+12*u)) | (b << (4+12*(20+v))))

def syndrome_and_tag(word):
    acc = 0
    while word:
        bit = word & -word
        acc ^= columns[bit.bit_length() - 1]
        word ^= bit
    return acc

# Recover both exterior words of weight three directly from the checks.
target = syndrome_and_tag(base) ^ tag
seen = defaultdict(list)
recovered = set()
for u in range(20):
    if u in blocks:
        continue
    for triple in combinations(range(56), 3):
        word = sum(1 << (20*j+u) for j in triple)
        check = syndrome_and_tag(word)
        if (check >> 4) & ((1 << 240) - 1):
            continue
        for v, other in seen[check ^ target]:
            if v == u:
                continue
            z = word ^ other ^ base
            assert z.bit_count() == 31 and syndrome_and_tag(z) == tag != 0
            recovered.add(z)
        seen[check].append((u,word))

assert recovered
for z in sorted(recovered):
    support = [i for i in range(1120) if z >> i & 1]
    print('Recovered weight-31 Z witness, zero-based qubit indices', support)
print("Positive control passed")
