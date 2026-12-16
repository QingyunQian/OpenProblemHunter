"""Run the small control tests alongside search.cpp and columns.txt."""
from pathlib import Path
import hashlib
import shutil
import subprocess
import tempfile

root = Path(__file__).resolve().parent
src = (root / 'search.cpp').read_text()
print('search.cpp SHA-256', hashlib.sha256(src.encode()).hexdigest(), flush=True)
engine, marker, _ = src.partition('\nint main(')
if not marker:
    raise ValueError('missing CLI entry point')
with tempfile.TemporaryDirectory() as folder:
    base = Path(folder)
    for name in ('positive.cpp', 'columns.txt'):
        shutil.copyfile(root / name, base / name)
    for show in (False, True):
        print('Reporter threshold', 24 if show else 20, flush=True)
        s = engine
        flags = []
        if show:
            for old, new in [('if(!n||n>20)return;', 'if(!n||n>24)return;'),
                             ('\n abort();','\n return;')]:
                if s.count(old) != 1:
                    raise ValueError('unexpected reporter')
                s = s.replace(old, new)
            flags.append('-DSHOW24')
        (base / 'search.cpp').write_text(s)
        subprocess.run(['g++', '-std=c++20', '-O3', '-march=native', *flags,
                        'positive.cpp', '-o', 'control'], cwd=base, check=True)
        subprocess.run(['./control'], cwd=base, check=True)
