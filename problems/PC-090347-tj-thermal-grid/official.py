"""Optional replay of the official consistency checker."""
from pathlib import Path
from hashlib import sha256
import sys,subprocess,urllib.request
ref="6b5f6c4db0f3e17fc62750c62e404434a3df9abf"
repo="wjw12/openrsi-tj-curie-sizes"
dest=Path(sys.argv[1]) if len(sys.argv)>1 else Path('reference')
dest.mkdir(exist_ok=True)
for line in Path("reference.sha").read_text().splitlines():
    sha,fn=line.split()
    p=dest/fn
    if not p.exists():
        with urllib.request.urlopen('https://raw.githubusercontent.com/'+repo+'/'+ref+'/'+fn,timeout=30) as f:
            raw=f.read()
        if sha256(raw.strip()).hexdigest()!=sha:raise ValueError(fn)
        p.write_bytes(raw)
    if sha256(p.read_bytes().strip()).hexdigest()!=sha:raise ValueError(fn)
subprocess.run([sys.executable,'-BIS',str(dest/'check.py'),'submission.json'],check=True)

