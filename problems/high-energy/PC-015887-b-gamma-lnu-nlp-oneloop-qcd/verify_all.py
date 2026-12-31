"""Run the two independent parts of the revision from this directory."""
import subprocess,sys
from pathlib import Path
for script,ref in [('hc_projection.py','projection.txt'),('sensitivity.py','effects.txt')]:
    print(script,flush=True)
    result = subprocess.check_output([sys.executable,'-B',script],cwd=Path(__file__).resolve().parent,text=True)
    print(result,end='',flush=True)
    if script=='hc_projection.py':
        assert "coefficient invariant" in result and "133" in result
    else:
        assert result.count('CA=') == 8
        assert float(result.split()[-1])<0.00051
