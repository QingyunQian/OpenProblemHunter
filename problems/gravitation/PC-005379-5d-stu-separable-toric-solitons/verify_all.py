import runpy
from pathlib import Path
if not __debug__:
    raise SystemExit('Please run with assertions enabled.')
for s in ('polynomial.py','fields.py','shoot.py'):
    print(s)
    runpy.run_path(str(Path(__file__).with_name(s)),run_name='__main__')
