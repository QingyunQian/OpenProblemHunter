"""Exact tests of the revised claims. No lasing statistics are assumed."""
import runpy
for filename in ('phase.py','quantile.py'):
    runpy.run_path(filename,run_name='__main__')
