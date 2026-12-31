from pathlib import Path
import tempfile,subprocess
from verify_all import compile_cpp
with tempfile.TemporaryDirectory() as d:
    binary=Path(d)/'angular'
    print(compile_cpp(Path('angular.cpp'),binary),flush=True)
    subprocess.run([binary],check=True)
