from pathlib import Path
import tempfile,subprocess
with tempfile.TemporaryDirectory() as d:
    e=Path(d)/"bins"
    subprocess.run(["g++","-O3","-std=c++17","resolved.cpp","-o",e],check=True)
    subprocess.run([e],check=True)
