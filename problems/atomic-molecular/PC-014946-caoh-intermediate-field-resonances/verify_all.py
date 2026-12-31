"""Fast audit of the saved tables. See README.md for optional full C++ runs."""
import platform,shutil,sys,tempfile,subprocess,os
from pathlib import Path
import numpy as np
def find_scipy_openblas() -> tuple[str | None, str | None]:
    """Locate SciPy's bundled OpenBLAS shared library if present."""
    import scipy

    sp_dir = Path(scipy.__file__).resolve().parent
    candidates = []
    for base in [sp_dir.parent / "scipy.libs", sp_dir / ".libs", sp_dir.parent / "numpy.libs"]:
        if base.is_dir():
            candidates.extend(sorted(base.glob("libscipy_openblas*.so*")))
    if candidates:
        lib = candidates[0]
        return str(lib.parent), lib.name
    return None, None


def compile_cpp(src_path: Path, out_bin: Path) -> str:
    """Compile a C++17 solver with auto-detected LAPACK/BLAS backend."""
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("clang++")
    if not cxx:
        raise RuntimeError("No C++17 compiler (g++ or clang++) found.")

    base_flags = [cxx, "-O3", "-std=c++17"]
    omp_flags = ["-fopenmp"] if "clang" not in Path(cxx).name else []

    attempts: list[tuple[str, list[str]]] = []
    if platform.system() == "Darwin":
        attempts.append(("Accelerate", base_flags + omp_flags + [str(src_path), "-framework", "Accelerate", "-lm", "-o", str(out_bin)]))
    else:
        attempts.append(("system OpenBLAS", base_flags + omp_flags + [str(src_path), "-lopenblas", "-lm", "-o", str(out_bin)]))
        attempts.append(("system LAPACK+BLAS", base_flags + omp_flags + [str(src_path), "-llapack", "-lblas", "-lm", "-o", str(out_bin)]))

    sp_dir, sp_lib = find_scipy_openblas()
    if sp_dir and sp_lib:
        attempts.append((
            "SciPy OpenBLAS",
            base_flags + omp_flags + [
                "-DUSE_SCIPY_BLAS",
                str(src_path),
                f"-L{sp_dir}",
                f"-Wl,-rpath,{sp_dir}",
                f"-l:{sp_lib}",
                "-lm",
                "-o",
                str(out_bin),
            ],
        ))

    last_err = ""
    for label, cmd in attempts:
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode == 0:
            return label
        last_err = res.stderr.strip()
    raise RuntimeError(f"Failed to compile {src_path.name}. Last error:\n{last_err}")



if __name__=="__main__":
    import runpy
    runpy.run_path('certificate.py',run_name='__main__')
    runpy.run_path('convergence.py',run_name='__main__')
    runpy.run_path('dual.py',run_name='__main__')
