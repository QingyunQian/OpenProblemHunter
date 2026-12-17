# A lower Coulomb energy for 700 charges in the unit disk

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

The [PC-90185 statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/1968) asks for a witness at one or more sizes. For the 700 points in [submission/n700.txt](submission/n700.txt) the original checker certifies

$$E\le 356599.603004625 < 356599.638937 = r_{700}-10^{-4}.$$

The improvement against the listed record $356599.639037$ is at least **0.036032375**. No rescaling was needed. There are 217 points within $10^{-9}$ of the largest radius. This gives a strict upper bound on the minimum. Global optimality and the other sizes are outside this claim.

## Check the witness

From this directory run the following commands. The first check uses only Python 3.8+ with the standard library. The second needs NumPy and the [pinned checker by Y. Sultan Abylkairov](https://github.com/sultan11th/thomson-disk/tree/be5c7db4acf8c13339f306a10acf514fc329f7e7).

~~~sh
python3 -IS verify.py
git clone https://github.com/sultan11th/thomson-disk.git checker
git -C checker checkout --detach be5c7db4acf8c13339f306a10acf514fc329f7e7
(cd submission && python3 ../checker/check_disk.py --workers 1 n700.txt)
~~~

See [check_output.txt](check_output.txt) for the full verdict. The SHA-256 of the input is
~~~text
42f8afce2dd9ff65d12c08e1b536e2d5bf414b01d89d8dea934fd15090544b4a
~~~

## Why the integer bound works

[verify.py](verify.py) parses the actual file as integer coordinates in units of $1/S$, with $S=10^{20}$. It checks the count, the disk inequality $x_i^2+y_i^2\le S^2$ and pairwise distinctness. For a pair put $D=(x_i-x_j)^2+(y_i-y_j)^2$ in these integer units. The physical energy contribution is $S/\sqrt D$. With $U=10^{22}$ compute

$$k=\operatorname{isqrt}\left(\left\lfloor (US)^2/D\right\rfloor\right).$$

The two integer comparisons $k^2D\le(US)^2<(k+1)^2D$ imply $k/U\le S/\sqrt D <(k+1)/U$. Summing over all 244650 pairs gives

~~~text
356599.6030046234980877965013 <= E < 356599.6030046234980878209663
~~~

This certificate depends only on the coordinates. It uses no force calculation or assumption of convergence.

## How the configuration was found

We held the first 217 charges on the rim using angles. We relaxed the other 483 in Cartesian coordinates with a radial penalty near the wall. A Fourier preconditioner on the rim and radial weights inside improved L-BFGS convergence. We compared changes to the core, local changes around defects in the Delaunay triangulation, and transfers between shells.

Both decisive moves were shell transfers. Sort by decreasing radius with zero-based ranks. Move the charge at rank $i$ to the radius of rank $i-1$ and the angle of rank $i-13$ plus 0.05 radians, then relax. Do this for $i=518$, sort the relaxed configuration again and repeat with $i=316$. Four more relaxation calls gave the final candidate. We contracted all coordinates by $1-2\cdot10^{-16}$ before rounding to 20 places and checked feasibility exactly.

To reproduce these steps, work in a scratch copy of [search](search). The original CPU run used Python 3.12.3, NumPy 2.4.3, SciPy 1.17.1 and a processor with AVX-512. Search programs overwrite their outputs.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
g++ -O3 -march=native -mprefer-vector-width=512 -ffast-math -fopenmp-simd -shared -fPIC -o force.so force.cpp
python3 replay.py
python3 -IS exact.py replay.txt
~~~

The replay reproduced the submitted file byte for byte on the search host. Floating-point trajectories can differ elsewhere. To regenerate the submitted decimals directly, run `python3 -IS exact.py polished.txt` in the scratch copy. Use the actual submission for scoring.

[Work log](log.md) · [Redacted run records](trace/README.md)

The comparison is with the Maissouradze 2026 value as tabulated in [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1968) and encoded in [the checker](https://github.com/sultan11th/thomson-disk/blob/be5c7db4acf8c13339f306a10acf514fc329f7e7/check_disk.py). We did not start from the published record coordinates. The earlier 500-charge search used the checker's spiral baseline. Acknowledgment goes to the proposer for the problem, baseline and checker.

OpenAI Codex assisted with the search, code, verification and writing. Text and data are under CC BY 4.0. Original code is under Apache-2.0.
