# Reproducing the results

Work in this directory on a CPU server. All the reduced tables and the underlying run files are provided. The raw text files are small compared with the propagation and dense spectral work used to produce them. The calculation uses Linux x86-64, GCC 13.3, Python 3.12.3, NumPy 2.2.6, SciPy 1.15.3, and python-flint 0.9.0. Keep assertions enabled. Use a C++17 compiler with `__int128` and overflow builtins. The long-double cross-check needs a wider type than double. The spectral test writes a native-endian scratch file read on the same machine.

## Quick verification

Run `python3 -IB check.py`. It limits BLAS threads inside the process. It works from the published files, without downloading anything. [output.txt](output.txt) is the reference run. Specifically it does the following.

1. Rebuild all 13 CSV tables from the run files. Check the keys, row counts, norms, subset relations, monotonicity of survival, classical moments, and cumulative flux counts. Check tables against their saved versions with numerical tolerance. Recompute the statistical comparisons including the long-time inequality and noise tests.
2. Compare two separately ordered FFT loops where the data overlap. Check a dense chirp implementation on the entire 32768-step closed and monitored experiment at $`N=42,k=.28`$ and at a displaced and offset $`N=54`$ example over 256 steps. Check total detected plus surviving mass.
3. In a temporary directory compile the integer verifier and the classical, flux and long-time kernels. Compare the first six classical iterates with the unshifted formulas, run a small ensemble, invert map steps and check the unrestricted exit flux. Check cell reversals, the segment implementation and numerical inequalities for the concave bound.
4. Check the shape and inequalities of all certificate summaries. Rebuild the entire eigenvalue and eigenvector validation at $`N=42,k=.28`$, comparing the resulting enclosures by overlap. The other rows can be regenerated as described below.
5. Check every return-score index against the public input file, reevaluate a subset in balls, and verify the confidence tests with exact integer products. To reevaluate **every** observation run `python3 -IB memory_check.py --full`. The production precision and stored scores use the stated software versions.

The short check does **not** regenerate all long trajectories or the eleven other dense diagonalizations. To redraw the figure run `python3 -IB chart.py`. To also rewrite the CSV tables from the raw data, run `bash tables.sh` in a working copy.

## Regeneration

In a clean directory containing copies of the `.py`, `.cpp` and `.sh` files and `draws.bin`, activate a Python environment with the dependencies above and run `bash regenerate.sh`. The script explicitly lists every production command, including flags and seeds or the source files setting them. The serial version is expensive. Independent $`k`$, packet families, and the four `limits.sh` argument pairs can be distributed across CPU workers. Each job uses one FFT or BLAS thread. If `draws.bin` is omitted a new random sample is generated for the return test. The integer score files and resulting bounds will then change.

* [waves.py](waves.py) propagates both unobserved and monitored packets. [observe.py](observe.py) extends the monitored series to the two largest sizes. [profiles.py](profiles.py) puts a block boundary at the next FFT input and also records the momentum profile. [rest.py](rest.py) and [pair.py](pair.py) call this same interface for the other grids and additional tests.
* [classical.cpp](classical.cpp) simulates matched packets. [fine.cpp](fine.cpp) and [pair.cpp](pair.cpp) call the same routine with new streams. [spread.cpp](spread.cpp) and [spread.py](spread.py) give the every-step circular statistics. [noise.py](noise.py) handles both sides of the stochastic intervention.
* [flux.cpp](flux.cpp) runs the inverse-map first-return calculation. [limit.cpp](limit.cpp) uses packet-centered and uniform segments for a separate bound. [limits.sh](limits.sh) specifies all its production runs.
* [memory.py](memory.py) turns the shared public bit strings into upward-rounded return scores. [memory_check.py](memory_check.py) certifies their statistical comparison. [spectrum.py](spectrum.py), [certify.py](certify.py) and [verify.cpp](verify.cpp) are sufficient with `waves.py` to repeat just the infinite-time quantum calculation. Compile with `g++ -std=c++17 -O3 -ffp-contract=off verify.cpp -o verify`. Then for example `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B certify.py new.dat 98 126` runs both parameters at the two largest validated sizes. Use an unused output name. The largest scratch file is about 1 GB and intermediate matrices need several GB of RAM. Compare validated intervals rather than requiring bitwise equal candidate vectors.

Chaotic trajectories can diverge across math libraries, instruction sets or revisions. For independent regenerations compare ensembles within sampling errors. The original tables should reproduce from the archived counts. Start with unmodified data for the quick check. A few producer scripts support restart by key, so a clean directory matters for regeneration. The noise and extended-precision controls use distinct streams as specified in the code. The exploration log contains earlier pilot settings and diagnostics as well as production runs.

## File key

In most tables `K` is $`1000k`$ where $`k=K_1`$. The `q28.dat`, `q29.dat` and `observe*.dat` files instead give decimal $`k`$. All blocks use `begin < t ≤ end`. Classical rows with `end=0` give the initial state, excluded from cumulative detection.

| Files | Contents |
|---|---|
| `cK_0.dat`, `fine.dat` | Centered ensembles at 16 and two finer sizes, 16384 trajectories per row group |
| `cK_1.dat`, `cK_2.dat`, `cK_3.dat` | Longer, modified packets and small cube, and extended precision respectively |
| `q28.dat`, `q29.dat`, `observeK.dat` | Closed observables and survival after removing detected mass. The unused closed columns in monitored rows are zero |
| `restK.dat`, `largeK.dat`, `twistK.dat`, `packetK.dat`, `longK.dat` | Closed observables and normalized discrete momentum probabilities in FFT order. The last column before those probabilities is sampled return fidelity |
| `pairc.dat`, `pairq.dat` | Additional $`N=98,198`$, $`k=.29`$ time and offset checks |
| `spcK.dat`, `spqK.dat` | Circular spreading checks at $`N=98,126,198`$, with complete time sampling |
| `noiseK.dat` | One row per schedule, with impulse counts, classical visit totals and quantum occupancies |
| `fluxK.dat`, `adjacent.dat` | $`1000k`$, number of starting points, total inverse steps, depth and counts in bins of $`2\lvert p_2\rvert`$ |
| `limits/K-w-j-id.dat` | Two independent parts for each calculation. At $`j=15`$ rows are uniform-segment hit counts. Otherwise each gives the packet component, central-copy validity flag, Gaussian exponent $`d`$, backward step count at the largest horizon, then a group per horizon containing the exit count and six means of the retained exponentials in increasing $`N`$ order |
| `draws.bin`, `returnN-K.dat` | Independent random input rows for the memory calculation, then the lag and upward score for each row, as specified in [memory.md](memory.md) |
| `cert2.dat` | Integer endpoint summaries, decoded in [the spectral proof](spectrum.md) |

All text run files use headers with the conventions in their producer. In `tables/`, [timeline](tables/timeline.csv) and [comparison](tables/comparison.csv) give every primary block and the last primary block respectively. `core` uses both centered coordinates within $`1/8`$ and `either` uses at least one outside $`1/4`$. `participation` is the reciprocal of $`N^2`$ times the block mean of the position inverse participation ratio. `pr` in the length diagnostics instead uses the time-averaged momentum distribution. `hit` always refers to the classical first-visit event through the block endpoint.

In the earliest windows a classical lower confidence endpoint can round down to zero. The upper ratio endpoint `inf` means no finite bound is obtained from that interval. The code would also leave `R` empty if a point estimate were zero. No pseudo-count is used. All late primary ratios have strictly positive denominators.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
