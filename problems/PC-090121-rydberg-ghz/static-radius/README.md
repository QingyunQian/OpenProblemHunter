# PC-90121 · Shorter Rydberg GHZ pulses and a certified error radius

**Qingyun Qian** · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

The total duration is **51.967081807755**, down from 52.316368634631 in [#1782](https://github.com/OpenRSI-Foundation/physics-commons/issues/1782). The improvement is 0.66764% at the same segment counts. These are constructive upper bounds on the minimum durations.

| Atoms | Segments | Prior time | New time | Nominal fidelity |
|---:|---:|---:|---:|---:|
| 4 | 24 | 7.915531 | 7.914193 | 0.9999003704 |
| 6 | 36 | 14.539543 | 14.455842 | 0.9995018654 |
| 8 | 64 | 29.861295 | 29.597047 | 0.9990051866 |

At eight atoms the endpoint average is 0.995827766568. The [proof](proof.md) encloses the largest symmetric static error radius for fidelity at least 0.995 between 2.1157293980% and 2.1157293986%. Even allowing a separate additive multiplier error of up to 0.00002 on each segment on top of a common error of at most 2%, fidelity stays above 0.995. These statements concern the specified coherent dynamics.

[Schedules](submission/submission.json) · [Benchmark](check_output.txt) · [Sparse replay](independent.txt) · [Interval certificate](radius.txt) · [Work log](log.md) · [Research records](trace)

## Reproduction

Use Python 3.12, NumPy 2.4.3, SciPy 1.17.1 and python-flint 0.9.0 on Linux. From this directory, obtain the two pinned external resources in separate directories. The check uses the original benchmark, which is supplied by the proposer. Physics Commons lists this task for expert review.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
git clone https://github.com/radiatus-generis/rydberg-ghz-transfer.git task
git -C task checkout --detach f4895731b565c6f23c56ad9e67653943107b577e
git clone https://github.com/DelicateNorman/pc-90121.git dn
git -C dn checkout --detach 695eb7915bb097dd98e32fe476e604f5aaf51019
(cd task && sha256sum -c SHA256SUMS && python3 -m src.check --target ../submission/submission.json)
python3 verify_ghz.py submission/submission.json
PYTHONPATH="$PWD/dn" python3 radius.py submission/submission.json 6 28
~~~

The expected SHA-256 of the external rigor.py is b6c368dfa9eb0530634f19996c5213bad15c04718aa4ca049a09ec88a385e516. No part of the search is needed to validate the supplied arrays.

To replay the search, use a fresh directory containing task, dn and trace as above. The three first-pass runs use project.py with arguments "1 350 best4", "2 480 best6" and "3 160 best8". Run trace/combine.py best round1.json. Use trace/continue.py with "1 500 next4 round1.json", "2 650 next6 round1.json" and "3 210 next8 round1.json". Run trace/combine.py next round2.json. Pass the resulting first two schedules in round2.json to the same script using "1 950 further4 round2.json" and "2 1350 further6 round2.json". Copy next8.json to further8.json and run trace/combine.py further result.json. Set PYTHONPATH to the absolute task directory. The logs show the exact intermediate files used. Floating-point optimization paths can vary with libraries.

## Attribution

[Demetrio Belenky, #1229](https://github.com/OpenRSI-Foundation/physics-commons/issues/1229) supplied the task and reference implementation. The optimizer builds on [my earlier submission, #1729](https://github.com/OpenRSI-Foundation/physics-commons/issues/1729). It starts from [Zhang and Cui's published controls](https://github.com/DelicateNorman/pc-90121/tree/695eb7915bb097dd98e32fe476e604f5aaf51019), and the radius analysis reuses their pointwise evaluator and interpolation method, as credited in the proof. OpenAI Codex assisted with search, programming, verification and writing. The development logs are redacted excerpts. The external repositories remain subject to their own terms. Original text and data are released under CC BY 4.0 and original code under Apache-2.0.

## Supplemental GPU diagnostic

[CUDA code and output](pilot) test 1,001 static scales from 0.975 through 1.025 and 1,047 signed segment-error patterns at bias ±0.02. Each block propagates one eight-spin state in the 256-dimensional basis, with scalar energy centering, subdivisions and a degree-22 exponential Taylor action. This is a floating-point diagnostic. The proof above uses the integer propagator and the analytic perturbation bound.

Run prepare.py inside pilot. Compile batch.cu with compile.py on the CPU host using the CUDA 12.1 NVRTC library on LD_LIBRARY_PATH. Transfer batch.cubin, inputs.bin and launch.py to the A800. Run launch.py with a single visible GPU, then transfer out.bin to the CPU host and run check_gpu.py. The timings in kernel.txt are for one diagnostic launch, without compilation, driver setup or transfers.
