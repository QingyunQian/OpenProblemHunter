# PC-90116 · A fixed binary aperture with continuous minimum gain above 5.55884

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

**The continuous minimum lies in [5.558843, 5.559267].** This is a construction bound in Yue Ma's [specified model](https://github.com/OpenRSI-Foundation/physics-commons/issues/890). It exceeds the target 5.484789 and the upper witness 5.556881 in [#1700](https://github.com/OpenRSI-Foundation/physics-commons/issues/1700). The construction is a fixed binary union of 48,400 squares. Each square has physical side 3/22 mm. The exact total open area is 900 mm². I make no claim of global optimality.

[Geometry](submission/aperture.json) · [Proof](proof.md) · [Independent certificate](certificate.json) · [Original worker output](check_output.txt) · [Research history](trace/events.md) · [Log](log.md)

**Review status.** The unmodified default worker validated the geometry and enclosed the full continuum in [4.073054560666016, 5.574079007859022]. It returned exit 1 and `task_completed: false`. The strict gain improvement comes from the independent mathematical certificate and requires expert review. The independent program proves a bound only for the stated square-grid class.

## Reproduce the independent certificate

From this folder, using Python 3.12 and its standard library, run

```sh
python3 -IS test_certificate.py
python3 -IS verify_all.py > replay.json
sha256sum replay.json
```

The full replay SHA-256 on both CPUs was `fad29a6dd8a13b1b4b167ca7b7d841ef4320ca3f4e5227cee22af504a33945af`. The [summary](certificate.json) transcribes the terminal output with the long `lower_exact` fraction omitted. The original worker output is transcribed in full.

The proof reads only the supplied aperture. The test covers constant checks, all degree-seven stencil moments, axis ordering and invalid geometries. The verifier recomputes the input hash, works with integers and rational numbers, and exits successfully when its own lower bound beats the frozen comparison. No stored result is read by the proof. The same output was obtained under `python3 -OIS verify_all.py` on a second CPU. Individual full runs took under four minutes on the tested CPUs.

## Reproduce the comparison

The comparison is optional. Download the [pinned radius-216 input from #1700](https://github.com/DelicateNorman/pc-90116/blob/bce8d5dbe545e163cdb0c03c4c6b317f7d8f0359/submission/aperture.json) as `other.json`. Then run

```sh
python3 -IS compare.py other.json
```

This checks the SHA-256 and geometry and evaluates one corner. Its upper bound 5.556880559 on that point also bounds the competitor's minimum. See the [point receipt](point1700.json). The competing geometry is not redistributed here.

## Reproduce the original worker

Use the [task at revision efb4784](https://github.com/yuema137/physics-commons-tasks/tree/efb478415d162954a8fbad08c9180fbb94e68978/tasks/broadband-acoustic-lens) with its pinned python-flint 0.8.0. Run from the upstream task directory with the path to this folder's submission.

```sh
python3 verifier/check.py /path/to/submission/aperture.json
```

The published receipt records the original settings and output. All numerical claims in the proof are for the given Fresnel model and coherent disk receiver. They do not describe an experimental measurement.
