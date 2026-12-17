# PC-90183 · Smaller escape-rate spectral disks in all six requested dimensions

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

**Partial result.** I obtain the following upper bounds for [PC-90183](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90183) using a new inequality on the space indexing the jumps. All bounds are for traceless jumps without a Hamiltonian, including noncommuting and nonnormal cases. The diagonal lower bounds from [proposal #1950](https://github.com/OpenRSI-Foundation/physics-commons/issues/1950) remain unchanged.

| Dimension | Lower bound | Previous upper bound | New upper bound, rounded up |
|---:|---:|---:|---:|
|3|9/8|271441/177120|1.426292|
|4|4/3|48841/29520|1.576942|
|5|25/16|588747/328000|1.738900|
|6|9/5|53824/27675|1.906777|
|7|100/49|1215245/578592|2.078241|
|8|9/4|207507/91840|2.252068|

The [proof and exact fractions](proof.md) give the mode-by-mode argument. The estimate removes over 78% of the earlier gap in dimension eight. It does not determine the optimum in any of the six dimensions.

## Reproduce

Run the following from this directory using Python 3.12.3.

~~~sh
python3 -B check.py
python3 -B stress.py
~~~

The first script uses only exact fractions and the standard library. It verifies the mixing constraints, the six disk coefficients and their strict improvement over the earlier six, then rejects larger trial weights. See [checked.txt](checked.txt). The second uses NumPy 2.4.3 to test complex contractions and equality cases of the auxiliary inequality. See [stress.txt](stress.txt). The numerical diagnostic is optional. The analytic argument requires expert review.

[Research record](log.md) · [Weight search and timestamps](trace) · [Original question in Chruściński et al.](https://arxiv.org/abs/2611.23556) · [Pinned earlier bounds and methods](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/f2b4db135f76414da29c0e21764eabdf2d453a1c/disk).

OpenAI Codex assisted with research, proof development, programming, checks and writing. Original text and data are licensed under CC BY 4.0 and original code under Apache-2.0. External material remains subject to its own terms.
