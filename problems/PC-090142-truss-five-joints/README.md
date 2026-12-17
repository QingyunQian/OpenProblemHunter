# PC-90142 · The five-joint target is impossible

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

**Negative result for the separately scored case $k=5$.** The minimum real volume satisfies

$$
43.579105575998854953947811171126 < V_5 < 43.579105575998854953947811171127 .
$$

Every admissible truss with at most five joints therefore exceeds the strict target **43.5449125** in [PC-90142](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90142). The [example](submission/truss.json) is within $2\cdot10^{-32}$ of optimal. The construction is close to the five-joint design published with the task. The contribution is a global exclusion proof and the isolation of the minimizing design. My [previous submission #2010](https://github.com/OpenRSI-Foundation/physics-commons/issues/2010) concerns four joints only.

The [proof](proof.md) combines a piecewise-affine dual certificate on the joint positions with a local polynomial argument. The [12,236-row table](cover.txt) is plain text. The floating-point search is unnecessary for verification. [Research record](log.md) · [Search files](trace) · [File timestamps](times.txt).

## Verify from this directory

Tested with Python 3.12.3 and SymPy 1.14.0. Only the third command needs SymPy.

~~~sh
python3 -IS verify.py
python3 -IS second.py
python3 -B core.py --check-report
python3 -B controls.py
~~~

1. [Global verification](verification.txt) checks the partition and Bernstein coefficients with integers.
2. [Independent verification](second.txt) checks coverage by integration and recomputes coefficients with tensor interpolation.
3. [Local verification](local-check.txt) checks the exact signs, equilibrium, dual slack, Hessian bounds, optimum interval and agreement with the supplied checker report.
4. [Negative controls](controls.txt) test rejection of missing cells, a missing crossing disjunction, a misclassified cell and an altered field.

To reproduce the [official-format example output](check_output.txt), obtain the [pinned task](https://github.com/yuema137/physics-commons-tasks/tree/df5bca211c435c2e3e1af9bd97708b49a1cb4e97/tasks/michell-joint-limited). Set TASK to its michell-joint-limited directory, leaving baselines.json beside check.py.

~~~sh
python3 -IS "$TASK/verifier/check.py" submission
python3 -IS "$TASK/verifier/check.py" trace/crossing.json
~~~

The first design is valid and has exactly five joints. The flag improves_threshold is false, as required by the impossibility result. The second is an instructive [control](trace/crossing-verdict.json). Its volume is only $27041992/623275$, but its five nodes and one interior crossing count as **six joints**. Treating crossings as free would invalidate the five-joint lower bound.

The problem and scoring rules are due to the [proposer](https://github.com/OpenRSI-Foundation/physics-commons/issues/1774). See [Fairclough and Gilbert, Table 2](https://eprints.whiterose.ac.uk/id/eprint/152827/8/Fairclough-Gilbert2020_Article_LayoutOptimizationOfSimplified.pdf) for the rounded baseline. OpenAI Codex assisted in research, design, proof, verification and writing. Original text and data are licensed under CC BY 4.0 and original code under Apache-2.0. External work retains its own terms.
