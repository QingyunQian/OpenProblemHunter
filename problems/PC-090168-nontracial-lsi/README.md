# PC-90168 · Exact 2-LSI tensorization for generalized depolarization

[Qingyun Qian](https://github.com/QingyunQian) · The Hong Kong University of Science and Technology (Guangzhou)

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90168) · [Full statement and normalization](https://github.com/OpenRSI-Foundation/physics-commons/issues/1785) · [Proof](proof.md) · [Work log](log.md) · [Selected execution records](trace/README.md)

I also submitted the problem proposal. The [QIQCOP Zoo entry](https://qiqc-op.com/problem/op_3966c7ac3eee354b/) records the underlying question.

## Result

Write $s$ for the least eigenvalue of the faithful stationary state $\sigma$ on a qudit of dimension $d\ge3$. With natural logarithms and the KMS convention in the statement, the claimed sharp constant for every number $n\ge1$ of identical sites is

$$
\alpha_2(\mathcal L_\sigma^{(n)})=\frac{1-2s}{\log((1-s)/s)} .
$$

The proof extends the block comparison in [Fang, version 2](https://arxiv.org/abs/2610.00187v2) to nonuniform local weights. Equation (1) in [proof.md](proof.md) applies to arbitrary matrices of rectangular blocks. This matters in the induction because the off-diagonal blocks of a positive operator can be non-Hermitian. A weighted contraction estimates each Dirichlet term, while the logarithmic contributions from opposite blocks of the dilation recover the relative entropy. A product observable realizes equality.

## Verification

The analytic argument in Sections 2–5 requires expert review. A compact scalar inequality in (7) is proved by an exhaustive rational subdivision in Section 6. Two separate implementations check the full parameter domain. Both use only the Python standard library. From this directory run

~~~sh
sha256sum -c SHA256SUMS
python3 -IS verify.py
python3 -IS independent.py
~~~

Python 3.12.3 was used for the first run. [Recorded output](proof-checks.txt) gives 1848 accepted rectangles for the integral formulas and 1650 for the Jensen argument. Each implementation constructs its own subdivision and fails on any unresolved leaf. Neither uses floating-point arithmetic or external input data.

An optional numerical diagnostic checks equality cases and perturbations of complex rectangular matrices with NumPy 2.4.3 and SciPy 1.17.1.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 smoke.py
~~~

The diagnostic has no role in the proof. There is no official checker verdict. This submission is for expert review.

## Sources and assistance

[Beigi, Datta and Rouzé](https://arxiv.org/abs/1804.10100) give the single-site formula and qubit results. [Dong et al.](https://arxiv.org/abs/2606.17729v3) give a dimension-free approximate bound. [Fang](https://arxiv.org/abs/2610.00187v2) supplies the tracial comparison and interpolation method. The new part proposed here is the weighted inequality and control of its additional scalar term at the sharp constant.

OpenAI GPT-6 in Codex assisted with research, proof development, coding, verification and drafting.

[Timestamped session excerpts](trace/session.jsonl) · [Provenance and reading guide](trace/README.md)
