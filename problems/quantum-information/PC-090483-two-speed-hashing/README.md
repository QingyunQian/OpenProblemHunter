# Two speeds in the Pauli hashing comparison

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

For [PC-90483](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90483), let $p$ be the **total** probability of a nonidentity qubit Pauli, equally divided among the three possibilities. A reliable stabilizer family with generator weight bounded by a constant $w$ has a strict rate gap from hashing for $0<p\le 0.1538015625$. There is no bound on how many checks meet a qubit.

The [proof](proof.md) gives
$$
 \limsup k/n\le 1-\frac{H_2(1-p,p/3,p/3,p/3)}{1-\alpha(0.523)^{w-1}}
$$
with $\alpha=0.0000029$ throughout this interval and $\alpha=0.0000065$ through $0.153800625$. The entropy inequality in the proof also applies to site-dependent laws that degrade to an endpoint by adding independent noise. The exact transition and the general channel classification remain open.

## What changed

The [earlier signed comparison](https://github.com/OpenRSI-Foundation/physics-commons/issues/13555) reached $0.15343$. Here the binary observations left by a partial disclosure evolve at a separately chosen speed. This permits the full odd series in the entropy argument and reduces the required pointwise test to a four-letter probability simplex.

## How to check the result

1. Read [the probabilistic comparison and rate consequence](proof.md) and [the curvature and rounding bounds](certificate.md).
2. Run **sh reproduce.sh** in this directory with GNU C++20 and Python 3. The [wrapper](reproduce.sh) checks the output against [the expected integers](verified.txt).
3. The [input table](shape_table.h) is shared by [the prior check](prior.cpp) and [the terminal integration](survival.py). See the [work log](log.md) and [selected verification records](trace/README.md) for scope and provenance.

The programs verify inequalities used in the proof. They do not check the analytic argument or solve the open classification.
