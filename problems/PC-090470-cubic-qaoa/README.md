# Depth-three QAOA for cubic MaxCut

**PC-90470.** The answer to [the accepted problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/3694) is **yes**. One set of tree-optimal angles attains the tree guarantee on every finite nonempty simple cubic graph. The proof is computer-assisted and awaits independent review.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

1. [SOLUTION.md](SOLUTION.md) states the theorem and proves the uniform graph inequality by charging the losses on short cycles to uncut edges. The payment coefficients are in [payments.txt](payments.txt).
2. [TREE.md](TREE.md) proves global optimality by eliminating the last angle and certifying the complement of a strictly concave neighborhood.
3. [PROOF.md](PROOF.md) contains the rational center, stationary point check, and the earlier restricted-family results. The complete proof uses only the local derivative argument and spin-history rules from this note.
4. [Research record](RESEARCH.md), [development trace](trace/README.md) and [verification log](check_output.txt) document the search and checks.

## Run the checks

Use a remote x86-64 Linux CPU with GCC, OpenMP, bash and Python 3.12. No network access, specialized solver, GPU or external Python package is needed for verification. Use round-to-nearest, 64 or more significand bits in long double, and keep assertions enabled.

~~~sh
bash verify.sh
EXTRA_CHECK=1 OMP_NUM_THREADS=3 bash verify.sh
~~~

The second run adds undefined-behavior and standard-library checks. The script regenerates the interpolation tables, skeletons and all cone evaluations. It does not read previous outputs or solve the optimization problem for payments. The expected final counts are 8,800 initial boxes, zero unresolved boxes, 123 skeletons and 930,449 cone representatives. The certificate uses 73 subboxes handled by local concavity. The secondary count verification agrees on all skeletons.

[Angular checks](tree-cert.log) · [Center upper bound](center.log) · [Graph check](allcert.log) · [Counting check](coverage.log) · [Separate build](cleancheck.log)

The Python and C++ programs were produced with AI assistance. Text and data CC BY 4.0. Code Apache-2.0.

