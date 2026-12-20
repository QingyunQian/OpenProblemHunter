# PC-90503 · Eight-output cubic distillation requires 56 inputs

**No 55-to-8 triorthogonal protocol has Z-distance at least three.** Together with the existing construction, this gives the exact minimum 56 in the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/3750).

The [proof](proof.md) first gives a ninth logical row for free. It then uses pair differences in a one-dimensional projection of the stabilizer columns. At the only unresolved higher rank, the projection can be chosen to leave exactly four doubled points and a 48-point cubic support. Reconstructing those four pairs leads to 746,248 compatible choices under the necessary local tests. All have Gram rank three or five. The required rank is nine.

We use the published [Wills–Jain–Singh classification through length 54](https://arxiv.org/html/2609.30860v1) as an input theorem. The computation below covers the new steps, including the origin choices, spaces with degenerate logical tensors, the lifts and a positive control.

## Reproduce

Use Linux with Bash, curl, GNU core utilities, Python 3.11 or newer, g++ with C++20 and OpenMP, and GMP development headers and library. Keep assertions enabled in the search and Python scripts. In this directory run

~~~sh
OMP_NUM_THREADS=10 bash replay.sh
~~~

The script works in a fresh temporary directory and leaves the intermediate lists available there. It downloads only two hash-pinned inputs for the graph computation from the [classification repository](https://github.com/AWillsQuantum/magic-state-distillation-classification/tree/8f618400d072d15669abc53e82ea905aefdf43e1/code/native). They are the affine graph wrapper and its upstream Bliss archive. Nonstandard GMP installations can use CPLUS_INCLUDE_PATH and GMP_LIB. The latter is a library file or linker flag. The graph dependency uses its upstream release compilation settings. The other programs retain assertions. See [recorded output](output.txt).

| Program | What to verify |
|---|---|
| [catalog.py](catalog.py) | Degree, weight, disjoint affine orbits, exact total mass, point symmetries, origin representatives and affine dimensions |
| [positive.py](positive.py) | Prior 56-input matrix, all moments, distinct nonzero syndromes and 224 weight-three logical errors |
| [spaces.cpp](spaces.cpp) | Common subspaces in echelon order, with the positive input in mode 8 and the three exclusion searches in modes 9, 7 and 6 |
| [lift.cpp](lift.cpp) | Every solution of the local binary systems modulo the common rows, cross-pair consistency, reconstructed mixed moments and two Gram rank checks |

[cubics.txt](cubics.txt) is a certificate. The orbit-mass check proves completeness directly. [generate.cpp](generate.cpp) is included to document how we obtained it. Its optional regeneration uses g++ in C++17 mode with optimization. It groups the cubic terms in six variables and the terms involving the seventh separately, merges equivalent leading forms and treats quadratic and affine terms under sampled stabilizers. Different standard library implementations can change the sampled generators. The proof only uses the verified certificate.

## Work record and credit

[Timestamped computational trajectory](trace/events.jsonl) contains redacted command and output excerpts, including the initial failed generator run, the successful orbit-mass check, exploratory filters, a second implementation of the subspace search in physical coordinates, and the final replay. Entries are ordered by tool completion time. Private paths, external excerpts and routine administration are omitted. The release replay omits the exploratory tensor-profile filter and the preliminary point-count filter. Its Gram ranks were checked by null-vector counting as well as elimination.

The upper-bound parameters come from [Jain, Wills and Singh](https://arxiv.org/abs/2610.06535). The block bases in the positive control are derived from [QArena distill submission 4](https://qarena.ai/b/distill/s/4), copyright QArena, [Apache-2.0](https://qarena.ai/a/539.json.license). We checked equality up to within-block permutations.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and data CC BY 4.0. Code Apache-2.0.
