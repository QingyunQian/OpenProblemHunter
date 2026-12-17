# PC-90214 · Local conserved operators at z = −1

[Qingyun Qian](https://github.com/QingyunQian) · The Hong Kong University of Science and Technology (Guangzhou)

[Proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/2211) · [Free Lie algebra](free-lie.md) · [Path classification](paths.md) · [Research log](log.md) · [Recorded trajectory](trace/README.md)

The exceptional activity supports exponentially many linearly independent local charges modulo scalars. The known width-five example and one of the new width-nine examples generate a free Lie algebra under commutators. Each generator commutes with the transfer matrix. Their mutual commutator has exact width fourteen. This construction does not require the auxiliary path reduction.

The second proof classifies the equal-image path space by blocks of lengths four and five and uses it to bound the number of possible new top coefficients. Together with four exact witnesses it gives the following dimensions of the space of charges of range **at most** the stated width, modulo scalars.

| Width | 1–4 | 5–8 | 9 | 10–12 |
|---|---:|---:|---:|---:|
| Dimension | 0 | 2 | 4 | 6 |

This is a complementary result at the exceptional point. [#2348](https://github.com/OpenRSI-Foundation/physics-commons/issues/2348) and [#2363](https://github.com/OpenRSI-Foundation/physics-commons/issues/2363) address other activities. There is no claim here to priority for the exclusion or to a full classification at all widths.

## Review in a few minutes

Run from this directory with assertions enabled. The first command needs only Python 3.12 and its standard library. The optional second test uses NumPy.

~~~sh
python3 verify.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 direct.py
~~~

[Exact output](verify.out) · [Small cycles](direct.out) · [Original checker output](upstream.out)

1. Check the two leading words and the adjacent-interval argument in [the first proof](free-lie.md). They suffice for the infinite family.
2. For the exact dimensions, check (1), the two branches of the stripping argument and the two matrix orientations in [the second proof](paths.md). Arbitrary path solutions need not lift.
3. Each file below can also be given to [the original checker](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/a273f64d40f29fd4430cf1324846f724d16511a8/square/verify.py) with the adjacent algebra.py. It verifies a charge at the supplied activity. That activity is deliberately outside the disproof domain of the proposal.

| Width | Signed transpose | Terms | Integer coefficients |
|---|---:|---:|---|
| 9 | +1 | 991 | [charge9_1.json](charge9_1.json) |
| 9 | −1 | 888 | [charge9_-1.json](charge9_-1.json) |
| 10 | +1 | 586 | [charge10_1.json](charge10_1.json) |
| 10 | −1 | 1234 | [charge10_-1.json](charge10_-1.json) |

The C++ discovery program is optional. The integer witnesses and the proofs stand independently of its search. Direct small-cycle tests use the literal allowed-state matrices at $N=11,12,13$ and include a change of activity as a negative control.

## Attribution

[minus.json](minus.json) is the unmodified [example by Xinglang Zhang and Zhiqing Cui](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/a273f64d40f29fd4430cf1324846f724d16511a8/square/minus.json), CC BY 4.0 per [their guide](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/a273f64d40f29fd4430cf1324846f724d16511a8/square/README.md). The other four coefficient files are new. [Paths](paths.md) identifies the prior steps from Yuteng Chen and Vadim Borisov used for the upper bound. All original text and data here are CC BY 4.0 and original code is Apache-2.0. Research, computation and drafting used OpenAI GPT-6 via Codex.
