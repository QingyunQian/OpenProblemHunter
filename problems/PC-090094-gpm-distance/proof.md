# Both distances are 16 for the [[784,398]] GPM pair-partition code

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [PC-90094](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90094)

**Theorem.** For the fixed $C_7\times C_7$ code at $J=4,L=16,P=49$, seed 260824, the two CSS distances are $d_X=d_Z=16$. In fact both binary check kernels have minimum nonzero weight 16. The proof is computational. The two lower-bound computations are alternatives, either of which suffices.

## Fixed matrices

Use the [original archive](https://kasai.ict.eng.isct.ac.jp/pair_partition_cpm_css_codes_data/distance_records/gpm_pp_j4_l16_c7c7_seed260824/candidate.npz) specified by [#1171](https://github.com/OpenRSI-Foundation/physics-commons/issues/1171). The filename discrepancy in a catalogue snapshot was reported in [#1322](https://github.com/OpenRSI-Foundation/physics-commons/issues/1322). The archive named `candidate.npz` has exactly the requested SHA-256 digest

```text
cc857f511e99fe89fbb0206f697ca04bdabdf85d2873284692ec276eaeac50fc
```

The two arrays in file order have 196 rows and 784 columns. In [verify.py](verify.py), `SHIFT[key][i][j]` is the incident row modulo 49 in row group $i$ at the first column of block $j$. Represent a label $7a+b$ by $(a,b)$ in the product of two cyclic groups of order seven. The check row in group $i$ at physical column $49j+g$ is $49i+(g+\mathrm{SHIFT}[\mathrm{key}][i][j])$, with group addition inside the parentheses. The program reconstructs the complete arrays and verifies the SHA-256 of their concatenated row-major bytes, X before Z, one byte per entry. This matches the [published matrix digest](https://kasai.ict.eng.isct.ac.jp/pair_partition_cpm_css_codes_data/distance_records/gpm_pp_j4_l16_c7c7_seed260824/distance_screen_status.json).

```text
1cf6fdfb9d8900e525709dab19ee8abf5a853a5d883e63b4375868410c5442eb
```

I also verified all entries directly against the archive with `--source`. The matrices have binary ranks 193 and 193. All 38,416 X–Z row pairs have even overlap. The CSS dimension is $784-193-193=398$.

## Upper bounds

Here are zero-based supports in the original physical column order.

**X logical**

```text
14 34 43 52 111 172 181 290 307 316 363 598 646 655 711 721
```

**Z logical**

```text
5 7 171 188 316 423 514 549 598 614 639 659 675 718 727 746
```

The X support has zero $H_Z$ syndrome. Appending its indicator as a new row of $H_X$ raises the rank to 194. The Z support has zero $H_X$ syndrome and raises the rank of $H_Z$ to 194. Thus each support contains 16 distinct physical positions and defines a nontrivial logical in the indicated quotient. The randomized discovery algorithm plays no role in the proof.

## Lower bounds

Every column has exactly one 1 in each row group. Summing all the rows of any one group over $\mathbb F_2$ gives the all-ones vector. Consequently the weight of every kernel word is even. For each matrix the exhaustive test in [exclusion.md](exclusion.md) finds no nonempty kernel support through weight 14. In particular, there is no logical of weight less than 16 in either sector. The test visits 216,974,918 nodes for $H_X$ and 224,912,556 for $H_Z$. Its restricted positive controls detect both of the displayed supports at cutoff 16.

[cycles.md](cycles.md) gives an independent exclusion by enumerating simple paths and unions of edge-disjoint cycles. It uses the same fixed matrix input and no search results from the first method.

Both upper and lower bounds now coincide. The minimum of the two sector distances is 16. The [original screen](https://kasai.ict.eng.isct.ac.jp/pair_partition_cpm_css_codes_data/distance_records/gpm_pp_j4_l16_c7c7_seed260824/distance_screen_status.json) had a weight-78 witness and an incomplete search to exclude weights through 17. The proposed threshold 18 is incompatible with either support above. The conclusion applies only to the hash-specified instance.
