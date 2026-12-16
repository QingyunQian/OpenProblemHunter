# PC-90087 | Proof and Independent Verification of Exact Distance $d = 37$ for `TN_576_2`

For the fixed $[[576, 2]]$ quantum Tanner code `TN_576_2_26to37` specified in [Physics Commons issue #1162](https://github.com/OpenRSI-Foundation/physics-commons/issues/1162), we work over $\mathbb{F}_2$ under ideal syndrome measurement and Hamming weight $|v|$:

$$
d_X = \min_{v \in \ker H_Z \setminus \operatorname{row}(H_X)} |v|, \qquad
d_Z = \min_{v \in \ker H_X \setminus \operatorname{row}(H_Z)} |v|, \qquad
d = \min(d_X, d_Z).
$$

**Theorem.** $d_X = 37$, $d_Z \ge 37$, and therefore **$d = 37$**. Both sectors exclude every nontrivial logical operator of weight $\le 36$ completely from first principles without assuming any prior lower bound (`26` reported in DistQLDPC), while the GH-146 witness gives $d_X \le 37$.

---

## 1. Fixed Input, Digests, and Upper Witness

[`graph.py`](graph.py) reconstructs the $288 \times 576$ binary check matrices $H_X$ and $H_Z$ directly from the order-$16$ cyclic group $\mathbb{Z}_{16}$ with cycle order

```text
CYCLE = [0, 1, 2, 5, 3, 6, 8, 11, 4, 7, 9, 12, 10, 13, 14, 15]
A     = [0, 14, 10, 12, 8, 1]
B     = [0, 1, 11, 13, 14, 15]
```

and local $[6,3,3] \times [6,3,3]$ tensor-product labels `LABELS` on both sides of the bipartite graph $(V_0, V_1)$ ($|V_0| = |V_1| = 16$, $36$ incident edges per vertex, $9$ check bits per vertex). Serialized with spaces and `\n`, the reconstructed matrices match the frozen DistQLDPC commit `fae495bce77d6fff2cbb308aaca0676b45c8e98e` byte-for-byte:

| File | Dimensions | Rank | SHA-256 |
|---|---:|---:|---|
| $H_X$ (`TN_576_2_26to37_Hx.txt`) | $288 \times 576$ | `287` | `3c8230370dd3f696d34e2560c5748e3690588893433fd45289fd7f0e24e50649` |
| $H_Z$ (`TN_576_2_26to37_Hz.txt`) | $288 \times 576$ | `287` | `1ed806334b93562a3de32d278d9d8bff55f6be2a3dbf02ac3fa8168a7bf46f31` |
| Exported search graph (`graph576.txt`) | `16` perms + $2 \times 576$ edges | — | `8bdf88a175b75552a9d2350d6cca15b9f9e6b85452fc079256b398dfe96842f9` |

All cross-row inner products $H_X H_Z^T$ vanish over $\mathbb{F}_2$, so $k = 576 - 287 - 287 = 2$. The zero-based DistQLDPC GH-146 X-logical support (weight `37`) is:

```text
18 22 30 34 42 58 93 104 112 116 126 138 159 174 187 208 210 295 303
316 319 338 353 377 392 394 415 440 475 481 490 502 519 522 531 533 549
```

Its binary indicator $w$ satisfies $H_Z w^T = 0$ and $\operatorname{rank}(H_X \cup \{w\}) = 288 > 287$, proving $d_X \le 37$.

---

## 2. Logical Quotient Tests, Minimum Vertex Degree, and Automorphism Orbits

For each sector $(H, S) \in \{(H_Z, H_X), (H_X, H_Z)\}$, [`graph.py`](graph.py) builds $2$ parity-check rows $T$ orthogonal to every row of $S$ such that $\operatorname{rank}\binom{H}{T} = 289 = 576 - 287$. Therefore $\ker\binom{H}{T} = \operatorname{row}(S)$, and a zero-syndrome word $v \in \ker H$ is a nontrivial logical operator if and only if its $2$-bit tag $T v^T \neq 0$.

At every vertex of either side ($V_0$ or $V_1$) in either sector, all $36$ incident $9$-bit local labels are distinct and nonzero. Consequently every occupied vertex in a zero-syndrome word $v$ has local degree at least $3$. Local dynamic programming / exact enumeration confirms per-vertex zero-sum counts:

$$
N_w = 0\ (w=1,2), \quad N_3 = 48, \quad N_4 = 180, \quad N_5 = 720, \quad N_6 = 3720, \quad N_7 = 15840.
$$

Thus for $|v| \le 36$, each side ($L$ and $R$) has at most $12$ occupied vertices. The $16$ simultaneous cyclic shifts $G \cong \mathbb{Z}_{16}$ act equivariantly on every edge's endpoints while fixing all local $9$-bit labels and preserving both $\ker H$ and $\operatorname{row}(S)$ (hence preserving tag nonvanishing).

---

## 3. Exact Degree-Schedule and Free-4 Coverage (`bound = 36`)

[`check_coverage.py`](check_coverage.py) enumerates every positive occupied side-count pair `(left, right)` with `1 <= left, right <= 12` (all `144` pairs) and every nonincreasing degree sequence of length $s \in \{4,\dots,12\}$ with $d_i \ge 3$ and $\sum d_i \le 36$:

1. **$s \le 4$ (`early.cpp`, `L`):** Pad occupied sets on both sides to $4$; normalize the $4$-vertex target mask (`116` orbits) and make all $4$ sources free (`211,120` systems/sector). Any $4$-source support is tested exhaustively via homogeneous kernel enumeration.
2. **$s \in \{5, 6, 7\}$ (`early.cpp`, `L` and `R`):** Orient the larger occupied side as source (`s` vertices; ties to `L`), pad targets to $s$ (`L`) or $s-1$ (`R`), and normalize targets (`273, 504, 715` orbits). Choose $3$ free sources containing the $3$ largest-degree vertices (ties broken toward larger vertex labels). Exhaustive profile enumeration certifies sharp local bounds:
   - $s=5$ (`1,346` profiles): `lim = 8`, `g1 = 1 (cap1 = 8)`, `g2 = 1 (cap2 = 7)` (`152,880` L / `64,960` R systems).
   - $s=6$ (`996` profiles): `lim = 7`, `g1 = 1 (cap1 = 7)`, `g2 = 2 (cap2 = 12)` (`282,240` L / `152,880` R systems).
   - $s=7$ (`564` profiles): `lim = 6`, `g1 = 2 (cap1 = 12)`, `g2 = 2 (cap2 = 10)` (`400,400` L / `282,240` R systems).
3. **$s \in \{8, 9, 10, 11, 12\}$ (`eight.cpp`, `nine.cpp`, `ten.cpp`, `high.cpp`, `L` and `R`):** Use full unconstrained $144$-bit targets on all `16` target vertices and free $4$ sources normalized to one of the `116` size-$4$ orbits (or size-$12$ orbits for $s=12$). Across all $4$ sector-orientations, maximum free-4 nullity is $12$ (`XL`/`ZR` have `0` orbits with nonzero homogeneous tags; `XR`/`ZL` have `1` orbit `F=(0,3,4,10)` with `dim K = 1` and minimum homogeneous logical weight `80 > 36`; our Gray-code `Stats::test` visits all $2^{\dim K}$ affine completions whenever `r.tag | s.reachable != 0`).
   - **$s = 8$ (`258` profiles, `4` outside):** Free the $4$ largest degrees. Since $5 \cdot 6 + 6 = 36 < 39$, every outside vertex has degree $\le 5$, partitioned completely into:
     - **8A** (all $4$ outside in `{3,4}`): cumulative $j=1..9$ sweep matching disjoint pairs. (Weight-$37$ positive control also lies here in `XR`.)
     - **8B-1** (`{5,5,3,3}`): store all `66` unordered `(3,3)` pairs ($48^2$), probe all `66` unordered `(5,5)` pairs ($720^2$) with disjoint site masks.
     - **8B-2** (one `5` + three `{3,4}` summing to $\le 11$, hence at least one `3`): store all `66` unordered `{3,4}^2` pairs with sum $\le 8$, probe all `132` ordered `(5, 3)` pairs with disjoint site masks.
   - **$s = 9$ (`97` profiles, `5` outside):** $5 \cdot 5 + 12 = 37 > 36$, so every outside degree is in `{3, 4}`. Cumulative sweep $c=2..9$ stores `(a, b)` ($a < b \le c-1$) and probes `(c, d, e)` ($c < d < e \le 11$) across all $4$ lossless $64$-bit fingerprint shards.
   - **$s = 10$ (`30` profiles, `6` outside):** $5 \cdot 5 + 15 = 40 > 36$ and $7 \cdot 4 + 9 = 37 > 36$, so every outside degree is in `{3, 4}` with **at most two `4`s** outside. Sweep $d=3..9$ splits `(a,b,c) < d < (d,e,f)` into three exact passes: `(l4=0, r4<=2)`, reverse `(l4 in {1,2}, r4=0)`, and `(l4=1, r4=1)` using `8` lossless fingerprint shards.
   - **$s = 11$ (`7` profiles, `7` outside):** $5 \cdot 4 + 18 = 38 > 36$, so all $7$ outside vertices have degree $3$ (`48` local words). Cumulative sweep $d=3..8$ stores `(3,3,3)` left triples and probes `(3,3,3,3)` right quadruples.
   - **$s = 12$ (`1` profile `(3^12)`):** Normalize the $12$-set to one of `116` orbits, free its first $4$ vertices, and match the remaining `4 + 4` degree-$3$ vertices (`48^4` inserts $\times$ `48^4` probes per orbit).

Every meet-in-the-middle lookup checks the **full $144$-bit residue** equality `p.syn == q.syn`, and equal-tag hash buckets are skipped only when `s.reachable == 0`.

---

## 4. Computational Results & Independent Verification

All six binaries (`early`, `eight`, `nine`, `ten`, `high`, `positive`, plus UBSan `positive-ub`) compiled cleanly with `-Wall -Wextra -Werror` and executed across all sectors and orientations:

| Stage | Sizes | X Systems | X Matches | X Assignments | Z Systems | Z Matches | Z Assignments | Hits $\le 36$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| [`early.cpp`](early.cpp) | `4–7` | `1,546,720` | `137` | `145` | `1,546,720` | `141` | `143` | `0` |
| [`eight.cpp`](eight.cpp) | `8` (L+R) | `232` | `97,915,736` | `534,409,476` | `232` | `71,478,823` | `1,564,553,296` | `0` (`11` at `37` in XR) |
| [`nine.cpp`](nine.cpp) | `9` (L+R) | `232` | `694,511,728` | `4,102,189,361` | `232` | `486,627,244` | `12,531,315,617` | `0` (`8` at `37` in XR) |
| [`ten.cpp`](ten.cpp) | `10` (L+R) | `232` | `3,284,921,305` | `17,292,808,914` | `232` | `2,296,339,306` | `54,299,825,672` | `0` |
| [`high.cpp`](high.cpp) | `11–12` (L+R) | `464` | `574,917,799` | `2,622,763,996` | `464` | `389,772,509` | `8,174,191,652` | `0` |
| **Total** | `4–12` | **`1,547,880`** | **`4,652,266,705`** | **`24,552,171,892`** | **`1,547,880`** | **`3,244,218,023`** | **`76,569,886,380`** | **`0`** |

Combined across both CSS sectors, **`101,122,058,272` affine assignments** were exhaustively tested with **zero** nontrivial logical operators of weight $\le 36$. Combined with the explicit weight-$37$ X witness, this establishes **$d_X = 37$**, **$d_Z \ge 37$**, and **$d = 37$**.

Positive, negative, and sanitization controls:
- [`positive.cpp`](positive.cpp) (both `-O3` and `-fsanitize=undefined -fno-sanitize-recover=undefined`) exhaustively verified all `1,179,648` (`16 * 512 * 144`) `U144` shift bit extractions, validated the GH-146 witness, and recovered `weight<=36 logicals=0, weight==37 hits=4` on its canonical `XR` free-4 orbit `F_rep=402`.
- [`verify.py`](verify.py) `--quick` checked all matrix digests, `graph576.txt`, coverage assertions, all `34` summary rows, and all `1,856` per-orbit trace rows in `trace/{eight,nine,ten,high}.trace`.
- [`audit_transcripts.py`](audit_transcripts.py) rejected all `306` malformed transcript mutations across all `34` summary data rows.
