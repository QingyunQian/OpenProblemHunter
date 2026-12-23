# Derivation and Verification Log for PC-090526

## 1. Problem Analysis and Landscape Assessment

- **Target:** Maximize the finite-length rate-distance efficiency $E_{6,6}(N) = \max \{ k d^2 / n : 1 \le n \le N \}$ over binary weight-6, degree-6 CSS quantum LDPC codes $[[n, k, d]]_2$ at $N = 144, 288, 512$.
- **Published constructive benchmarks (`#3719` and QEC Challenge leaderboard):**
  - $N = 144$: $[[120, 24, 8]]$ with $kd^2/n = 64/5 = 12.800000$.
  - $N = 288$: $[[252, 36, 12]]$ with $kd^2/n = 144/7 \approx 20.571429$.
  - $N = 512$: $[[512, 64, 16]]$ with $kd^2/n = 32.000000$.
- **Prior `PC-090526` submissions:** `#4678` and `#4911` established tighter upper bounds; no constructive record improvements had been submitted.
- **Ruling out standard 2BGA codes:** Inspection of G. Lee (*Bicycle Race*, `arXiv:2610.13880`) showed that an exhaustive census of two-block group algebra (2BGA) weight-6 codes caps at $kd^2/n = 12.0$ for $n \le 200$ ($[[144, 12, 12]]$) and $14.22$ for $n \le 300$ ($[[288, 16, 16]]$). We therefore focused on sparse pair-partition lifted protograph CSS codes (`arXiv:2607.14091`).

## 2. Structural Discovery: Symplectic Involution & Acyclic-Forest Degree-2 Hierarchy

1. **Structural dissection of benchmark codes:** Analyzing `120-24-8-b`, `252-36-12`, `468-52-16`, and `512-64-16` revealed that top finite-length codes are pair-unique abelian lifts of sparse $r \times c$ binary protographs with row weight $6$, column degrees in $\{2, 3\}$, and even $X$/$Z$ row overlaps in $\{0, 2, 4\}$.
2. **Symplectic involution symmetry:** Both `512-64-16` ($7 \times 16$) and `468-52-16` ($8 \times 18$) satisfy $P_Z = P_X \Pi$ for a fixed-point-free column involution $\Pi(2t) = 2t + 1$, with lifted shifts obeying $d_{j, \Pi(u)} = -e_{j, u}$. Imposing this symmetry:
   - collapses conjugate off-diagonal pair equations into a single equation and makes diagonal self-pairs identically satisfied;
   - guarantees exact $H_Z \cong H_X$ self-duality ($\operatorname{rank} H_X = \operatorname{rank} H_Z$, $d_X = d_Z$);
   - yields high symplectic first cohomology dimension $b_1^{\mathrm{symp}} \in \{3, 4, 5\}$ via exact integer Smith Normal Form (SNF).
3. **Acyclic-forest degree-2 theorem:** For an $r \times c$ weight-6, per-side degree-$\le 3$ protograph with $\Delta = c - 2r$, incidence counting forces exactly $n_2 = 3\Delta$ degree-2 columns per side. Requiring the degree-2 edge multigraph $G_2(P_X)$ on $r$ check vertices to be an acyclic forest ($n_2 \le r - 1 \iff r \ge 3\Delta + 1$) eliminates short degree-2 cycles. For $\Delta = 2$ ($n_2 = 6$, rate $R = 1/(r+1)$), increasing $r = 6, 7, 8, 9, 10$ increases the degree-3 qubit fraction $1 - 3/(r+1)$ and produces stronger finite-length expansion.

## 3. Exact Distance Certification Engine and Search Campaigns

1. **Exact distance certifier (`certify_distance.cpp`):** Built a zero-symmetry connected-component branch-and-bound certifier with two-way unit propagation, degree-cover and disjoint-packing lower bounds, optional stabilizer half-weight pruning (`--no-stab-prune` toggle), and exact $\mathbb{F}_2$ RREF coset testing. Calibrated against the published records, reproducing exact distances $d_X = d_Z = 8$ on `120-24-8-b`, $12$ on `252-36-12`, and $16$ on `512-64-16`.
2. **Abelian cohomology search over cyclic and 2D torus groups:** Using exact integer SNF of the symplectic cocycle equations modulo gauge shifts, we enumerated/sampled girth-$\ge 6$ lifts over both cyclic groups $\mathbb{Z}_P$ and 2D finite abelian products $\mathbb{Z}_{P_1} \times \mathbb{Z}_{P_2}$ (exploiting $|G|$-orbit symmetry during screening, followed by full zero-symmetry certification on every candidate):
   - **$N = 144$ breakthrough:** Exhaustive canonical search over $H^1_{\mathrm{symp}}(\mathcal{K}, \mathbb{Z}_{10})$ ($b_1 = 5$) on a $6 \times 14$ symplectic protograph yielded **$[[140, 20, 10]]_2$** ($kd^2/n = 100/7 \approx 14.2857$, $+11.61\%$ over $12.8000$).
   - **$N = 288$ breakthrough:** Search over $H^1_{\mathrm{symp}}(\mathcal{K}, \mathbb{Z}_{16})$ ($b_1 = 4$) on an $8 \times 18$ acyclic-forest symplectic protograph yielded **$[[288, 32, 14]]_2$** ($kd^2/n = 196/9 \approx 21.7778$, $+5.86\%$ over $20.5714$).
   - **$N = 512$ monotonic $\Delta = 2$ ladder breakthrough:**
     * $8 \times 18$ lifted over $\mathbb{Z}_{28}$ ($b_1 = 5$): **$[[504, 56, 17]]_2$** ($kd^2/n = 289/9 \approx 32.1111$, $+0.35\%$).
     * $9 \times 20$ lifted over the 2D torus $\mathbb{Z}_5 \times \mathbb{Z}_5$ ($b_1 = 4$): **$[[500, 50, 18]]_2$** ($kd^2/n = 162/5 = 32.4000$, $+1.25\%$).
     * $10 \times 22$ lifted over $\mathbb{Z}_{23}$ ($b_1 = 3$, exhaustive over all $554$ canonical orbits): **$[[506, 46, 19]]_2$** ($kd^2/n = 361/11 \approx 32.8182$, $+2.56\%$).

## 4. Independent Final Certification

All five codes were independently verified by `verify.py` (recorded verbatim in `verification_output.txt`):
- Exact structural constraints (weight $\le 6$, total degree $\le 6$, $H_X H_Z^T = 0$, exact ranks, exact witnesses, exact symplectic self-duality isomorphism).
- Zero-symmetry exact C++20 certification (`certify_distance.cpp`) for both $d_X$ and $d_Z$ across all $n$ roots.
- Pure check-graph exhaustion (`--no-stab-prune`) across all three primary record codes (`[[140,20,10]]`, `[[288,32,14]]`, `[[506,46,19]]`).
- Independent pure-Python exact certification (zero C++, zero stabilizer pruning, trivial max-degree bound) on `[[140, 20, 10]]`.
- Planted weight-$(d-1)$ negative controls on all three primary record codes, confirming immediate detection of planted weight-$(d-1)$ logicals.
- Full schema and structural pass on the `PC-090526` (`#3719`) proposal verification script (`--check-json`).
