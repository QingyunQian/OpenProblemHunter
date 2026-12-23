# Technical Report & Exact Certification: Problem 25 (`tammes-spherical-codes`)

## 1. Problem Statement & Compliance

OpenPhysics-Bench Problem 25 (`tammes-spherical-codes`) asks for explicit $`N`$-point spherical codes $`X = \{x_1, \dots, x_N\} \subset S^2`$ minimizing the maximum pairwise cosine

$$
c_{\max}(X) = \max_{1 \le i < j \le N} \frac{\langle x_i, x_j \rangle}{\|x_i\|_2 \|x_j\|_2}
$$

(equivalently maximizing the minimum angular separation $`\theta_{\min}(X) = \arccos c_{\max}(X)`$) across the ten benchmark sizes

$$
N \in \{72, 85, 100, 110, 130, 150, 161, 218, 250, 400\},
$$

evaluated against the frozen 2026-11-03 benchmark table `a9458f93be3a`.

**Strict From-Scratch Compliance.** Every configuration in `submission/tammes.json` was generated 100% from scratch using seeded random/Fibonacci/symmetry-orbit initializations and the CUDA/Python algorithms documented in this repository. No published 3D spherical-code coordinate file for $N \ge 50$ (including Henry Cohn's Table of Spherical Codes, Sloane's tables, or any prior Physics Commons submission coordinates) was ever downloaded, inspected, or used as a seed. The summary page `https://spherical-codes.org/` was consulted strictly *after* final packaging to report accurate live-literature novelty context as of 2026-12-17.

---

## 2. Computational Architecture

### 2.1 Zero-Spill A800 FP64 Shared-Memory CUDA Engine (`tammes_gpu.cu`, `tammes_gpu_v2.cu`)
For $N \le 400$, an entire double-precision coordinate matrix $X \in \mathbb{R}^{N \times 3}$ occupies at most $9.6\text{ KB}$, fitting completely inside shared memory / L1 cache on a single NVIDIA A800 Streaming Multiprocessor (`sm_80`, 19.5 TFLOPS FP64). Each CUDA block owns one independent $`N`$-point configuration (`B = 512–2048` parallel replicas per launch), combining:
1. **FIRE-accelerated Riesz warmup ($`p = 2 \to 6 \to 12`$)** to quickly establish low-defect spherical triangulations;
2. **Langevin thermal soft-sphere billiard annealing** with adaptive target cosine $`c_{\text{tgt}}`$ and elastic overlap energy $`U(X; c_{\text{tgt}}) = \frac{1}{2}\sum_{i<j} \max(0, \langle x_i, x_j \rangle - c_{\text{tgt}})^2`$;
3. **Adaptive soft-sphere FIRE compression** pushing $`c_{\text{tgt}}`$ downward until jamming;
4. **Memetic GPU-IDNS (Iterated Defect-Neighborhood Search)**: localized hot-spot kicks around active contact bottlenecks, Voronoi hole-jumps, T1 edge-flip rotations, periodic elite cloning, and spherical hemisphere splice crossover;
5. **Point-group symmetry seeding with mid-run symmetry breaking**: supports $`C_k, D_k, C_i, C_s, C_{kv}, C_{kh}, D_{kd}, D_{kh}, S_{2k}, T, O, I`$ orbits (including special-position multiplicities), relaxing within the symmetry manifold before releasing to unconstrained $`C_1`$.

### 2.2 Magic-Crystal $M \to N$ Defect Doping (`dope_crystals.py`)
For sizes adjacent to highly symmetric magic packings (notably $N = 161$ adjacent to $`N = 162`$), we first crystallize the symmetric parent ($`162`$ under $`D_3`$ and $`D_2`$), generate single-vacancy ($`M - 1 \to N`$) or interstitial ($`M + 1 \to N`$) doped seeds across distinct symmetry-inequivalent sites, and relax them under unconstrained memetic GPU-IDNS + SLP. Single-vacancy doping $`162(D_3) \to 161`$ directly landed in the $0.958127159881$ basin from scratch.

### 2.3 Dual-Multiplier Bottleneck + Soft-Mode + T1 HiGHS SLP Basin Hopper (`slp_polish.py`, `hop_slp_elite.py`)
Smooth penalties stall $\sim 10^{-6}$ above the sharp minimax optimum. To reach machine-precision minimax stationarity and escape jammed local minima:
1. **Tangent-space Sequential Linear Programming (SLP)**: Given an orthonormal tangent frame $`\{e_1^{(i)}, e_2^{(i)}\}`$ at each $`x_i \in S^2`$ and near-active pair set $`\mathcal{E}_\varepsilon = \{(i,j) : \langle x_i, x_j \rangle \ge c_{\max} - \varepsilon\}`$, solve the sparse LP via HiGHS:

   ```math
   \min_{\Delta u, t} \; t \quad \text{s.t.} \quad \langle x_i, x_j \rangle + \langle x_j, \Delta x_i \rangle + \langle x_i, \Delta x_j \rangle \le t \;\;\forall (i,j)\in\mathcal{E}_\varepsilon, \quad \|\Delta u\|_\infty \le \rho,
   ```

   retract $`x_i \leftarrow (x_i + \Delta x_i)/\|x_i + \Delta x_i\|_2`$, and adaptively shrink trust radius $\rho$ down to $10^{-15}$.
2. **Self-Stress Dual-Multiplier Escape (`hop_slp_elite.py`)**: At a jammed optimum, the LP dual variables $`\lambda_{ij} \ge 0`$ satisfy the exact equilibrium condition $`\sum_{j:(i,j)\in\mathcal{E}} \lambda_{ij} P_{T_{x_i} S^2}(x_j) = 0`$ and identify the load-bearing force chains. Perturbing the highest-stress edges via localized T1 flips, soft-mode SVD escapes of the active-contact Jacobian, and immediate SLP re-polishing drove:
   - $N = 250$: $0.9728009177 \to 0.9728008620$ (exact match to Borisov's live 2026 table, $2.30 \times 10^{-8}$ below `#838`);
   - $N = 400$: $0.9828827607 \to 0.9828826423 \to 0.9828826198 \to 0.9828826135 \to \mathbf{0.9828825860}$ (**zero-rattler world record**, $5.631 \times 10^{-8}$ below Borisov's live 2026-12-17 table and `#535`, and $9.297 \times 10^{-7}$ below `#838`).

### 2.4 65-Digit Decimal Active-Contact Equalization (`package_and_certify.py`)
After float64 SLP polish, coordinates are lifted to 65-digit `Decimal` arithmetic and refined by damped tangent-space least-squares (`lsqr`) equalization of the active contacts, renormalizing onto $S^2$ at 65-digit precision before formatting to 25 fractional decimal places. Every point across all 10 instances satisfies $`|\|x_i\|_2 - 1| \le 7.90 \times 10^{-26}`$.

---

## 3. Exact Integer Certification & Jamming Proof

For every submitted coordinate triple $`(x_i, y_i, z_i)`$ (exact decimal rationals), `verify_exact.py` clears denominators to exact primitive integer vectors $`v_i \in \mathbb{Z}^3`$ with $`q_i = \|v_i\|_2^2 \in \mathbb{Z}_{>0}`$. Over all $\binom{N}{2}$ pairs (184,089 pairs total across the 10 sizes, with zero floating-point prefiltering), positive pairwise cosines are compared **exactly** via cross-multiplied integer arithmetic:

$$
\frac{p_{ij}^2}{q_i q_j} > \frac{p_{ab}^2}{q_a q_b} \iff p_{ij}^2 (q_a q_b) > p_{ab}^2 (q_i q_j), \qquad p_{ij} = \langle v_i, v_j \rangle.
$$

For the exact maximizing pair $`(i^\star, j^\star)`$ with $`p = p_{i^\star j^\star}`$ and $`Q = q_{i^\star} q_{j^\star}`$, computing the integer square root $s = \lfloor 2^{256}\sqrt{Q} \rfloor$ yields the rigorous $2^{-256}$ enclosure

$$
\frac{2^{256} p}{s + 1} < \frac{p}{\sqrt{Q}} = \cos\theta_{\min}(X) \le \frac{2^{256} p}{s}.
$$

An independent audit (`verify_all.py`) cross-checks unit-norm deviations in 80-digit `Decimal`, verifies $`p^2 / Q < c_{\text{rec}}^2`$ in exact `fractions.Fraction` arithmetic, and confirms **first-order jamming** via HiGHS LP (zero first-order descent gain and strictly positive equilibrium self-stress multipliers $`\lambda_{ij} > 0`$) on all 10/10 instances.

---

## 4. Certified Results & Structural Summary

| $N$ | Closest Pair | Certified $`\cos_{\max}^{\text{hi}}`$ ($`2^{-256}`$) | $`\theta_{\min}^{\text{lb}}`$ (deg) | Frozen 2026-11-03 | Gain vs Frozen | Live Table (2026-12-17) | Gain vs Live | Active Contacts $E$ | Rattlers | $`\max\vert \Vert x_i\Vert -1\vert`$ | 1st-Order Jammed |
|---:|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| `72` | `(34, 61)` | `0.90684928544443990032` | `24.9264860811` | `0.906849285445` | `+5.601e-13` | `0.906849285445` | `+5.601e-13` | `147` | `0` | `6.45e-26` | `True` |
| `85` | `(8, 48)` | `0.92200402634177023877` | `22.7791620713` | `0.922004026342` | `+2.297e-13` | `0.922004026342` | `+2.297e-13` | `162` | `3` | `6.54e-26` | `True` |
| `100` | `(55, 68)` | `0.93338512890256890440` | `21.0312020002` | `0.933385128903` | `+4.311e-13` | `0.933385128903` | `+4.311e-13` | `192` | `3` | `6.39e-26` | `True` |
| `110` | `(9, 44)` | `0.93902629086282466310` | `20.1113276020` | `0.939026290863` | `+1.754e-13` | `0.939026290863` | `+1.754e-13` | `218` | `0` | `7.90e-26` | `True` |
| `130` | `(25, 67)` | `0.94826630931409096683` | `18.5103521668` | `0.948266309315` | `+9.091e-13` | `0.948266309315` | `+9.091e-13` | `270` | `0` | `6.42e-26` | `True` |
| `150` | `(42, 69)` | `0.95502089389951008863` | `17.2498165542` | `0.955020893900` | `+4.899e-13` | `0.955020893900` | `+4.899e-13` | `300` | `0` | `6.48e-26` | `True` |
| `161` | `(25, 104)` | `0.95812715988111136306` | `16.6391462078` | `0.958127174616` | `+1.473e-08` | `0.958127159882` | `+8.886e-13` | `313` | `4` | `7.58e-26` | `True` |
| `218` | `(75, 182)` | `0.96888199514470251400` | `14.3309896087` | `0.968881995145` | `+2.974e-13` | `0.968881995145` | `+2.974e-13` | `430` | `2` | `6.40e-26` | `True` |
| `250` | `(11, 42)` | `0.97280086199935798280` | `13.3938217790` | `0.972802667761` | `+1.806e-06` | `0.972800862000` | `+6.420e-13` | `466` | `18` | `7.38e-26` | `True` |
| **`400`** | `(214, 328)` | **`0.98288258603476607874`** | **`10.6164216824`** | `0.982905526758` | **`+2.294e-05`** | `0.982882642345` | **`+5.631e-08`** | **`798`** | **`0`** | `6.99e-26` | **`True`** |

Notably, the new $N = 400$ world record is a **zero-rattler hyperstatic packing** with $E = 798 = 2N - 2$ active contacts (exceeding the Maxwell isostatic threshold $2N - 3 = 797$ on $S^2$ modulo $`SO(3)`$ by one redundant bond, supporting a unique positive self-stress across the entire sphere with zero floating particles).

### Novelty Qualification
- **$`N = 400`$ (`0.98288258603476607874`)**: Genuine new world record strictly improving upon Henry Cohn's live Table of Spherical Codes (`0.982882642345`, V. Borisov 2026, checked 2026-12-17) and `#535` (`0.982882642345`) by $+5.6310 \times 10^{-8}$, and upon `#838` (`0.982883515701`) by $+9.2967 \times 10^{-7}$, constructed 100% from scratch.
- **$`N = 250`$ (`0.97280086199935798280`)**: Beats the frozen 2026-11-03 benchmark line (`0.972802667761`) by $+1.8058 \times 10^{-6}$ ($`3.33\times`$ target gain) and improves upon `#838` (`0.972800885003`) by $+2.3004 \times 10^{-8}$; reproduces V. Borisov's live 2026-12-17 Cohn table entry (`0.972800862000`) 100% from scratch rather than setting a new record beyond it.
- **$`N = 161`$ (`0.95812715988111136306`)**: Beats the frozen 2026-11-03 benchmark line (`0.958127174616`) by $+1.4735 \times 10^{-8}$; reproduces Henry Cohn's 2026-11-24 live table entry (`0.958127159882`) 100% from scratch rather than setting a new record beyond it.
- **$`N \in \{72, 85, 100, 110, 130, 150, 218\}`$**: Exact 100%-from-scratch matches to the frozen and live benchmark records.
