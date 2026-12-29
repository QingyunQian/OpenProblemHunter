# PC-6553 · Equal-k finite-size scaling and multi-cycle 2D coalescence tests of cycle-independent dispersion in electroplated tin

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

Question: https://openrsi.foundation/openrsi-physics/#commons/p/PC-6553

## Overview and scope

Oudat, Borra, Georgiev, and Karpov (arXiv:1806.03515, Sec. III.B, Eqs. (2)–(9)) derive a modified log-normal diameter law for electroplated tin whiskers from a multiplicative coalescence argument assuming a cycle-independent mean reduction factor $k$, a cycle-independent per-cycle log-count variance $\langle[\delta\ln n_i]^2\rangle$, and a cycle-independent discrimination ratio $\beta = (k-1)\langle n_i\rangle/\mathrm{SD}(n_i)$. PC-6553 asks whether an explicit coalescence process sustains cycle-independent $k_i$, $\beta_i$, and per-cycle $\mathrm{Var}(\ln n_i)$, and how its resulting diameter distribution and large-diameter tail compare with electroplated tin data and planar kinetics.

This revision provides a **partial result** combining:
1. Exact finite-size analytics and kinetics for the one-dimensional serial boundary-survival model (including the classical Montroll–Simha / Matsoukas count-pooled size law and a fluctuating-environment extension), explicitly treated as an analytically tractable limiting model rather than a physical justification of 1D geometry for a planar tin film.
2. An **equal-$k$** comparison across system sizes $L \in \{64, 128, 256, 512\}$ on periodic $L\times L$ hexagonal-grain (triangular-dual) arrays, replacing the earlier unmatched $p_{\mathrm{open}}=1/2$ comparison and quantifying the crossover between subcritical ($k < k_c^{\mathrm{bond}} \approx 8.9$) and critical/supercritical ($k \approx 28.3$) regimes.
3. **Two genuinely multi-cycle 2D planar grain-coalescence rules** (cycle-independent interface opening and cycle-independent misorientation-gated domain merging with area-weighted circular orientation updates), both simulated across cycles $i = 1,\dots,8$ and sizes $L \in \{64, 128, 256\}$ under both fixed parameters and shared cycle-to-cycle anneal fluctuations, reporting $k_i$, $\beta_i$, $\mathrm{Var}(\ln n_i)$, $\mathrm{Var}(\ln(n_{i-1}/n_i))$, and equal-$k$ diameter tails.
4. Median-aligned shape comparisons with the reported electroplated tin whisker fits in Oudat et al. (arXiv:1806.03515, Fig. 4, Table I, and Eq. (5)).

---

## 1. One-dimensional limiting model: counts, cycles, and classical size law

Consider a 1D strand of $N$ contiguous equal-area tin filaments with $m = N - 1$ mobile internal boundaries and pinned ends. In each cycle, every surviving internal boundary disappears independently with probability $1 - p$ (retains with probability $p$). After $i$ cycles, $q = p^i$, and the surviving aggregate count is $n_i = 1 + \mathrm{Bin}(m, q)$. Thus:
$$
k_i = \frac{\mathbb{E}[n_{i-1}]}{\mathbb{E}[n_i]} = \frac{1 + m q / p}{1 + m q}, \qquad
\beta_i = \frac{\mathbb{E}[n_{i-1}] - \mathbb{E}[n_i]}{\mathrm{SD}(n_i)} = (p^{-1} - 1)\sqrt{\frac{m q}{1 - q}}.
$$
In the many-survivor regime $q \ll 1 \ll m q$, $k_i \to 1/p$ approaches a constant, whereas $\beta_i$ decreases geometrically by a factor asymptotic to $\sqrt{p}$ each cycle, $\mathrm{Var}(\ln n_i) \sim (1 - q)/(m q)$ grows as $p^{-i}/m$, and the per-cycle log-ratio variance $\mathrm{Var}(\ln(n_{i-1}/n_i)) \sim (1 - p)/(m q)$ also grows as $p^{-i}/m$ (using $\mathrm{Cov}(n_i, n_{i-1}) = m q (1 - q/p)$ and Taylor expansion with binomial exponential tail bounds). Hence no growing interval of cycles at fixed $p < 1$ sustains constant $\beta_i$ or constant per-cycle log-count variance.

If each cycle instead draws a shared random retention probability $P_i$ (modeling batch-wide annealing fluctuations, tested with equiprobable $P_i \in \{0.4, 0.6\}$), the unconditional variance of $n_i$ is
$$
\mathrm{Var}(n_i) = m \bar p^i + m(m-1)(\mathbb{E}[P^2])^i - m^2 \bar p^{2i}.
$$
In the many-survivor limit $m \bar p^i \to \infty$ at fixed cycle $i$, $\mathrm{Var}(\ln(n_{i-1}/n_i)) \to \mathrm{Var}(\ln P)$ becomes $N$-independent and nearly constant across early cycles (e.g. $0.0414$ at cycle 2, $0.0422$ at cycle 4, $0.0458$ at cycle 6 for $N=8193$), while $\mathrm{Var}(\ln n_i)$ still accumulates linearly with $i$ ($0.0824 \to 0.4112$ from cycle 2 to cycle 9) and $\beta_i \sim (\bar p^{-1}-1)[(\mathbb{E}[P^2]/\bar p^2)^i - 1]^{-1/2}$ still decreases monotonically ($3.49 \to 1.43$).

**Classical count-pooled size law.** Conditional on $n$ fragments, all positive compositions of $N$ into $n$ lengths are equiprobable; this is classical random chain fragmentation (Montroll and Simha, *J. Chem. Phys.* **8**, 721 (1940); Matsoukas, arXiv:2007.01178, Eq. (12)). Weighting by $n/\mathbb{E}[n]$ and averaging over $n_i = 1 + \mathrm{Bin}(m, q)$ yields, for aggregate area $\ell$ in filament units and area-equivalent diameter $X = X_0 \sqrt{\ell}$:
$$
\Pr(\ell > j) = \frac{[1 + (N - j - 1) q](1 - q)^j}{1 + (N - 1) q}, \qquad 0 \le j < N.
$$
In the continuum limit $q \to 0$, $N q \to \infty$, $\sqrt{q}\,X/X_0$ has limiting survival $e^{-x^2}$ ($2^{-r^2}$ at median multiple $r$) and $\mathrm{Var}(\ln X) \to \pi^2/24$ ($\mathrm{SD}(\ln X) \approx 0.64127$). Direct boundary-history simulation in `verify.py` (96 strands of $N=8193$ at $p=1/2$) matches this exact law at cycles 2, 4, 6, 8 (e.g., at cycle 8 and area threshold 1024: exact $0.015970$, simulated $0.015987$, versus $0.055878$ for a moment-matched log-normal). This 1D row is a limiting model for serial adjacency and is **not** justified as the planar geometry of an electroplated tin film; Sections 2 and 3 directly analyze planar two-dimensional hexagonal-grain arrays.

---

## 2. Equal-$k$ two-dimensional comparison and array-size scaling

Tile a periodic $L \times L$ torus with $N = L^2$ equal-area hexagonal grains (6-coordinated triangular dual lattice with $3 L^2$ grain boundaries). Area-equivalent diameter is $X \propto \sqrt{\text{area}}$.

### Why matching $p_{\mathrm{open}} = 1/2$ was misleading
In the earlier revision, all three single-step rules were compared at marginal interface-opening probability $p_{\mathrm{open}} = 1/2$. Because coordination differs between 1D ($z=2$) and 2D hexagonal grains ($z=6$), $p_{\mathrm{open}} = 1/2$ corresponds to wildly mismatched mean reduction factors $k = L^2 / \mathbb{E}[n]$: $k = 2.00$ for the 1D row, $k \approx 28.3$ for the 2D two-class orientation rule (which sits at exact triangular-lattice critical site percolation $p_c^{\mathrm{site}} = 1/2$), and $k \approx 56.2$ for 2D independent-interface opening (deeply supercritical above triangular-lattice bond percolation $p_c^{\mathrm{bond}} = 2\sin(\pi/18) \approx 0.34730$, where $k_c^{\mathrm{bond}} \approx 8.9$). That mismatch inverted the apparent large-area tail comparison.

### Equal-$k$ comparison at $k = k_{\mathrm{orient}}(L) \approx 28.3$ across $L = 64, 128, 256, 512$
In `test2d.py` (Part A1), we simulate 64 independent arrays per size for $L=64, 128, 256$ and 48 arrays for $L=512$ with leave-one-array-out jackknife standard errors, comparing:
1. **2D two-class orientation** (binary grain classes $\in \{0,1\}$, merge like neighbors; exact critical site percolation at $p_c^{\mathrm{site}} = 1/2$),
2. **1D row matched to $k = k_{\mathrm{orient}}(L)$** (exact finite-$N=L^2$ Montroll–Simha formula; agrees with infinite-row $q = 1/k$ to 5 digits),
3. **2D independent bonds matched to $k = k_{\mathrm{orient}}(L)$** (calibrated $p_{\mathrm{bond}}(L) \approx 0.445$, supercritical),
plus the unmatched $p_{\mathrm{open}} = 1/2$ bond baseline for transparency.

| $L$ | Rule | $k = L^2/\mathbb{E}[n]$ | Largest-domain area fraction $f_{\max}$ | $\mathrm{SD}(\ln X)$ | $\Pr(\text{area}>4)$ | $\Pr(\text{area}>16)$ |
|---:|---|---:|---:|---:|---:|---:|
| 64 | 2D orient2 ($p=0.5$) | $27.69 \pm 0.23$ | $0.4233 \pm 0.0035$ | $0.6649 \pm 0.0040$ | $0.2574 \pm 0.0039$ | $0.0836 \pm 0.0025$ |
| 64 | 1D row (equal $k$) | $27.69$ | $\to 0$ | $0.5632$ | $0.8632$ | $0.5552$ |
| 64 | 2D bond (equal $k$, $p=0.4443$) | $28.22 \pm 0.30$ | $0.9536 \pm 0.0007$ | $0.3886 \pm 0.0022$ | $0.0248 \pm 0.0014$ | $0.00721 \pm 0.00020$ |
| 128 | 2D orient2 ($p=0.5$) | $28.69 \pm 0.15$ | $0.3978 \pm 0.0034$ | $0.6114 \pm 0.0029$ | $0.2461 \pm 0.0024$ | $0.0768 \pm 0.0015$ |
| 128 | 1D row (equal $k$) | $28.69$ | $\to 0$ | $0.5649$ | $0.8677$ | $0.5669$ |
| 128 | 2D bond (equal $k$, $p=0.4456$) | $28.45 \pm 0.14$ | $0.9534 \pm 0.0003$ | $0.2807 \pm 0.0013$ | $0.0196 \pm 0.0008$ | $0.00217 \pm 0.00011$ |
| 256 | 2D orient2 ($p=0.5$) | $28.33 \pm 0.06$ | $0.3716 \pm 0.0032$ | $0.5852 \pm 0.0013$ | $0.2436 \pm 0.0011$ | $0.0742 \pm 0.0006$ |
| 256 | 1D row (equal $k$) | $28.33$ | $\to 0$ | $0.5643$ | $0.8661$ | $0.5627$ |
| 256 | 2D bond (equal $k$, $p=0.4450$) | $28.30 \pm 0.07$ | $0.9523 \pm 0.0002$ | $0.2352 \pm 0.0008$ | $0.0215 \pm 0.0004$ | $0.00111 \pm 0.00007$ |
| 512 | 2D orient2 ($p=0.5$) | $28.39 \pm 0.04$ | $0.3422 \pm 0.0029$ | $0.5793 \pm 0.0008$ | $0.2450 \pm 0.0007$ | $0.0740 \pm 0.0003$ |
| 512 | 1D row (equal $k$) | $28.39$ | $\to 0$ | $0.5644$ | $0.8664$ | $0.5635$ |
| 512 | 2D bond (equal $k$, $p=0.4446$) | $28.23 \pm 0.05$ | $0.9524 \pm 0.0001$ | $0.2145 \pm 0.0005$ | $0.0205 \pm 0.0002$ | $0.00072 \pm 0.00004$ |

**Array-size scaling at $k \approx 28.3$:**
- **2D two-class orientation:** $k_{\mathrm{orient}}(L)$ converges to $\approx 28.4$ (inverse critical cluster density $(2\kappa_{\mathrm{tri}}(1/2))^{-1}$), $\Pr(\text{area}>16)$ converges to $\approx 0.074$, and $\mathrm{SD}(\ln X)$ drifts down slowly toward its critical-percolation limit ($\approx 0.58$). Because this rule sits at 2D critical site percolation (fractal dimension $d_f = 91/48$), the largest-domain area fraction decays as $f_{\max}(L) \propto L^{-5/48}$: measured doubling ratios $f_{\max}(2L)/f_{\max}(L)$ are $0.9397$, $0.9343$, and $0.9209$, matching $2^{-5/48} = 0.93033$.
- **Equal-$k$ 1D row:** puts **$0.563$** of aggregates above area 16 (versus **$0.074$** for 2D orientation at $L=256, 512$), with $f_{\max} = O(\ln(L^2)/L^2) \to 0$ and size-independent $\mathrm{SD}(\ln X) = 0.564$.
- **Equal-$k$ 2D independent bonds ($p \approx 0.445$):** lies above $p_c^{\mathrm{bond}} \approx 0.3473$, so one percolating cluster captures $f_{\max} \approx 0.9524$ (independent of $L$). Because the single giant cluster contributes only $1/n = O(L^{-2})$ to the count-pooled fraction while finite non-percolating clusters are small, both $\Pr(\text{area}>16)$ ($0.00721 \to 0.00217 \to 0.00111 \to 0.00072$) and $\mathrm{SD}(\ln X)$ ($0.3886 \to 0.2807 \to 0.2352 \to 0.2145$) decrease systematically with $L$.

### Subcritical equal-$k$ comparison ($k = 2, 4, 8$; below $k_c^{\mathrm{bond}} \approx 8.9$)
To compare planar and 1D kinetics **without** a spanning giant cluster, `test2d.py` (Part A2) also compares the 1D row against 2D independent bonds and a single-step 2D continuous-misorientation threshold ($\theta_v \sim \mathrm{Uniform}[0,\pi)$, merge neighbors with circular distance $d_\pi(\theta_u,\theta_v) < \theta_c$) tuned to equal $k \in \{2, 4, 8\}$ across $L = 64, 128, 256$. At $L=256$:

| Target $k$ | Rule | Parameter | $f_{\max}(L=256)$ | $\mathrm{SD}(\ln X)$ | $\Pr(\text{area}>4)$ | $\Pr(\text{area}>16)$ |
|---:|---|---|---:|---:|---:|---:|
| 2 | 1D row (inf) | $q=0.5000$ | $\to 0$ | $0.2878$ | $0.0625$ | $0.000015$ |
| 2 | 2D bond | $p=0.1711$ | $0.00066 \pm 0.00001$ | $0.3220 \pm 0.0002$ | $0.0839 \pm 0.0002$ | $0.00361 \pm 0.00004$ |
| 2 | 2D misorientation | $\theta_c=0.2894$ rad | $0.00047 \pm 0.00001$ | $0.3106 \pm 0.0002$ | $0.0796 \pm 0.0002$ | $0.00109 \pm 0.00002$ |
| 4 | 1D row (inf) | $q=0.2500$ | $\to 0$ | $0.4009$ | $0.3164$ | $0.01002$ |
| 4 | 2D bond | $p=0.2704$ | $0.00444 \pm 0.00011$ | $0.4765 \pm 0.0003$ | $0.1576 \pm 0.0003$ | $0.04582 \pm 0.00015$ |
| 4 | 2D misorientation | $\theta_c=0.4681$ rad | $0.00228 \pm 0.00005$ | $0.4727 \pm 0.0003$ | $0.2069 \pm 0.0004$ | $0.04370 \pm 0.00014$ |
| 8 | 1D row (inf) | $q=0.1250$ | $\to 0$ | $0.4779$ | $0.5862$ | $0.11807$ |
| 8 | 2D bond | $p=0.3375$ | $0.2232 \pm 0.0129$ | $0.4486 \pm 0.0017$ | $0.1076 \pm 0.0006$ | $0.03043 \pm 0.00032$ |
| 8 | 2D misorientation | $\theta_c=0.5792$ rad | $0.0289 \pm 0.0013$ | $0.5520 \pm 0.0006$ | $0.1988 \pm 0.0006$ | $0.06215 \pm 0.00032$ |

**Regime reversal:** Deep in the subcritical regime ($k = 2, 4$), all rules have $f_{\max} = O(\ln L / L^2) \to 0$ and $L$-independent count-pooled statistics for $L \ge 64$, and **both** 2D rules have heavier area $>16$ tails and larger $\mathrm{SD}(\ln X)$ than the equal-$k$ 1D row (by $70\text{--}240\times$ at $k=2$ and $>4\times$ at $k=4$). Near and above 2D percolation ($k = 8$ and $k \approx 28.3$), the comparison **reverses**: branching concentrates area into a few large or percolating clusters, leaving the count-pooled 2D distribution with *fewer* domains above area 16 than the equal-$k$ 1D row ($0.030$–$0.062$ vs $0.118$ at $k=8$; $0.074$ and $0.0011$ vs $0.563$ at $k \approx 28.3$).

---

## 3. Multi-cycle two-dimensional planar coalescence: $k_i$, $\beta_i$, and $\mathrm{Var}(\ln n_i)$

The static two-class orientation rule cannot be iterated meaningfully because merged domains retaining their binary classes experience zero further mergers in cycles $i \ge 2$. To test the cycle-independence hypotheses of PC-6553 directly in a two-dimensional film geometry, we simulate two **cycle-independent, genuinely multi-cycle 2D coalescence rules** on periodic $L \times L$ hexagonal-grain arrays ($L \in \{64, 128, 256\}$, $R = 256$ realizations per size, cycles $i = 1,\dots,8$):

- **Model 2D-I (Multi-cycle independent-interface coalescence):** Starting from $3L^2$ intact boundaries ($n_0 = L^2$), each surviving boundary opens independently with probability $r = 0.07$ per cycle (fixed-parameter), or with a film-wide random cycle severity $R_i \in \{0.04, 0.10\}$ equiprobably (`2D-I-env`). The cumulative open-bond fraction $1 - (1-r)^i$ progresses smoothly through 5 subcritical cycles ($0.070 \to 0.304$), crosses 2D bond percolation $p_c^{\mathrm{bond}} \approx 0.3473$ at cycle 6 ($0.353$), and enters the supercritical regime at cycles 7–8 ($0.398, 0.440$).
- **Model 2D-II (Multi-cycle misorientation-gated domain coalescence):** Each initial grain carries an orientation $\theta_v \sim \mathrm{Uniform}[0, \pi)$. In every cycle $i=1,\dots,8$, each intact boundary segment between adjacent distinct domains $A \neq B$ opens independently with the **identical, cycle-independent** Read–Shockley-like probability $p_{\mathrm{open}}(\Delta\theta_{AB}) = p_0 \exp(-d_\pi(\theta_A, \theta_B)/\theta_0)$ (fixed $p_0 = 0.35$, $\theta_0 = 0.25\;\text{rad}$; fluctuating-environment `2D-II-env` draws $P_{0,i} \in \{0.21, 0.49\}$ equiprobably each cycle). Whenever domains merge into a connected component $C$, the merged domain updates its orientation to the area-weighted circular mean $\theta_C = \frac{1}{2}\operatorname{atan2}(\sum_{v\in C}\sin 2\theta_v, \sum_{v\in C}\cos 2\theta_v) \bmod \pi$, so domains continue merging actively across all 8 cycles while remaining in a realistic non-percolating multi-grain regime ($f_{\max} \le 0.0036$ at $L=256$, cumulative reduction $k_{\mathrm{cum}} = 3.53$, corresponding to average domain diameter $\approx 1.88\times$ initial grain diameter).

### Results at $L = 256$ ($N = 65536$ grains, $R = 256$ realizations; full $L=64, 128, 256$ tables in `verification_output.txt`)

**Model 2D-I (fixed $r=0.07$/cycle, $L=256$):**

| Cycle $i$ | $\mathbb{E}[n_i]$ | $k_i$ | $k_{\mathrm{cum}}$ | $\beta_i$ | $\mathrm{Var}(\ln n_i)$ | $\mathrm{Var}(\ln\frac{n_{i-1}}{n_i})$ | $f_{\max}$ | $\mathrm{SD}(\ln X_i)$ | $\Pr(>16)$ | 1D eq-$k$ $\Pr(>16)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 51816.9 | 1.265 | 1.26 | 118.77 | $4.97\times 10^{-6}$ | $4.97\times 10^{-6}$ | 0.0002 | 0.1749 | 0.0000 | 0.0000 |
| 2 | 39370.2 | 1.316 | 1.66 | 85.37 | $1.37\times 10^{-5}$ | $7.29\times 10^{-6}$ | 0.0004 | 0.2689 | 0.0004 | 0.0000 |
| 3 | 28415.7 | 1.386 | 2.31 | 66.22 | $3.39\times 10^{-5}$ | $1.36\times 10^{-5}$ | 0.0010 | 0.3595 | 0.0096 | 0.0001 |
| 4 | 19171.7 | 1.482 | 3.42 | 59.20 | $6.63\times 10^{-5}$ | $1.94\times 10^{-5}$ | 0.0027 | 0.4492 | 0.0368 | 0.0039 |
| 5 | 11882.4 | 1.613 | 5.52 | 52.59 | $1.36\times 10^{-4}$ | $3.97\times 10^{-5}$ | 0.0147 | 0.5068 | 0.0501 | 0.0407 |
| 6 | 6860.0 | 1.732 | 9.55 | 49.15 | $2.22\times 10^{-4}$ | $8.01\times 10^{-5}$ | 0.6849 | 0.3831 | 0.0194 | 0.1705 |
| 7 | 4042.8 | 1.697 | 16.21 | 39.90 | $3.05\times 10^{-4}$ | $1.03\times 10^{-4}$ | 0.8988 | 0.2811 | 0.0043 | 0.3610 |
| 8 | 2449.9 | 1.650 | 26.75 | 30.10 | $4.66\times 10^{-4}$ | $1.47\times 10^{-4}$ | 0.9489 | 0.2371 | 0.0013 | 0.5436 |

**Model 2D-I-env (shared $R_i \in \{0.04, 0.10\}$, $L=256$):**

| Cycle $i$ | $\mathbb{E}[n_i]$ | $k_i$ | $k_{\mathrm{cum}}$ | $\beta_i$ | $\mathrm{Var}(\ln n_i)$ | $\mathrm{Var}(\ln\frac{n_{i-1}}{n_i})$ | $f_{\max}$ | $\mathrm{SD}(\ln X_i)$ | $\Pr(>16)$ | 1D eq-$k$ $\Pr(>16)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 51902.8 | 1.263 | 1.26 | 2.34 | $1.28\times 10^{-2}$ | $1.28\times 10^{-2}$ | 0.0002 | 0.1767 | 0.0000 | 0.0000 |
| 2 | 39824.3 | 1.303 | 1.65 | 1.66 | $3.46\times 10^{-2}$ | $1.83\times 10^{-2}$ | 0.0005 | 0.2671 | 0.0016 | 0.0000 |
| 4 | 19856.3 | 1.457 | 3.30 | 1.24 | $1.53\times 10^{-1}$ | $4.16\times 10^{-2}$ | 0.0314 | 0.4196 | 0.0263 | 0.0031 |
| 6 | 8036.1 | 1.607 | 8.16 | 1.11 | $3.16\times 10^{-1}$ | $5.49\times 10^{-2}$ | 0.5092 | 0.4416 | 0.0321 | 0.1233 |
| 8 | 3034.8 | 1.617 | 21.59 | 0.98 | $3.62\times 10^{-1}$ | $4.92\times 10^{-2}$ | 0.9058 | 0.3084 | 0.0083 | 0.4683 |

**Model 2D-II (fixed $p_0=0.35$, $\theta_0=0.25$ rad, $L=256$):**

| Cycle $i$ | $\mathbb{E}[n_i]$ | $k_i$ | $k_{\mathrm{cum}}$ | $\beta_i$ | $\mathrm{Var}(\ln n_i)$ | $\mathrm{Var}(\ln\frac{n_{i-1}}{n_i})$ | $f_{\max}$ | $\mathrm{SD}(\ln X_i)$ | $\Pr(>16)$ | 1D eq-$k$ $\Pr(>16)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 54672.8 | 1.199 | 1.20 | 100.78 | $3.89\times 10^{-6}$ | $3.89\times 10^{-6}$ | 0.0001 | 0.1520 | 0.0000 | 0.0000 |
| 2 | 45936.8 | 1.190 | 1.43 | 64.76 | $8.62\times 10^{-6}$ | $3.54\times 10^{-6}$ | 0.0003 | 0.2184 | 0.0000 | 0.0000 |
| 4 | 33226.1 | 1.171 | 1.97 | 35.47 | $2.33\times 10^{-5}$ | $5.35\times 10^{-6}$ | 0.0006 | 0.3147 | 0.0023 | 0.0000 |
| 6 | 24653.4 | 1.158 | 2.66 | 24.73 | $4.08\times 10^{-5}$ | $4.83\times 10^{-6}$ | 0.0013 | 0.3899 | 0.0154 | 0.0005 |
| 8 | 18543.2 | 1.152 | 3.53 | 18.51 | $6.72\times 10^{-5}$ | $7.67\times 10^{-6}$ | 0.0027 | 0.4519 | 0.0361 | 0.0049 |

**Model 2D-II-env (shared $P_{0,i} \in \{0.21, 0.49\}$, $\theta_0=0.25$ rad, $L=256$):**

| Cycle $i$ | $\mathbb{E}[n_i]$ | $k_i$ | $k_{\mathrm{cum}}$ | $\beta_i$ | $\mathrm{Var}(\ln n_i)$ | $\mathrm{Var}(\ln\frac{n_{i-1}}{n_i})$ | $f_{\max}$ | $\mathrm{SD}(\ln X_i)$ | $\Pr(>16)$ | 1D eq-$k$ $\Pr(>16)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 54496.7 | 1.203 | 1.20 | 2.57 | $6.20\times 10^{-3}$ | $6.20\times 10^{-3}$ | 0.0002 | 0.1549 | 0.0000 | 0.0000 |
| 2 | 45665.2 | 1.193 | 1.44 | 1.88 | $1.05\times 10^{-2}$ | $5.55\times 10^{-3}$ | 0.0003 | 0.2216 | 0.0001 | 0.0000 |
| 4 | 32898.0 | 1.169 | 1.99 | 1.34 | $1.58\times 10^{-2}$ | $4.35\times 10^{-3}$ | 0.0006 | 0.3178 | 0.0034 | 0.0000 |
| 6 | 24430.9 | 1.154 | 2.68 | 1.04 | $2.19\times 10^{-2}$ | $3.66\times 10^{-3}$ | 0.0014 | 0.3910 | 0.0164 | 0.0006 |
| 8 | 18162.8 | 1.153 | 3.61 | 0.92 | $2.79\times 10^{-2}$ | $3.36\times 10^{-3}$ | 0.0036 | 0.4524 | 0.0357 | 0.0056 |

### Main conclusions from the multi-cycle 2D kinetics
1. **Intrinsic (fixed-parameter) 2D kinetics do not yield cycle-independent or $O(1)$ $\beta_i$ or $\mathrm{Var}(\ln n_i)$:** Because spatial averaging over $L^2$ grains gives $\mathrm{SD}(n_i) = O(L)$ while $\mathbb{E}[n_{i-1}] - \mathbb{E}[n_i] = O(L^2)$, $\beta_i$ scales linearly with $L$ and $\mathrm{Var}(\ln n_i)$ scales as $L^{-2}$ (verified at cycle 2 across $L = 64 \to 128 \to 256$: $\beta_2$ ratios are $(2.039, 2.099)$ for 2D-I and $(1.734, 2.098)$ for 2D-II vs $2.0$; $\mathrm{Var}(\ln n_2)$ ratios are $(0.243, 0.228)$ and $(0.334, 0.226)$ vs $0.25$). Across cycles at fixed $L=256$, $\beta_i$ drops monotonically ($118.8 \to 30.1$ in 2D-I; $100.8 \to 18.5$ in 2D-II), while $\mathrm{Var}(\ln n_i)$ grows by $94\times$ (2D-I) and $17\times$ (2D-II).
2. **$k_i$ itself drifts in 2D:** Even with a strictly cycle-independent boundary rule, $k_i$ accelerates near 2D percolation in 2D-I ($1.265 \to 1.732 \to 1.650$) due to loop closure and giant-component capture, whereas in 2D-II $k_i$ drifts gently downward ($1.199 \to 1.152$) as the lowest-misorientation boundaries are consumed first.
3. **Extrinsic cycle-to-cycle anneal fluctuations remove the $L$-dependence of $\beta_i$ and $\mathrm{Var}(\ln n_i)$ but still break cycle independence of $\beta_i$:** In both `2D-I-env` and `2D-II-env`, $\beta_i$ and $\mathrm{Var}(\ln n_i)$ converge to $O(1)$ system-size-independent values across $L=64, 128, 256$ (e.g., at cycle 2 in `2D-I-env`: $\beta_2 = 1.67, 1.67, 1.66$ and $\mathrm{Var}(\ln n_2) = 0.0342, 0.0342, 0.0346$). However, because cumulative log-count variance $\mathrm{Var}(\ln n_i)$ grows monotonically with cycle index ($0.0128 \to 0.362$ in `2D-I-env`; $0.00620 \to 0.0279$ in `2D-II-env`), $\beta_i$ STILL declines steadily across cycles ($2.34 \to 0.98$ in `2D-I-env`; $2.57 \to 0.92$ in `2D-II-env`), demonstrating the same structural obstruction found analytically in 1D.
4. **Equal-$k$ tail contrast persists across multi-cycle evolution:** Throughout the subcritical multi-cycle evolution of 2D-II (cycles 4–8, $k_{\mathrm{cum}} = 1.97 \to 3.53$), the planar orientation domains exhibit substantially heavier area $>16$ tails than the equal-$k_{\mathrm{cum}}$ 1D row (e.g. $0.0361$ vs $0.0049$ at cycle 8), whereas in 2D-I the crossover occurs right at percolation (cycle 5: $0.0501$ vs $0.0407$; cycle 6: $0.0194$ vs $0.1705$; cycle 8: $0.0013$ vs $0.5436$).

---

## 4. Median-aligned comparison with electroplated film fits

Oudat et al. (arXiv:1806.03515, Table I and Fig. 4) report the electroplated whisker column WEP with scale $1.27\;\mu\text{m}$ and dispersion parameter $\Delta = 0.38$, and fit Eq. (5) using $X_0 = 0.05\;\mu\text{m}$ with $\alpha \in [0.10, 0.15]$. Because Table I summarizes fitted parameters rather than raw bin counts, we compare shapes on a common median scale $1.27\;\mu\text{m}$, testing $\Delta = 0.38$ as both log-SD and log-variance in the ordinary log-normal law, and normalizing Eq. (5), $\rho(y) \propto \exp[-(y-b)^2/(4\alpha y)]$ for $y = \ln(X/0.05) > 0$, with $b$ chosen to match median $y_{\mathrm{med}} = \ln(1.27/0.05)$:

| Model | $\mathrm{SD}(\ln X)$ | Tail at $1.5\times$ median | $2.0\times$ median | $2.5\times$ median |
|---|---:|---:|---:|---:|
| 1D row continuum limit ($2^{-r^2}$) | 0.641 | 0.2102 | 0.0625 | 0.01314 |
| Ordinary log-normal, $\mathrm{SD}=0.38$ | 0.380 | 0.1430 | 0.0341 | 0.00795 |
| Ordinary log-normal, $\mathrm{Var}=0.38$ | 0.616 | 0.2553 | 0.1304 | 0.06858 |
| Modified log-normal Eq. (5), $\alpha=0.10$ | 0.854 | 0.3210 | 0.2220 | 0.16231 |
| Modified log-normal Eq. (5), $\alpha=0.15$ | 1.076 | 0.3537 | 0.2681 | 0.21305 |

Eq. (5) has an asymptotic power-law tail $\rho(X) \propto X^{-(1 + 1/(4\alpha))}$, substantially heavier than both the 1D $e^{-x^2}$ continuum limit and the subcritical 2D multi-cycle coalescence models above. Neither finite whisker histograms nor these lattice models determine the true experimental asymptotic tail or whisker-nucleation selection rule from underlying grains.

---

## Scope of the conclusion

Across both the exact 1D boundary-survival baseline and two multi-cycle 2D hexagonal-grain coalescence kinetics (independent interface opening and misorientation-gated domain merging, with or without shared cycle-to-cycle anneal fluctuations), constant $k_i$, constant $\beta_i$, and constant per-cycle $\mathrm{Var}(\ln n_i)$ do not simultaneously hold over multiple cycles. Equal-$k$ finite-size comparisons reveal a sharp crossover around the 2D percolation threshold ($k_c^{\mathrm{bond}} \approx 8.9$): 2D coalescence produces heavier large-area tails than the equal-$k$ 1D row in the subcritical regime ($k=2,4$), and far lighter count-pooled tails once a percolating domain forms ($k=8$ and $k \approx 28.3$). These results remain a partial result: they do not identify the exact microscopic nucleation and coalescence mechanism of electroplated tin whiskers or measure the experimental asymptotic diameter tail.
