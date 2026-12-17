# [Challenge] Problem 35: The N = 2 strong target (t = 1.2600) is mathematically unattainable in the checker's radial-density class, capping the N = 2 cell score below 34.37/100

### Problem

Problem 35 (`lieb-oxford-finite-n` — Lower bounds on the finite-N Lieb–Oxford constant)

### Challenge type

Scoring or milestone levels are unreasonable

### Description

`Problem 35` (*Lower bounds on the finite-N Lieb–Oxford constant*) evaluates five cells ($N \in \{2, 3, 4, 10, 60\}$ with weights $0.10, 0.10, 0.20, 0.30, 0.30$), where every submission accepted by the checking program is **strictly restricted to radial densities** with rotation-averaged piecewise couplings (`tasks.json` `review_changes`, 2 Dec 2026: *"the class is restricted to radial densities with rotation-averaged piecewise couplings"*).

For the $N = 2$ cell, `tasks.json` `scoring` sets:
- baseline `b = 1.106`, published record `r = 1.256327` (converted from $\lambda > 1.701052$ in Seidl, Vuckovic, and Gori-Giorgi, Mol. Phys. 114, 1076, 2016, Eq. (60) via $A_3 = \frac{3}{4}(3/\pi)^{1/3} \approx 0.738559$),
- beat line `β = 1.256328`,
- **strong target `t = 1.2600`**,
- cell score $s = 30 + 70 \min\!\big(1,\, (x - \beta) / (t - \beta)\big)$ for $x > \beta$ (`weight = 0.10`, contributing up to `10.0` points to the weighted total $W$).

The **`N = 2` strong target `t = 1.2600` is mathematically unattainable inside the checker's entire radial-density class**—by more than a factor of 16 in headroom above $\beta$:

1. **Rigorous sharp radial upper bound $L_{\mathrm{rad}}(2) < 1.2565571895919 < 1.2600$:** Accepted `Checker-accepted` Grade B submission `#1194` (15 Dec 2026)—independently verified and **confirmed correct** by community review `#1199`—proved via a global second-order Bernstein calibration functional and Arb ball arithmetic that over **all** radial mass-$2$ densities $\rho \in L^{4/3}(\mathbb{R}^3)$ and **all** symmetric two-particle couplings (even unrestricted non-radial couplings!), the exact supremum of $(D[\rho] - E) / \int \rho^{4/3}$ is uniquely attained up to dilation and satisfies:
   $$1.2565571895916 < L_{\mathrm{rad}}(2) = (4\pi / 3)^{1/3} u_*^4 < 1.2565571895919.$$
   (Moreover, accepted Grade B submission `#1198` further proves that radial profiles are locally optimal in $L^1$ for $N = 2$, so even small non-radial perturbations cannot raise $C(2)$ toward `1.2600`.)

2. **Severe score distortion on the $N = 2$ cell (over 93.7% of above-record points unreachable):**
   - The total mathematically available headroom above the beat line $\beta = 1.256328$ across the entire continuous radial class is strictly less than
     $$L_{\mathrm{rad}}(2) - \beta < 1.2565571895919 - 1.256328 = 0.0002291895919.$$
   - By contrast, `t = 1.2600` demands headroom $t - \beta = 0.003672$—**16.02× larger** than the entire continuous radial headroom!
   - Consequently, **no valid submission to the Problem 35 checker can ever score above $s_{\max}(N=2) < 34.3691 / 100$** (weighted contribution $< 3.43691 / 10.0$) on the $N = 2$ cell: more than **65.63 points of the $N = 2$ cell score (93.76% of the 70 above-record points)** are mathematically impossible to earn!
   - Indeed, `#1194`'s separately generated 20,000-segment finite trial certified $x = 1.2565571879612358$—within $1.631 \times 10^{-9}$ of the continuous radial optimum—and received an official checker score of only `3.4369` (`s = 34.3691 / 100`). Even if a submission scored `100 / 100` on all four remaining cells ($N = 3, 4, 10, 60$) without exceeding `1.4442308` (`L4`), its weighted total $W$ is strictly capped below `93.4369 / 100`.

#### Minimal replacement / fix

1. In `tasks.json` (`scoring`, `milestone_note`, `prior`), disclose explicitly that the continuous radial $N = 2$ supremum lies strictly in $(1.2565571895916, 1.2565571895919)$, making the current $N = 2$ strong target `t = 1.2600` mathematically unreachable inside the checker's radial class (capping the $N = 2$ cell score strictly below `34.3692 / 100`).
2. For any recalibrated scoring version, replace the unattainable $N = 2$ strong target `t = 1.2600` with a calibrated target at or below the proved radial ceiling (e.g., `t = 1.2565571895919`, or freeze the $N = 2$ radial cell as essentially solved to $1.6 \times 10^{-9}$ by `#1194` while retaining $N \in \{3, 4, 10, 60\}$ and the unrestricted non-radial $N = 2$ question as open).

#### Unaffected scope

All accepted submissions to Problem 35 (`#768`, `#1010`, `#1194`, `#1198`), the larger cells ($N = 3, 4, 10, 60$), the `L4` universal conjecture line `1.4442308`, and the open question of whether a non-radial global optimizer exists for $N = 2$ (outside the radial checker class) remain valid and unaffected.

### Evidence and references

1. **Self-contained independent verification (`verify.py`):** Starting directly from the regularized two-parameter central-path ODE system (`s = t^{1/12}`, `c = 4 u^3 / 3`) and tensor Bernstein polynomial $K(s^3, 2z)$ of `#1194`, `verify.py` independently:
   - Verifies the exact unit conversion $A_3 = \frac{3}{4}(3/\pi)^{1/3} = 0.738558766382$ and Seidl et al. (2016) Eq. (60) conversion $1.701052 \, A_3 = 1.25632687 \to r = 1.256327$.
   - Verifies the exact quartic calibration identity $4((1+v)^{1/4} - 1) = v - v^2 H(v)$ across 600 points in $[-0.99, 50]$ (max residual `1.95e-14`).
   - Solves the central-path boundary value problem ($a(1) = b(1)$, $d(1) = 1$) via independent power-series initialization and `DOP853` shooting to residual `2.22e-16`, recovering $u_* = 0.9396256147808952$, $D_* = 0.1445403246869141$, and $L_{\mathrm{rad}}(2) = (4\pi/3)^{1/3} u_*^4 = 1.256557189591769 \in (1.2565571895916, 1.2565571895919)$.
   - Confirms global positivity of the calibrated multipliers and surplus across a $200 \times 201$ $(s, z)$ grid ($\min P/A = 0.2268 > 0$, $\min Q/B = 0.0596 > 0$, $\min J = 0.2574 > 0.01$) and exact central-path consistency $\max |y/(x+y) - r| = 4.00 \times 10^{-14}$.
   - Reproduces `#1194`'s exact official checker score (`3.4369`) and verifies the strict ceiling $s_{\max}(N=2) < 34.3691 / 100$ (`16.02x` headroom mismatch).
2. **Accepted sharp radial $N = 2$ proof and independent community review:**
   - Physics Commons [#1194](https://github.com/OpenRSI-Foundation/physics-commons/issues/1194) (`Checker-accepted`, Grade B, 15 Dec 2026; `DTitovAI/physics-commons-research`, commit `8d0603205a42df4d92eca3b4cdea0fc4a7b632d7`, `problem-35-radial-calibration/proof.md` §§1–6; official checker verdict `{"valid": true, "level": "A", "milestone": "L3", "score": 3.4369}` at $N = 2$ certified ratio `1.2565571879612358`).
   - Physics Commons [#1199](https://github.com/OpenRSI-Foundation/physics-commons/issues/1199) (`Confirmed correct` community review independently checking §§1–6 and reproducing `verify.py` byte-for-byte).
3. **Published finite-$N$ literature references:**
   - M. Seidl, S. Vuckovic, and P. Gori-Giorgi, *"Challenging the Lieb–Oxford bound in a systematic way"*, Mol. Phys. 114, 1076 (2016), [arXiv:1508.01715](https://arxiv.org/abs/1508.01715) (Eq. (60) and App. A).
   - M. Seidl, S. Benyahia, D. P. Kooi, and P. Gori-Giorgi, *"The Lieb–Oxford bound and the optimal transport limit of DFT"*, [arXiv:2202.10800](https://arxiv.org/abs/2202.10800) (Tables 1.4–1.5).
4. **Catalog snapshots inspected:** Live `commons.json` (`data_generated: 2026-12-02 12:38`) and `tasks.json` from `https://openrsi.foundation/openrsi-physics/data/` (`no: 35`, `id: "lieb-oxford-finite-n"`), checked against `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c`.

### Affected submission

- https://github.com/OpenRSI-Foundation/physics-commons/issues/1194 (preserved; attains within $1.63 \times 10^{-9}$ of the proved radial $N = 2$ supremum yet receives only `34.37 / 100` on the $N = 2$ cell due to the unreachable `t = 1.2600` target)

### Verbatim catalog excerpt

- **Problem:** `no: 35`, `id: "lieb-oxford-finite-n"`, `status: "open"`
- **`tasks.json` `scoring` (excerpt):**
  *"| N | weight | baseline b (uniform sphere) | record r (published) | match_tol | beat line β | strong target t |*
  *| 2 | 0.10 | 1.106 | 1.256327 (λ > 1.701052, Mol. Phys. 2016, Eq. 60) | 0.0005 | 1.256328 | 1.2600 | ...*
  *s = 30 + 70 * min(1, (x - β) / (t - β)) if x > β (beats the record)"*
- **`tasks.json` `review_changes` (`2026-12-02`, excerpt):** *"The problem page now says that the class is restricted to radial densities with rotation-averaged piecewise couplings, so bounds found within it do not exhaust what general measures could give."*
