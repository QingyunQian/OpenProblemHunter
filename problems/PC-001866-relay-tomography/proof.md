# Cyclic-shear readout tomography, slope-jump formulas, and interaction bounds for Preisach-equivalent cooperative pairs

## Scope, Preisach equivalence, and relation to prior work (partial result)

This note presents a **partial result** for PC-1866: quantitative readout identities, a derivative-free four-readout rectangular bin test, an explicit multiamplitude slope-jump formula, a small-coupling robustness bound, and a frustrated counterexample for cyclically sheared bistable rearrangements.

We state two structural caveats explicitly up front:

1. **Equivalence of uncoupled cooperative pairs to single Preisach hysterons.** In the absence of cross-pair coupling, each cooperative pair defined below switches up as a synchronized unit at $\gamma = h$ and down as a synchronized unit at $\gamma = -d$ ($0 < h < d < H$). Consequently, at the level of cyclic-strain endpoints, **an uncoupled cooperative pair is operationally indistinguishable from a single classical Preisach hysteron** with up threshold $h$ and down threshold $-d$. The uncoupled cooperative-pair ensemble therefore obeys return-point memory (Sethna et al., [arXiv:cond-mat/9210018](https://arxiv.org/abs/cond-mat/9210018)) and does **not** by itself supply the interacting-rearrangement mechanism requested by PC-1866.
2. **Relation to classical Preisach/Everett identification and nested hysteron memory.**
   - Classical **Preisach/Everett identification** (Everett 1955, [doi:10.1039/TF9555101551](https://doi.org/10.1039/TF9555101551); Mayergoyz 1986, [doi:10.1103/PhysRevLett.56.1518](https://doi.org/10.1103/PhysRevLett.56.1518)) already establishes that the two-threshold Preisach weight density can be uniquely identified from first-order reversal curves (via mixed second derivatives of the Everett function or rectangular inclusion–exclusion), together with the necessary and sufficient wiping-out and congruency conditions for scalar Preisach representability.
   - For **symmetric cyclic driving of hysteron ensembles**, Lindeman, Jalowiec, and Keim ([arXiv:2306.07177](https://arxiv.org/abs/2306.07177)) already construct the two-dimensional threshold-plane "stair-step" encoding of arbitrarily many nested memories (mapping symmetric cycles directly to their $(\gamma_A, \gamma_B)$ plane via $\gamma_A \to -\gamma^-$, $\gamma_B \to \gamma^+$) and demonstrate how frustrated pair interactions violate return-point memory (see also Lindeman & Nagel, [PMC8357226](https://pmc.ncbi.nlm.nih.gov/articles/PMC8357226/); Berthier et al., [arXiv:2401.09385](https://arxiv.org/abs/2401.09385); Kumar et al., [arXiv:2409.07621](https://arxiv.org/abs/2409.07621)).
3. **What is specifically added here beyond classical Preisach/Everett and [arXiv:2306.07177](https://arxiv.org/abs/2306.07177):**
   - **Four-readout rectangular bin test for symmetric-cycle difference readouts:** adapting rectangular mass inversion directly to the symmetric-cycle mean-squared-displacement readout $D_A(B)$ (with arbitrary positive readout weights correlated with thresholds) yields a derivative-free four-readout bin mass $\Delta_{\mathrm{bin}}(B_1, B_2; A_1, A_2) \ge 0$ for $0 < B_1 < B_2 < A_1 < A_2$, predicting the upper-side readout ($B > A$) and all multiamplitude readouts from lower-side single-memory data and giving a finite-bin falsification inequality for any Preisach / non-interacting hysteron model.
   - **Explicit multiamplitude slope-jump formula:** a closed-form expression for the discontinuous derivative jump $\Delta D'(A_j)$ at every stored training amplitude $A_j$ in a descending sequence $A_1 > \cdots > A_k > 0$ in terms of line integrals of the weighted threshold density $f(h, d)$.
   - **Small-coupling robustness bound vs. frustrated breakdown:** a quantitative stability bound proving that signed cross-pair couplings strictly smaller than the threshold and internal avalanche margins leave all unmarked pairs on the exact uncoupled rule uniformly in training repetitions—paired with an explicit **genuinely frustrated interacting 2-pair (4-site) counterexample** exceeding those margins, which breaks return-point memory and produces a strictly negative four-readout bin mass ($\Delta_{\mathrm{bin}} = -w_1 < 0$), showing concretely what the readout detects when interactions destroy Preisach behavior.

## Uncoupled cooperative pairs (Preisach-equivalent baseline)

Consider a dilute population of pairs of bistable inclusions with zero-strain displacements supported on disjoint particle cores, where switching a pair changes the reference-subtracted squared displacement per particle by a positive weight. Encode these weights in a nonnegative density $f(h, d)$ on the triangle $0 < h < d < H$. Within each isolated pair, the two sites have states $s_i \in \{-1, +1\}$, internal cooperative coupling $J > 0$, local fields $\gamma + J s_{\bar i}$, upward thresholds $(h - J, h - J + \eta)$, and downward thresholds $(-d + J - \eta, -d + J)$, with $0 < \eta < 2J < h + d$.

Under monotone loading from $(-1, -1)$, site 1 flips up at $\gamma = h$ and immediately pushes site 2 across its threshold (since $h + J > h - J + \eta$), completing an irreversible up-avalanche to $(+1, +1)$. Under unloading from $(+1, +1)$, site 2 flips down at $\gamma = -d$ and immediately triggers site 1 (since $-d - J < -d + J - \eta$), completing a down-avalanche to $(-1, -1)$. Thus, absent cross-pair couplings, each pair acts identically to a single Preisach hysteron with up threshold $h$ and down threshold $-d$.

## Symmetric-cycle readout identity and four-readout bin test

Apply symmetric strain cycles $0 \to A \to -A \to 0$ starting from the all-down state (or a negative saturating preparation), ignoring measure-zero equality sets. On $0 < h < d < H$, a single cycle of amplitude $A$ writes $+1$ on $h < A < d$, writes $-1$ on $d < A$, and leaves $h > A$ unchanged. Hence every word of symmetric cycles acts as an idempotent map on the synchronized pair states.

Let $D_A(B)$ be the mean-squared displacement change between the endpoint trained at amplitude $A$ and the endpoint after applying a single symmetric test cycle of amplitude $B$ on a fresh clone. Computing the symmetric difference of the up-sets gives, for the lower side $0 < B < A < H$,
$$D_A(B) = \int_0^B dh \int_B^A f(h, d)\, dd, \qquad \partial_B \partial_A D_A(B) = f(B, A),$$
and for the upper side $A < B < H$,
$$D_A(B) = \int_0^A dh \int_A^B f(h, d)\, dd + \int_A^B dh \int_B^H f(h, d)\, dd.$$
The lower-side formula is independent of initial states outside the trained region $h < A$.

**Four-readout rectangular bin test.** For any rectangle $[B_1, B_2] \times [A_1, A_2]$ with the read interval strictly below the train interval ($0 < B_1 < B_2 < A_1 < A_2 < H$), inclusion–exclusion over four symmetric-cycle readouts recovers the exact bin mass without numerical differentiation:
$$\Delta_{\mathrm{bin}}(B_1, B_2; A_1, A_2) \equiv D_{A_2}(B_2) - D_{A_2}(B_1) - D_{A_1}(B_2) + D_{A_1}(B_1) = \int_{B_1}^{B_2} dh \int_{A_1}^{A_2} f(h, d)\, dd \ge 0.$$
This adapts Preisach/Everett rectangular inversion directly to cyclic-shear difference measurements $D_A(B)$ with arbitrary positive threshold-correlated weights $f(h, d)$. Consequently: (i) lower-side single-memory readouts determine $f(h, d)$ on every bin and predict both the upper-side readout ($B > A$, under the saturated initial convention) and all multiamplitude protocols; and (ii) observing $\Delta_{\mathrm{bin}} < 0$ beyond measurement uncertainty directly falsifies any non-interacting Preisach or uncoupled cooperative-pair model with positive weights.

## Explicit multiamplitude slope-jump formula

For repeated symmetric training at descending amplitudes $A_1 > A_2 > \cdots > A_k > 0$ (setting $A_0 = H$ and $A_{k+1} = 0$), the endpoint state $s(h, d) \in \{0, 1\}$ (writing $1$ for up and $0$ for down) forms the staircase pattern of [arXiv:2306.07177](https://arxiv.org/abs/2306.07177): for $A_{j+1} < h < A_j$, $s(h, d) = 1$ if and only if $d > A_j$, while $s(h, d) = 0$ for $h > A_1$. Applying a symmetric test cycle of amplitude $B$ yields
$$D(B) = \int_{h < B < d} (1 - s(h, d))\, f(h, d)\, dh\, dd + \int_{h < d < B} s(h, d)\, f(h, d)\, dh\, dd.$$
For continuous $f$, differentiating from left and right at each stored training amplitude $B = A_j$ ($j = 1, \ldots, k$) gives the explicit slope-jump formula
$$\Delta D'(A_j) \equiv D'(A_j^+) - D'(A_j^-) = \int_{A_j}^{A_{j-1}} f(A_j, d)\, dd + 2 \int_{A_{j+1}}^{A_j} f(h, A_j)\, dh.$$
Indeed, as $B$ crosses $A_j$, the vertical boundary $h = B$ switches from contributing $0$ (above $d = A_j$ where $s = 1$) to contributing $+f(A_j, d)$ on $d \in (A_j, A_{j-1})$, while the horizontal boundary $d = B$ switches its contribution on $h \in (A_{j+1}, A_j)$ from $-f(h, A_j)$ (shrinking the $s = 0$ strip $h < B < d$) to $+f(h, A_j)$ (growing the $s = 1$ strip $h < d < B$), producing the factor of $2$. Every jump is strictly positive whenever $f > 0$. For a single amplitude there is a zero at $B = A_1$ with negative left slope and positive right slope; for multiple descending amplitudes, $B = A_k$ is a zero while $A_1, \ldots, A_{k-1}$ are positive-jump kinks. Training small then large erases the smaller amplitude.

## Small-coupling robustness bound (below threshold and avalanche margins)

We emphasize that the following bound is a **small-coupling robustness result** characterizing when weak cross-pair interactions fail to disrupt Preisach behavior; it is **not** an interacting-rearrangement model of glassy memory.

Consider a finite population of cooperative pairs subject to arbitrary additional cross-pair fields bounded in magnitude at every site by $K$ (for example, signed couplings with absolute row sums $\le K$), under quasistatic relaxation in which every triggered avalanche completes before strain advances. Suppose every pair satisfies the threshold and internal avalanche margin inequalities
$$h > K, \qquad d > K, \qquad 2K < \min(\eta,\; 2J - \eta).$$
From $(-1, -1)$ on the upward leg, site 1 cannot switch before $\gamma = h - K$ and must switch by $\gamma = h + K$; site 2 cannot precede site 1 because $\eta > 2K$, and cannot resist once site 1 flips because $2J - \eta > 2K$. Both sites remain up under further positive strain regardless of external sign flips. The symmetric argument holds on the downward leg in $[-d - K, -d + K]$. Thus during each half-cycle, every pair moves at most monotonically and cascades terminate finitely, independently of update ordering among distinct pairs.

For a protocol of training and test amplitudes, mark any pair whose $h$ or $d$ lies within $K$ of **any** amplitude in the protocol. Every unmarked pair follows the exact uncoupled endpoint rule regardless of the dynamics of marked pairs. Therefore the absolute readout error is bounded by the total weight of marked pairs, **uniformly in the number of training repetitions** (assuming additive displacement weights for completed avalanches). For the four-readout bin test, the error is bounded by the sum of the four corresponding marked-weight bounds. In particular, when no pair lies within $K$ of the protocol amplitudes, the discrete memory readouts remain identical to the uncoupled Preisach baseline; conversely, differential inversion does not remain stable as bin width shrinks below $2K$ at fixed $K$.

## Genuinely frustrated interacting example (breaking RPM and the four-readout bin test)

To show explicitly what occurs when frustrated cross-pair interactions **exceed** the threshold margins above—and what the four-readout bin test detects when Preisach behavior breaks down—consider a concrete two-pair (four-site) network with antiferromagnetic (frustrated) inter-pair couplings:

- **Pair 1:** bare thresholds $(h_1, d_1) = (2.5, 7.0)$, weight $w_1 = 10$, internal cooperative coupling $J_1 = (h_1 + d_1)/8 = 1.1875$, $\eta_1 = J_1$; each site receives frustrated field $-0.75\, s_k$ from each site $k \in \{2, 3\}$ of Pair 2 (total cross-pair field $-g_{12} S_2$ with $g_{12} = 1.5$ when Pair 2 is synchronized in $S_2 = \pm 1$).
- **Pair 2:** bare thresholds $(h_2, d_2) = (6.0, 7.0)$, weight $w_2 = 1$, internal cooperative coupling $J_2 = (h_2 + d_2)/8 = 1.625$, $\eta_2 = J_2$; each site receives frustrated field $-0.25\, s_k$ from each site $k \in \{0, 1\}$ of Pair 1 (total cross-pair field $-g_{21} S_1$ with $g_{21} = 0.5$).

Because the effective thresholds of Pair 1 shift to $h_1^{\mathrm{eff}}(S_2) = 2.5 + 1.5 S_2 \in \{1.0, 4.0\}$ and $-d_1^{\mathrm{eff}}(S_2) = -7.0 + 1.5 S_2 \in \{-8.5, -5.5\}$, while those of Pair 2 shift to $h_2^{\mathrm{eff}}(S_1) = 6.0 + 0.5 S_1 \in \{5.5, 6.5\}$ and $-d_2^{\mathrm{eff}}(S_1) = -7.0 + 0.5 S_1 \in \{-7.5, -6.5\}$, the frustrated couplings satisfy the nested threshold-inversion condition $d_1^+ (5.5) < d_2^+ (6.5) < d_2^- (7.5) < d_1^- (8.5)$ (analogous to the two-hysteron frustration motif of [arXiv:2306.07177](https://arxiv.org/abs/2306.07177)). Two sharp breakdowns follow immediately and are verified at the 4-site quasistatic ramp level (under both update orders) in `check.py`:

1. **Direct violation of return-point memory (RPM):** Starting saturated at $\gamma = +9.0$ in $(S_1, S_2) = (+1, +1)$ and ramping down to turning point $\gamma = -8.0$ flips Pair 1 down at $-5.5$ and then Pair 2 down at $-7.5$, yielding $(-1, -1)$ at $\gamma = -8.0$. Ramping up to $\gamma = +2.0$ (staying strictly inside $[-8.0, +9.0]$) flips Pair 1 up at $+1.0$ while leaving Pair 2 down (its up threshold rises to $+6.5$). Ramping back down to the turning point $\gamma = -8.0$ fails to flip Pair 1 (its down threshold is now $-8.5 < -8.0$), leaving $(+1, -1) \ne (-1, -1)$ upon revisiting $-8.0$—strictly violating RPM.
2. **Measurable violation of four-readout bin positivity ($\Delta_{\mathrm{bin}} < 0$):** Evaluate the four-readout test on the rectangle $[B_1, B_2] \times [A_1, A_2] = [2.0, 4.5] \times [7.0, 8.0]$ (strictly satisfying $0 < B_1 < B_2 < A_1 < A_2$):
   - Training at $A_1 = 7.0$ from $(-1, -1)$ flips both pairs up at $+7.0$ and only Pair 1 down at $-7.0$, ending in $(-1, +1)$. Subsequent testing at $B_1 = 2.0 < h_1^+(+1) = 4.0$ leaves $(-1, +1)$ unchanged ($D_{7.0}(2.0) = 0$), whereas $B_2 = 4.5 \in (4.0, 5.5)$ flips Pair 1 up to $(+1, +1)$ ($D_{7.0}(4.5) = w_1 = 10$).
   - Training at $A_2 = 8.0$ flips both pairs up at $+8.0$ and both down at $-8.0$, ending in $(-1, -1)$. Because $h_1^-(-1) = 1.0 < B_1 < B_2 < d_1^-(-1) = 8.5$ (while Pair 2 stays locked at $-1$ since $h_2^+(+1) = 6.5 > B_2$), *both* test cycles flip Pair 1 up to $(+1, -1)$, giving $D_{8.0}(2.0) = D_{8.0}(4.5) = w_1 = 10$.
   - The four-readout bin mass is therefore
     $$\Delta_{\mathrm{bin}}(2.0, 4.5; 7.0, 8.0) = 10 - 10 - 10 + 0 = -10 = -w_1 < 0.$$

This strictly negative bin mass is impossible for any non-interacting Preisach ensemble with positive weights, demonstrating concretely how the four-readout bin test acts as an interaction-sensitive diagnostic when frustrated couplings push thresholds across protocol amplitudes.

## Numerical checks

`check.py` (standard library only) verifies:
1. Exact four-readout recovery of all 105 weighted rectangular bins on $H = 16$, idempotence across 10 repetitions, and the staircase state formula for $W = [13.5, 8.5, 4.5]$.
2. Numerical agreement of finite-difference slope jumps with the exact analytic formula $\Delta D'(A_j)$ at $A_j \in \{8.0, 5.0, 2.5\}$ for the smooth positive density $f(h, d) = 1 + 0.3h + 0.2d$ on $H = 10$ ($37.7000$, $27.0250$, $15.6250$).
3. The small-coupling robustness bound on a 4-pair (8-site) signed network ($K < 0.1$) across both site update orders.
4. The genuinely frustrated 2-pair (4-site) network under fine quasistatic ramps and both update orders: direct RPM violation `(-1, -1) -> (+1, -1)` at turning point $\gamma = -8.0$ and strictly negative four-readout bin mass `(0, 10, 10, 10) -> -10`.
