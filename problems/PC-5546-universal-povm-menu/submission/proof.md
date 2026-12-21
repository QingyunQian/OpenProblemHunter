# Sharp menu size for the noise-robust finite Bell family via universal POVM simulation

All finite POVMs, for states still nonlocal after local white noise of strength $\epsilon$ on both sides.

A state-independent menu of $\Theta_d(\epsilon^{-d^2(d-1)})$ local measurements suffices and is necessary to simulate every depolarized POVM by choosing one setting and mapping its output classically, even allowing unlimited finite parent outcomes. Its local facets give a complete finite family for this robust subset. The lower bound concerns simulation, leaving unrestricted Bell families and the zero-margin question open.

## From a net of rays to a finite experiment

Write $D_\epsilon(A)=(1-\epsilon)A+\epsilon\,{\rm tr}(A)I/d$ and $m=d^2$. Count settings before local randomization, with no quantum preprocessing. Classical choice of setting can be correlated with the rule used to label its outcome.

On rays represented by rank-one projectors use $\delta(P,Q)=\sqrt{1-{\rm tr}(PQ)}$, Euclidean matrix distance divided by $\sqrt2$. Take a maximal $r$-separated set with $r=\sqrt{\epsilon/d}$. A ball of radius $t\le1$ has invariant probability $t^{2(d-1)}$. Indeed, normalize $d$ independent circular complex Gaussians. For their squared moduli, independent exponentials of mean one, the first must exceed $(1-t^2)/t^2$ times the sum of the others. Integrating gives the formula. Packing half-balls costs at most $N=(4d/\epsilon)^{d-1}$ rays.

Their convex hull contains every $D_\epsilon(P)$. For a Hermitian supporting functional $H$, approximate its top eigenray. Loss from the maximum is at most $r^2(\lambda_{\max}-\lambda_{\min})$, whereas depolarization loses at least that much even at the maximizing ray. Separation proves containment.

Spectrally refine any measurement and apply containment to each effect. Collecting terms on the same ray produces weights $w_j\ge0$ with $\sum_j w_j P_j=I$. Stochastic splitting of each outcome recovers the original noisy labels. This bounded polytope has vertices supported on linearly independent projectors, since a dependence permits a two-sided perturbation. Each support determines at most one such vertex. Use all vertices as settings, padding to $m$ outcomes. There are at most $\sum_{j=1}^m{\lfloor N\rfloor\choose j}$.

If correlations of these fixed menus on $\rho$ were local, every simulated pair would be local by classical processing. Self-adjointness of $D_\epsilon$ would give locality for all measurements on $(D_\epsilon\otimes D_\epsilon)\rho$. Thus a violation after noise implies violation of a facet for the menu on the original state. There are finitely many such facets since there are finitely many deterministic strategies, relative to the no-signaling affine hull spanned by products of single-site strategies.

## Why even a parent with many outcomes cannot save a power

There is a product of $m$ disjoint compact ray neighborhoods with nonempty interiors such that any tuple $P$ in their product is a basis of Hermitian matrices and $I=\sum_i w_i(P)P_i$ has all weights at least $a>0$. Use the coordinate rays and rays along $e_j+e_k,e_j+i e_k$ for each $j<k$. Off-diagonals give independence. Conjugate by the inverse square root of their sum, then normalize each projector and absorb its trace into its weight. Continuity gives the neighborhoods with uniformly bounded inverse basis maps.

For a simulated tuple measure leakage by $\sum_i {\rm tr}[(I-P_i)E_i]$. Its noisy target has leakage $\ell=\epsilon(d-1)$. One parent $F$ and one deterministic labelling $f$ therefore attain leakage at most $\ell$, by averaging. Put $t_y={\rm tr} F_y$ and $R_y=F_y/t_y$ for nonzero effects. Then

$$\sum_y t_y\|R_y-P_{f(y)}\|_2^2\le 2\ell,$$

in Frobenius norm, since ${\rm tr}(R_y^2)\le1$. Thus $I$ differs from $\sum_i b_iP_i$ by at most $\sqrt{2d\ell}$ with $b_i=\sum_{f(y)=i}t_y$. Uniform invertibility gives $b_i\ge a/2$ at sufficiently small noise.

If the same parent serves a second tuple $Q$ using $g$, the squared triangle bound gives $\sum_y t_y\|P_{f(y)}-Q_{g(y)}\|_2^2\le8\ell$. Hence each $P_i$ is within $\sqrt{16\ell/a}$ of some $Q_j$. Disjoint compact neighborhoods force $j=i$ at small noise. Each parent can cover only product volume $O_d(\epsilon^{m(d-1)})$ by the ball formula. The patch has fixed positive volume. This proves the matching lower bound with arbitrary parent outcome counts.

For qubits the exponent is four. This obstruction applies even to targets with only four labels. It does not preclude a smaller family if measurements can be adapted to the state and only a violation needs to be preserved.

## Sources

[Physics Commons PC-5546](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5546) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/189302807de5630d1e746be837e976127fda4b39/data/commons/p/277.json)

Background abstract — Bell inequalities: many questions, a few answers (https://arxiv.org/abs/quant-ph/0702021)
