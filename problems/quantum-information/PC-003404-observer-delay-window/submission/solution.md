# PC-3404 · A delay window for qubit stabilization even from an orthogonal observer initialization

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Global recurrence and Lyapunov-Krasovskii stability conditions for delayed continuous quantum feedback](https://openrsi.foundation/openrsi-physics/commons/p/PC-003404/)

**Partial result**

For an amplitude-damped qubit with efficient Z readout and γ > 24κ, the target already attracts without control. For each finite gain I give a nonzero delay range preserving attraction despite observer mismatch, with exponential synchronization, full-history mean-square convergence and an entrance-time tail.

This is a sufficient criterion for the stated class, with a conservative measurement-to-damping restriction. The observer has the correct dynamics and actual measurement record but need not have the correct initial state.

## Plant and observer

Write $r=(x,y,z)$ for the true conditional Bloch vector, north pole $e$ for the target, $p=(1-z)/2$. Use amplitude damping to the north pole at rate $\gamma$, efficient monitoring $\sqrt\kappa Z$ with $\kappa>0$, and Hamiltonian $uY/2$, $u=-g\widehat x(t-\tau)$, $g>0$. With $d=\gamma/2+2\kappa$, set
$$
F(r)=(-dx+uz,-dy,\gamma(1-z)-ux),\qquad
G(r)=2\sqrt\kappa(e-zr).
$$
Setting $u=0$ gives $dp=-\gamma p\,dt-\sqrt\kappa(1-z^2)dW$, so $\mathbb E p(t)=p(0)e^{-\gamma t}$ for every delay. The martingale has bounded integrand. Feedback adds the sign-indefinite term $ux/2$ to the drift of $p$. The issue here is robustness of the joint observer and plant when that term is present, including mismatched histories, rather than a need for control to make the pole attractive. No claim extends this calculation to a plant with a repelling target.

The plant equation is $dr=F(r)dt+G(r)dW$. The observer uses the same applied $u$, its own vector in the coefficients and innovation $dW+2\sqrt\kappa(z-\hat z)dt$. This is the physical output minus its predicted drift. Use any continuous initial histories in the two closed balls. The standard normalized quantum filter preserves positivity on each successive delay interval. Equivalently, change the observer innovation by the bounded drift on each finite interval by Girsanov and use state preservation there. Coefficients are Lipschitz on the balls, giving a Markov segment process. The joint target is invariant.

## Test

Require
$$
\mu=\gamma-24\kappa>0,\qquad
b=\tfrac g2[(16d^2+32g^2)\tau^2+32\kappa\tau]<\gamma .
$$
For every finite gain this allows a nonempty interval. Choose $\lambda>0$ below $\mu$ with $c=\gamma-\lambda-b e^{2\lambda\tau}>0$ by continuity.

Let $D(t)=E|r-\hat r|^2$, $P(t)=E p(t)$, and $H_0$ the maximum of $p+|r-\hat r|^2$ on the given history. The common rotation cancels from the squared difference drift. Dissipation gives at most $-\gamma D$, noise costs at most $16\kappa D$ by the $4\sqrt\kappa$ Lipschitz bound, and the innovation correction costs at most $8\kappa D$ since $|G|\le2\sqrt\kappa$ (square $e-zr$). Thus $D(t)\le H_0 e^{-\mu t}$ for $t\ge0$.

Now $P'=-\gamma P-gE(x\widehat x_{t-\tau})/2$. Writing the product as a current square plus a discrepancy and using Young gives
$$
P'\le-\gamma P+\tfrac g2[E(x_t-x_{t-\tau})^2+D(t-\tau)] .
$$
For $t\ge\tau$, Cauchy on the drift and Itô isometry on the noise give, with suprema over $[t-2\tau,t]$,
$$
E(x_t-x_{t-\tau})^2\le
[(16d^2+32g^2)\tau^2+32\kappa\tau]\sup P+
8g^2\tau^2\sup D .
$$
Indeed $x^2\le4p$, $E\widehat x^2\le8P+2D$ and $G_x^2\le16\kappa p$. This increment estimate, rather than an absolute bound on the entire feedback product, makes the range nonempty even at large gain.

For $0\le t\le\tau$, $P'\le gP+5gH_0/2$ follows directly by bounding the delayed initial coordinate. Thus $e^{\lambda t}P(t)\le 4e^{(g+\lambda)\tau}H_0$. For later times comparison at a first upward crossing of a constant by $e^{\lambda t}P$ gives
$$
P(t)\le H_0 e^{-\lambda t}
\left[4e^{(g+\lambda)\tau}+\frac{g(1+8g^2\tau^2)e^{2\lambda\tau}}{2c}\right].
$$
In fact the delayed supremum costs $b e^{2\lambda\tau}$ times that constant, and the remaining forcing after weighting is at most $g(1+8g^2\tau^2)e^{2\lambda\tau}H_0/2$. Increase the barrier infinitesimally for strict comparison. Initial histories need no differentiability.

## From endpoints to recurrence

Let $U_t=(r_t-e,\hat r_t-e)$ here denoting the instantaneous six-vector. Its second moment is bounded by $12P+2D$. For $t\ge2\tau$ write the SDE on $[t-\tau,t]$ in integral form. The joint drift and diffusion vanish at the target and their norms are bounded by $K(|U_s|+|U_{s-\tau}|)$, for instance $K=10(1+\gamma+\kappa+\sqrt\kappa+g)$ from the displayed coefficients. Cauchy and the $L^2$ martingale maximal inequality give
$$
E\sup_{t-\tau\le s\le t}|U_s|^2
\le [3+12K^2(\tau^2+4\tau)]\sup_{t-2\tau\le s\le t} E|U_s|^2 .
$$
The same estimate on an initial interval starting at zero adds the deterministic initial supremum. Since $p$ is linear in distance along the pole axis, this gives an exponential estimate with initial size $H_0$, not necessarily the squared initial distance. For a qubit Euclidean Bloch distance equals trace norm of the state difference. For first entrance into the open segment ball of radius $\epsilon$, the probability of no entrance by $t$ is bounded by the last display divided by $\epsilon^2$. In particular entrance is almost sure from every initial pair. Applying the same maximal estimate on successive intervals and summing probabilities gives almost sure convergence, hence eventual permanent residence in every fixed tube. This argument uses no single history Lyapunov functional.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003404/)

- [Feedback review](https://arxiv.org/abs/2609.06111)
- [Delay stabilization background](https://arxiv.org/abs/0709.1339)

## Prior work on this problem

[#8877](https://github.com/OpenRSI-Foundation/physics-commons/issues/8877) uses frozen-record observability and a local estimate. Here an observer can start even orthogonal to the plant. The proof uses damping of their error and preserves the stabilizing sign of the current-time part of an arbitrarily large delayed gain.
