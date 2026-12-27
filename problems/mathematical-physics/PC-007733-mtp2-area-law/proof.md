# A strict area law from attractive amplitudes and two-point clustering

**PC-007733 · Partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Statement

Consider a pure state on a finite rectangular box of $\mathbb Z^D$, with an ordered basis $0,\ldots,q-1$ at each site. Assume that in this product basis it has nonnegative amplitudes $\sqrt{p(x)}$, and the probability law $p$ satisfies the FKG lattice condition, also called multivariate total positivity of order two (MTP$_2$):
$$
p(x\wedge y)p(x\vee y)\ge p(x)p(y)
$$
with coordinatewise minimum and maximum. Zeros are allowed. Write $X_i(x)=x_i$ and use nearest-neighbor graph distance.

**Theorem.** Suppose the ordinary, unconditioned covariances satisfy
$$
0\le\operatorname{Cov}_p(X_i,X_j)\le K e^{-\mu\,d(i,j)}
\quad(i\ne j).
$$
Then for every subset $A$,
$$
S(\rho_A)\le C(D,q,K,\mu)\,|\partial_\Lambda A|,
$$
where the boundary counts crossing edges inside the box. No shape or aspect-ratio assumption is needed.

**Consequence for the question.** In three dimensions, assume the unique gapped ground state has the stated amplitude property in some product basis. Exponential clustering for bounded finite-range interactions supplies the hypothesis by applying it to the diagonal one-site variables. Hence the constant depends only on $q,R,J,\Delta$ in the notation of PC-007733. This includes inhomogeneous ferromagnetic transverse-field Ising systems with arbitrary longitudinal fields, subject to the question's gap and interaction bounds. The result does not cover general sign structures or even arbitrary nonnegative ground states.

The key point is to charge the entropy cost of revealing a conditioning spin to a local change in a coherent preparation. Its size on the actual state is governed by an **average** conditional covariance. No single buffer has to decouple the entire cut.

## 1. A conditional estimate

For distinct $i,j$ and any set $Z$ of other coordinates, write $p_{i|Z}$ for the conditional law at $i$. We first show
$$
\mathbb E\big\|p_{i|Z,X_j}-p_{i|Z}\big\|_1
\le 4\,\mathbb E\operatorname{Cov}(X_i,X_j\mid Z)
\le 4\operatorname{Cov}(X_i,X_j). \tag{1}
$$

At fixed positive-probability $Z=z$, the conditioned distribution satisfies the same lattice inequality. By the finite FKG inequality all increasing functions of the remaining coordinates are positively correlated. For $0\le a,b\le q-2$ put
$$
C_{ab}(z)=\operatorname{Cov}(\mathbf 1_{X_i>a},\mathbf 1_{X_j>b}\mid z)\ge0
$$
and extend the array by zeros at $-1$ and $q-1$. The joint probability table minus the product of the marginals is its mixed first difference, since $\mathbf 1_{X_i=u}=\mathbf 1_{X_i>u-1}-\mathbf 1_{X_i>u}$. The entrywise $\ell^1$ norm of the difference is at most $4\sum C_{ab}(z)=4\operatorname{Cov}(X_i,X_j\mid z)$. That norm is exactly the conditional expectation of the left-hand integrand in (1).

For the second inequality, reveal the coordinates of $Z$ one at a time. Given an already revealed prefix, each of the means of $X_i,X_j$ conditional on the next coordinate is increasing in its value on its support. Indeed the two-coordinate marginal of the conditioned distribution is MTP$_2$ by closure under marginalization. For values $s<t$ of the next coordinate, its nonnegative two-by-two minors imply stochastic ordering of the two conditional laws. Explicitly, the difference of their means times the two column masses is a sum over $u<v$ of $(v-u)$ times the corresponding minor. The two increasing means have nonnegative covariance under the law of that coordinate. Total covariance now implies that revealing it cannot increase the expected remaining covariance. Iterating proves (1). All statements concern events of positive probability.

## 2. Coherent preparation in order of distance

Fix an arbitrary order of sites. Before site $i$ is prepared, the earlier sites are in the state with amplitudes equal to the square roots of their joint marginal, and all later registers including $i$ are blank. First rotate $i$ to the unit vector of square roots of its unconditional probabilities. Order the earlier sites by increasing distance from $i$, breaking ties arbitrarily.

When the next earlier site $j$ is added to the controls, let $Z$ be the earlier controls already used at this step. Conditional on their values $z$ and the value $y$ at $j$, apply a unitary on site $i$ taking
$$
\big(\sqrt{p_{i|z}(u)}\big)_u\quad\text{to}\quad
\big(\sqrt{p_{i|z,y}(u)}\big)_u .
$$
This is a single controlled unitary, defined blockwise. Use arbitrary extensions on unused vectors and zero-probability controls. The controls are left in their computational basis in each branch. At the end of the updates the amplitudes equal the square roots of the joint marginal including $i$, by the chain rule. This proves the inductive premise and prepares the exact state. The construction is for entropy accounting and need not run in polynomial time.

If the update has radius $r=d(i,j)$, its support is inside the ball of radius $r$ about $i$. Orthogonality of distinct earlier configurations shows that the squared vector change is
$$
\mathbb E\sum_u
\left(\sqrt{p_{i|Z,X_j}(u)}-\sqrt{p_{i|Z}(u)}\right)^2
\le 4K e^{-\mu r},
$$
using $(\sqrt a-\sqrt b)^2\le|a-b|$ and (1). The trace distance between the two pure states, and hence between their restrictions, is at most
$$
e_r=\min(1,2\sqrt K\,e^{-\mu r/2}).
$$
This estimate does not approximate the controlled gate uniformly over all possible input vectors.

## 3. Entropy cost and summation

A gate acting on one side of the cut has zero cost. For a crossing update let $A_0$ be the portion of $A$ inside its supporting ball and $A_1=A\setminus A_0$. The state on $A_1$ does not change. Therefore the change of $S(A)$ is the change of $S(A_0|A_1)$. Put $b_r=(2r+1)^D$. By [Winter's conditional entropy continuity inequality, Lemma 2](https://arxiv.org/pdf/1507.07775), the absolute change is at most
$$
g_r=2 e_r b_r\log q+
(1+e_r) h_2\big(e_r/(1+e_r)\big)
$$
with natural logs and binary entropy in nats. The dimension of the rest of $A$ is absent from this expression.

For a crossing update the center $i$ is at distance at most $r$ from some endpoint of an edge of $\partial_\Lambda A$. Follow a shortest path inside the box from $i$ to a control on the opposite side. Thus at most $2|\partial_\Lambda A| b_r$ centers are possible. Each center uses at most $b_r$ controls at distance $r$. This counts even updates with $i,j$ on the same side that cross through a previously added control. Starting with entropy zero and summing gives
$$
S(\rho_A)\le 2|\partial_\Lambda A|\sum_{r\ge1}b_r^2g_r.
$$
The series is finite because $b_r$ grows polynomially and the entropy term is $O((1+r)e^{-\mu r/2})$ for large $r$. This proves the strict bound.

## 4. A noncommuting spin family

For example let
$$
H=-\sum_{i<j}J_{ij} Z_i Z_j-\sum_i h_i Z_i-\sum_i b_i X_i^{\rm Pauli},
\qquad J_{ij}\ge0,\quad b_i\ge0,
$$
where the $h_i$ have unrestricted sign and the interaction bounds of the question hold. The unique ground state can be chosen nonnegative in the $Z$ basis because all off-diagonal entries are nonpositive. Equivalently taking absolute values of the amplitudes cannot increase energy.

To see the lattice condition, take the diagonal of the finite-volume Gibbs operator in that basis and use the Lie product formula with $M$ time slices. Before summing out the other slices, the weight is a product of nonnegative factors on periodic space-time configurations. Each spatial factor $\exp[(\beta/M)J_{ij}z_i z_j]$ is log-supermodular in ordered signs $z_i,z_j$. One-site fields preserve this property. Each time-edge matrix has diagonal $\cosh(\beta b_i/M)$ and off-diagonal $\sinh(\beta b_i/M)$, with determinant one, hence also satisfies the two-variable lattice inequality. Products, normalization and marginalization preserve MTP$_2$. Letting $M\to\infty$ and then $\beta\to\infty$ gives the desired property of $p$ by closedness and uniqueness. The argument allows zero transverse fields. Exponential clustering for the unique gapped ground state finishes the application.

[Aizenman and Warzel](https://doi.org/10.1007/s00220-025-05324-3) obtained an area bound with a logarithmic correction for general regular cuts in their Ising application, and a strict result for special cylindrical cuts. The present argument removes the cut-size logarithm under the hypotheses above. It uses the lattice condition, which is stronger than merely requiring positive pairwise correlations.
