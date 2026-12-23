# A multiplicative necessary condition for finite attainment of quantum capacity

[PC-6348](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6348)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

At any finite block attaining capacity the receiver must dominate the environment in a geometric-mean quadratic form on every optimizer's support. Violation gives an explicit larger block and a positive rate increment. A qubit example passes the ordinary second-derivative test at the maximally mixed input but fails this one. We do not prove nonattainment by a fixed channel at every block.

## Argument

### A test on the support of one candidate

Regard a block of n uses as one channel with receiver B and complement E. Let $\rho$ be any input, and X any nonzero traceless Hermitian matrix supported on its range. Everything below is restricted to the corresponding supports. For $T=B,E$ put $\sigma=T(\rho)$ and $Y=T(X)$. The range condition on outputs follows by applying positivity to $-c\rho\le X\le c\rho$. Define in an eigenbasis of the positive part of $\sigma$
$$
 K_T=\sum_{i,j}\frac{|Y_{ij}|^2}{\sqrt{p_i p_j}},\qquad
 V_T=\frac{1}{K_T}\sum_{i,j}\frac{|Y_{ij}|^2}{\sqrt{p_i p_j}}\log^2(p_i/p_j)
$$
with V zero if K vanishes. Logs are natural. If $K_E>K_B$ then the rate of $\rho$ is strictly below capacity. In particular if $q_n=Q$, **every** n-block optimizer must satisfy $K_B\ge K_E$ as quadratic forms on its support, including collective directions across the n uses. This test uses no unknown optimizer of a larger block. Compare [Wu, Ma and Fullwood](https://arxiv.org/abs/2507.16920) on perturbative coherent information. What we need is an asymptotic tensorization of the curvature and a finite quantitative escape estimate.

### Tensorization

Write $J_T(r)$ for minus the second derivative in nats of the output entropy along $Y^{\otimes r}$ at $\sigma^{\otimes r}$. For one copy,
$$
 J_T(1)=\int_0^\infty {\rm Tr}\big[Y(\sigma+tI)^{-1}Y(\sigma+tI)^{-1}\big]\,dt
 =\sum |Y_{ij}|^2\frac{\log p_i-\log p_j}{p_i-p_j}.
$$
Use the continuous diagonal values. This follows by differentiating the resolvent integral of the logarithm. On r copies the log ratios add. For positive K let Z take $\log(p_i/p_j)$ with probabilities given by the normalized K summands. This law is symmetric by Hermiticity. With independent copies and $f(x)=(x/2)/\sinh(x/2)$, $f(0)=1$, one gets
$$
 J_T(r)=K_T^r\,{\mathbb E} f(Z_1+\cdots+Z_r).
$$
As $e^{-|x|/2}\le f(x)\le1$, Jensen and the second moment yield
$$
 K_T^r e^{-\sqrt{rV_T}/2}\le J_T(r)\le K_T^r .
$$
This proves a root limit without a commutativity or lattice hypothesis. A zero K gives identically zero curvature. In particular choose any $r\ge2$ with $r>V_E/(4\log^2(K_E/K_B))$ for positive $K_B$, or use two if $K_B=0$. Set $A=K_E^r e^{-\sqrt{rV_E}/2}$ and $D=K_B^r$. Then $A>D$.

### A certified increment

Rescale X so that $-\rho\le X\le\rho$, retaining notation for the rescaled quantities. Choose $0<u<(\sqrt A-\sqrt D)/(\sqrt A+\sqrt D)$. The matrices $\rho^{\otimes r}+sX^{\otimes r}$ for $|s|\le u$ are states by conjugating with the inverse square root of the input product. Their outputs are bounded between $1\pm u$ times the respective product outputs in Loewner order. Along the path the entropy curvature magnitudes are therefore between $(1+u)^{-2}$ and $(1-u)^{-2}$ times the central values. Indeed the resolvents have these comparison factors before squaring with exponent minus one, and the quadratic integrand acts on vectorized Y by the tensor product of a resolvent and its transpose, which preserves the order comparison. Consequently at least one endpoint improves the rate in bits per use by at least
$$
 \frac{u^2}{2nr\log 2}\left(\frac{A}{(1+u)^2}-\frac{D}{(1-u)^2}\right)>0
$$
by symmetric Taylor integration. The result holds even if the original candidate was only suspected to be optimal.

### Strict distinction from one-copy local curvature

Consider the Pauli mixture of weights $(13,1,1,1)/16$ in I,X,Y,Z order, $\rho=I/2$, direction $Z/2$ and the usual orthogonal environment flags. The receiver attenuates by $3/4$. The environment at the center is diagonal in the flags, and the perturbation has only two interchanged pairs, I with Z and X with Y, of magnitudes $\sqrt{13}/16$ and $1/16$. Thus
$$
 J_B(1)=K_B=9/16,\quad J_E(1)=1/8+13\log(13)/96<9/16,\quad
 K_E=(1+\sqrt{13})/8>9/16.
$$
By isotropy the first derivative vanishes and the ordinary curvature is strictly favorable in every nonzero tangent direction. Nevertheless the product of this strict local maximum can be improved. The test below also checks an explicit block by rational lower bounds retaining just the event of zero total log ratio. This example distinguishes tests. It is not a claim of a new channel capacity record. The obstruction at singular optimizers with very small support is important, since for rank one the test is vacuous.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
