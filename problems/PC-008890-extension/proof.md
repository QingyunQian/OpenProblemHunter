# Stability fixes the second-order contribution of the no-loss branch

[PC-8890](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8890) · [Prior result #4215](https://github.com/OpenRSI-Foundation/physics-commons/issues/4215) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/ade161672bd976a9dcc32bd5ed58faec649b2c58/problems/PC-008890-low-dose-phase)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

At small dose the best possible adaptive improvement over independent particles is at most (pi^2/3)(1-eta)D + O_eta(D^(3/2)), improving the coefficient 2 pi^2 in #4215. A matched quadratic term for the surviving branch cancels. The possible advantage on lost probes remains unresolved.

## Argument

Let $0<\eta<1$ be fixed, $R_0=\pi^2/3$, and $L$ the wrapped squared loss minus $R_0$. Denote its nonzero Fourier coefficients by $l_j=2(-1)^j/j^2$, with $l_0=0$. Use the no-loss expansion from #4215,
$$f(\theta)=u_0+\sum_{k\ge1}\eta^{k/2}e^{ik\theta}u_k,\qquad c_k=\sum_{i=0}^{k-1}\eta^i,$$
where $\sum_{k\ge1}c_k\|u_k\|^2\le D$, $\|u_0\|\le1$, and total averaged loss-branch mass is at most $(1-\eta)D$. These estimates hold for adaptive controls by the analytic contraction and absorbed-dose argument there. Dilate the estimate POVM to a spectral measure of $\widehat\theta$ and use the corresponding isometric images of the vectors. Put $x_k=\sqrt{c_k/D}\exp(ik\widehat\theta)u_k$, $d_k=\eta^{k/2}/\sqrt{c_k}$ and $a_k=-l_k d_k$. Then $\|x\|_{\ell^2}\le1$, $A=\|a\|_2=2\sqrt S$ where $S=\sum_{k\ge1}\eta^k/(k^4 c_k)$. Integration over the true phase gives the centered no-loss risk
$$-2\sqrt D\,\Re\langle a\otimes u_0,x\rangle+D\langle x,Bx\rangle,\qquad B_{jk}=d_j d_k l_{j-k},$$
where $B$ acts trivially on the dilation space. Indeed write $\theta=(\theta-\widehat\theta)+\widehat\theta$ fiberwise. The real symmetric matrix is bounded by $\|L\|_\infty$ as a compressed multiplication operator with diagonal contractions.

Let $y=a\otimes u_0/A$ and $\delta=1-\Re\langle y,x\rangle\in[0,2]$. Then $\|x-y\|\le\sqrt{2\delta}$ and $1-\|u_0\|^2\le2\delta$. Thus with $B_*=\langle a,Ba\rangle/A^2$,
$$|\langle x,Bx\rangle-B_*|\le 2\|B\|(\sqrt{2\delta}+\delta).$$
The leading excess $2A\sqrt D\,\delta$ absorbs this error times $D$ up to $O_\eta(D^{3/2})$ by completing the square. Loss branches contribute at least $-R_0(1-\eta)D$. Hence the fully adaptive risk is at least
$$R_0-2A\sqrt D+[B_*-R_0(1-\eta)]D-O_\eta(D^{3/2}).$$

Conversely use the orthogonal single-photon paths of #4215 with amplitudes $\sqrt{D/c_k}\,a_k/A$ truncated at $K$ and renormalized using $A_K$. Complete with the bypass and use the Fourier readout there. In the phase representation the rotated path vectors coincide up to their amplitudes. The centered quadratic term is exactly $D B_{*,K}$, and the linear term is $-2A_K\sqrt D$ times the bypass amplitude $1-O(D)$. Vacuum guesses are uniform. Take the infimum as $K\to\infty$ to get at most $R_0-2A\sqrt D+B_*D+O_\eta(D^{3/2})$. Subtraction proves the stated bound. Finite protocols suffice for this upper estimate, and the converse passes to almost surely terminating protocols by the truncation in #4215.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
