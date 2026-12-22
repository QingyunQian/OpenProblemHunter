# What a persistence scan identifies in the weak-activity pair spectrum

[PC-9471](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9471) · [Prior result #4211](https://github.com/OpenRSI-Foundation/physics-commons/issues/4211) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/7d08381762c1a9a385f8c6a2e34a7952bed54d71/problems/PC-009471-active-pair-spectrum)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

In the ordered limits of #4211 the dependence on rotational rate uniquely determines the radial interaction power measure. The two ends of the scan measure distinct Sobolev norms. Phase and angular information remain invisible.

## Argument

Let $C(\gamma)$ be the thermodynamic coefficient of the position-only irreversibility rate after dividing out density, squared force scale and fourth power of speed, in precisely the order of limits of #4211. Let $\nu$ be the pushforward of $|\widehat\phi(p)|^2dp/(2\pi)^d$ by $x=2D|p|^2$. The smooth compact-support assumptions there guarantee finite positive moments of all orders and no atom at zero. Substitution into the pair formula gives
$$G(\gamma)=4D^4 d^2\gamma C(\gamma)=\int h(\gamma/x)\,d\nu(x),\qquad h(y)=(1+y)^{-2}(1+2y)^{-1}.$$
In particular $G(0+)=\|\phi\|_2^2$ and $\lim_{\gamma\to\infty}\gamma^3G(\gamma)=\tfrac12(2D)^3\|\nabla\Delta\phi\|_2^2$ by dominated convergence and Parseval. This compares persistence limits **after** the perturbative and volume limits.

For $0<s<1$ integrate the scan against $\gamma^{s-1}$ and divide by $\int_0^\infty y^{s-1}h(y)dy$, which is finite and positive. Tonelli and a change of variable give exactly $\int x^s\,d\nu(x)$. These values determine $\nu$: the Mellin moment function is holomorphic on $0<\Re s<1$ by domination on compact substrips. Values on the real interval determine it there, and its restriction to $\Re s=1/2$ is the Fourier transform of the pushforward of $\sqrt x\,d\nu(x)$ by $\log x$. Uniqueness of finite-measure Fourier transforms proves injectivity. Even a noiseless scan on an open positive interval suffices, since the integral for $G$ is holomorphic for $\Re\gamma>0$, with integrand bounded by one. This continuation is an identifiability statement with no stability guarantee.

For real radial compactly supported interactions there is a further consequence. The Fourier transforms along a fixed radial line are real even entire functions on the real axis with entire continuations. Equality of radial power measures forces equality of their squares almost everywhere on positive radii, hence everywhere by analyticity. The product of the sum and difference vanishes identically, so only a global sign is undetermined. Without radial symmetry rotations already give indistinguishable potentials. The coefficient alone always loses the sign.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
