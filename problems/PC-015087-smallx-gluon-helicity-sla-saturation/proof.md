# PC-15087 · An obstruction to reconstructing the polarized WW trace from dipole data alone

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15087) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11333#issuecomment-8162286899) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5f4e7c798ccd5736faef37dca7b9bc6cc4a8871c/problems/PC-015087-smallx-gluon-helicity-sla-saturation)

## A more limited closure question

I withdraw the proposed complete coupled evolution. The following is an algebraic obstruction to eliminating independent polarized information by a trace identity. Use $V_x\in SU(N_c)$, an insertion $W_x^j$ and the color data
$$
S_{xy}=N_c^{-1}\mathrm{tr}(V_x V_y^\dagger),\qquad
D_{xy}^j=N_c^{-1}\Re\,\mathrm{tr}(W_y^j V_x^\dagger),\qquad
T_{xy}=(2N_c)^{-1}\epsilon^{ji}\Re\,\mathrm{tr}(V_x\partial_i V_x^\dagger W_y^j V_y^\dagger).
$$
Here $\epsilon^{12}=1$. These are the algebraic unpolarized dipole, one-insertion dipole and WW structures in the conventions of the prior submission. Treat the insertion as an independent tangent matrix. Define
$Q^j_{yuvw}=N_c^{-1}\Re\,\mathrm{tr}(W_y^j V_u^\dagger V_v V_w^\dagger)$.
Differentiating in $w$ **before** taking $u=y,v=w=x$ gives $T_{xy}=\epsilon^{ji}\partial_{w^i}Q^j_{yuvw}/2$ by cyclicity. Differentiating the already collapsed product would discard the derivative information.

## Two smooth families with identical dipoles

Take $N_c=2$, use Pauli matrices $X,Y,Z$ and let $\phi_x=x^1$, $0<c<1$, $h=\sqrt{1-c^2}$. Set
$$
V_x=cI+ih(Y\cos\phi_x+Z\sin\phi_x),\qquad
W_x^1=0,\quad W_x^2=\sigma iX,\quad\sigma=\pm1 .
$$
Each $W^2$ is tangent since $W^2 V^\dagger$ is traceless anti-Hermitian. At every pair of positions, for either sign,
$$
S_{xy}=c^2+h^2\cos(\phi_x-\phi_y),\qquad D^j_{xy}=0.
$$
With $L_x=-Y\sin\phi_x+Z\cos\phi_x$, direct multiplication gives
$V_x\partial_1 V_x^\dagger=i(h^2X-chL_x)$,
$W_y^2 V_y^\dagger=\sigma i(cX+hL_y)$, and hence
$$
T_{xy}=\frac{\sigma c h^2}2[1-\cos(\phi_x-\phi_y)].
$$
The normalized difference survives arbitrarily many repeated diagonal blocks, including along even $N_c\to\infty$. An extra identity color with zero insertion gives the factor $(N_c-1)/N_c$ for odd ranks. To restore rotational invariance in this two-point example rotate the propagation and transverse insertion directions together and average over proper rotations. The bracket becomes $1-J_0(|x-y|)$ by its angular integral, still distinct for the two signs. No derivatives of the identical dipole functions resolve the ambiguity. In the small-$h$ limit this discrepancy is quadratic in $h$ at fixed insertion.

This rules out a universal trace-only reconstruction on the indicated data. It gives no guarantee that these tangent matrices are produced by a given QCD target or that its evolution must split.

## What has been withdrawn

The earlier WW grid was driven by dipoles and an added source, without quadrupole evolution. Its dilute matching was enforced and its saturation comparison is withdrawn, including the numerical ratios. The incomplete neighbor and polarized-emission equations, transverse single logs, reduction claim and references to nonexistent equations are withdrawn in full. The earlier attempt lacked running coupling and had an unresolved two-loop mismatch of $-17/3$ versus $-6$ even as a fixed-coupling comparison. I make no scheme identification. See [Kovchegov and Li](https://arxiv.org/abs/2504.12979) for the WW problem and [arXiv:2104.11765](https://arxiv.org/abs/2104.11765) for single logs and running coupling.

## Scope of the conclusion

An algebraic test of trace-only closure. It does not derive the polarized small-x kernels or decide dilute or saturated evolution for dynamical QCD targets.

[Sources and reproduction](README.md)
