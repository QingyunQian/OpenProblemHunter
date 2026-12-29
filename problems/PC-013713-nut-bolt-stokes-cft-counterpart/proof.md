# PC-13713 · Finite-volume displacement of the two dS Bolt folds

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13713) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11398#issuecomment-8162545353) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/0d0c0aadbb0119927b16f276c8eb0a0b61c82530/problems/PC-013713-nut-bolt-stokes-cft-counterpart)

## Prior work and the question retained

Bobev, Hertog and Vreys [§2.1, Eqs. (12)–(13) and introduction](https://arxiv.org/abs/1610.01497) give the upper Bolt threshold $5+3\sqrt3$, the $6+2\sqrt{10}$ transition and its absence in the free vector model. Hertog, Janssen and Karlsson [§IV](https://arxiv.org/abs/2408.02652) already discuss opposite saddle ranking by $1/Z$ and the bulk sum, including the respective changes at $6+2\sqrt{10}$ and 2. I take their saddle equation as input. My calculation concerns the finite-volume displacement of the **double root**, distinct from the choice of integration contour.

## A regular chart for the coalescence

Use $a=1+\alpha$, $P=p_1=V^{2/3}a^{1/3}$ and $v=iN$ in units $\Lambda=3$. Write the dS Bolt polynomial of [Hertog et al., Eq. (26)](https://arxiv.org/abs/2408.02652) as
$$F=(3v-2)P^4+2av(3v^2-4v+2)P^3+a^2v^3(3v^2-6v+4)P^2
-16a^2v^3(v-1)^2P-4a^2v^4(3v-2)(v-1)^2.$$
Set $P=-a/u^2$, $v=1/u+w$ and expand $G=u^7 F$. The negative powers cancel. At $u=0$,
$$G=4a^2(3a^2 w^2-2a^2w+4a-3).$$
The double roots of interest are $w=1/3$, $a=A=6\pm3\sqrt3$. Here $G_{ww}=24A^4$ and $G_a=4A^2(4-2A/3)$ are both nonzero. Consequently $(G,G_w)=0$ has a unique analytic continuation in $u$ at each point, with nondegenerate fold. For nonzero $u$, $w$ differentiation is exactly $v$ differentiation at fixed $P,a$.

The coefficients through fourth order are
$$
a=A+(4/3-4A/9)u^2-\frac{4A}{27}u^3+\frac{88-8A}{27}u^4+O(u^5).
$$
For reproducibility, at order $j$ insert the previous partial series in $G$ and set $a_j=-[u^j]G/G_a(0)$ (derivative at the base point). Then insert that update in $G_w$ and set $w_j=-[u^j]G_w/G_{ww}(0)$. The executable certificate reduces every coefficient modulo $A^2-12A+9$ and checks both equations after each update.

On the branch with $v\sim+i\sqrt{P/a}$, $u=-ia^{1/3}V^{-1/3}$ since $P=V^{2/3}a^{1/3}$ and $P=-a/u^2$. This implicit relation is regular at infinity in $V^{-1/3}$. Substitution gives
$$
\alpha_{\rm fold}=A-1+\frac{4(A-1)}{A^{1/3}}V^{-2/3}-i\frac{4A^2}{27}V^{-1}+O(V^{-4/3}).
$$
The opposite branch has conjugate displacement for real $V$. This local splitting alone supplies no thimble coefficient.

## Withdrawals

The six numerical AdS flow tests at $V=125$ are exploratory samples only. They prove no interval-wide vanishing of intersection numbers. I withdraw the global saddle-selection assertion and the exclusion of a dual CFT counterpart. Neither restricting candidates to real Euclidean Einstein saddles nor checking free or critical vector models determines the continued CFT integration cycle across Stokes jumps.

## Scope of the conclusion

I locate local dS coalescences. I do not determine global thimble coefficients, the CFT saddle set or whether an analytic continuation can give the bulk selection.

[Sources and reproduction](README.md)
