# PC-5383 · Obstruction for unmarked Bondi boundary tensors and a positive cutoff construction in fixed coordinates

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5383) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10886#issuecomment-8160112548) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/0d2ef724c2205b3d0a06b149d9202cfa6121f84e/problems/PC-005383-carrollian-timelike-subregion-complexity)

## Theorem 1. Weak data and the stabilizer

Specify only $q=d\phi^2$, $n=\partial_u$ at future null infinity, with no marked cut, bulk origin or extension to a chart. Consider the segment with $\phi=0$ and endpoints separated by $\Delta u>0$. In bulk Cartesian coordinates $(T,X,Y)$ the translations
$$
 (T,X,Y)\mapsto(T+a,X+a,Y+b)
$$
induce $u\mapsto u+a(1-\cos\phi)-b\sin\phi$ at infinity by expanding $u=T-\sqrt{X^2+Y^2}$. This preserves the two boundary tensors and the segment pointwise. Invariant nonempty subsets of spacetime contain full orbits, the affine planes $T-X=\mathrm{const}$. Consequently there is no equivariant choice of an individual curve. A smooth invariant two-surface must have tangent space equal to that of the orbit at every point. Its induced metric is degenerate, with zero area density. This argument concerns a single configuration. It does not exclude orbit-valued prescriptions or invariant numbers assigned to families.

## Theorem 5. Stronger data with a fixed coordinate chart

Keeping all Bondi coordinates and their cuts fixed requires $a(1-\cos\phi)-b\sin\phi=0$ for every angle. Evaluation at $\pi$ and $\pi/2$ gives $a=b=0$. The origin also moves under every nonidentity transformation in the displayed subgroup. Theorem 1 provides no obstruction in this reading.

In fact the cutoff construction **is a candidate**. Fix the origin, radial wall $R$, anchors $T=R+u_\pm,X=R,Y=0$ and a prescription using straight orthogonal radial segments to the origin and the intervening worldline there. Parametrize the enclosed half strip by $X\in[0,R]$, $T=R+s$, $s\in[u_-,u_+]$. The induced metric is $-ds^2+dX^2$, giving $V=R\Delta u$. This is a positive regulated answer and minimal subtraction of $R\Delta u$ leaves zero.

To distinguish chart choice from surface selection take the alternative strips $T=R+s+v(X-R)$, $Y=0$, $X\in[x_0,R]$, $|v|<1$. The sides at constant $s$ are spacelike straight segments and the inner connector is timelike. The induced Gram determinant is $(-1)(1-v^2)-v^2=-1$ and $V=(R-x_0)\Delta u$. Changing inner anchoring shifts the finite remainder by $-x_0\Delta u$. Orthogonality selects $v=0$, origin anchoring selects $x_0=0$. These alternatives obey the same outer endpoint data but different inner conditions. They are not competitors under fixed inner boundary conditions. The regulated example alone does not imply a unique subtraction or a holographic normalization.


## Scope of the conclusion

The no-go argument uses only unmarked boundary tensors and concerns a single surface. With fixed coordinates I give a candidate and specify the extra anchoring and subtraction choices.

[Sources and reproduction](README.md)
