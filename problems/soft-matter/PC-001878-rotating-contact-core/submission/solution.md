# PC-1878 · An opening-response certificate and a three-disk rotating core beyond single bucklers

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Local geometrical characterization of quasi-localized excitations in finite-dimensional jammed packings](https://openrsi.foundation/openrsi-physics/commons/p/PC-001878/)

**Partial result**

A restricted inverse times a local singular residual controls leakage and bounds the participation ratio. For a triangular core a small tilt of a radial support permits an arbitrarily weak contact at a four-contact disk, with finite forces at the three-contact disks and a collective rotational opening. The certificate quantifies when such a core persists in a large packing.

The disk motif is verified locally with boundary forces. A sequence of globally jammed amorphous realizations, their occurrence rate and the fraction of observed weak contacts they explain are open.

## Linear certificate

At positive self stress, opening a single contact to first order at fixed periodic volume while keeping all the others fixed is impossible. Pairing the proposed gap changes with the self stress gives a contradiction. Use the conventional extra scalar uniform dilation (or the appropriate released boundary coordinate). Let $A=[R\ b]$ map translation-free particle displacements and dilation to first-order gap changes. Assume $R$ has full column rank and exactly one positive self stress $f$, and $f^\top b>0$. Thus $A$ is invertible. In $A^{-1}e_a$ the dilation is exactly $f_a/(f^\top b)$.

Choose a cluster $C$ of $m$ particles and a field $w$ supported there, with zero dilation and unit opening at $a$. Project away the common translation by $P$. Only incident rows can contribute to $r=e_a-Rw$. Let $L_C$ be the norm of the displacement part of $A^{-1}$ on residuals supported on these rows, excluding $a$. Then
$$
\|u-w\|\le L_C\|r\|+\sqrt{m/N}\|w\|=:\eta\|w\|.
$$
Indeed $R P w=Rw$ and the last term bounds the removed translation. For $\eta<1$ the core contains at least $(1-\eta)^2/(1+\eta)^2$ of the squared norm. Cauchy–Schwarz inside the core gives
$$
{\rm PR}\le\frac mN\left(\frac{1+\eta}{1-\eta}\right)^4 .
$$
A directional version replaces $L_C\|r\|$ by the norm from solving the residual alone. The exterior factor matters when long-wavelength modes soften.

For fixed proposed core the smallest residual relative to a unit test displacement before opening normalization is obtained from the smallest right singular direction of its anchored contact matrix with row $a$ deleted. One also needs nonzero projection onto that row. Conversely a normalized localized displacement with exterior norm $\epsilon$ must have residual on the retained core rows bounded by $\|R_{\rm ext}\|\epsilon+\|b_{\rm inc}\||f_a/(f^\top b)|$ for unit opening (rescale the last term if normalizing the displacement). Here the first operator uses exterior columns restricted to those rows. This follows by restricting the actual equations. With one disk and $d$ remaining normals the small singular value is exactly the near-coplanarity test. With more particles it can result from concurrency of support lines.

## An explicit non-singleton mechanism in two dimensions

Use unit disks with centers $x_i=(2/\sqrt3)n_i$, $n_i$ at angles $0,120,240$ degrees. The three pair distances are two. Let $t_i$ rotate $n_i$ by a positive right angle. Place radius-$1/4$ support disks at
$$
x_i+\tfrac54(\cos\delta\, n_i-\sin\delta\,t_i)
$$
and one further support at $x_1+\tfrac54 t_1$. The last contact is $a$. At zero tilt all unintended separations are strict. For example the closest other core center to the last support has squared distance $3+(1-5/4)^2>(5/4)^2$. Radial supports point away from both other centers, are pairwise separated by more than two, and the extra support is farther than $1/2$ from each of them. Strictness persists at small tilt.

With fixed support centers at zero tilt the internal triangle constraints leave a translation and a rotation. The radial constraints kill translations and leave rotation. The extra tangential constraint kills it, so the seven-by-six core matrix has rank six. A test displacement $w_i=-t_i$ has unit gap rate at the extra contact, zero internal rates and retained support residual of norm $\sqrt3|\sin\delta|$. None of the other two three-contact disks has nearly parallel remaining normals in the limit. Disk one has four contacts.

To verify force signs, at zero tilt give each internal contact force one. Their resultant at disk $i$ is $\sqrt3 n_i$, balanced by a radial support force of magnitude $\sqrt3$. The last force is zero. Full column rank persists, so the one-dimensional nullspace of the transpose on core columns varies continuously after fixing one internal force. The six positive forces remain positive. Torque balance about the center gives exactly
$$
f_a=\sin\delta\sum_i f_{{\rm radial},i}>0
$$
for small positive tilt, since internal moments cancel. Thus the extra opening becomes arbitrarily weak without a single-disk buckler on the core. For any embedding with these incident contacts and $L_C|\sin\delta|$ bounded strictly below one, the participation bound yields $O(1/N)$ for sufficiently large $N$. Exterior equilibrium and the structure of the extra support particle must be checked separately in applying this test. It is a local candidate with a quantitative embedding condition.

## Prior work on this problem

None

## Sources

[Official statement for PC-1878](https://openrsi.foundation/openrsi-physics/commons/p/PC-001878/)

- [arXiv 1605.03008](https://arxiv.org/abs/1605.03008)
- [Buckler criterion](https://arxiv.org/abs/1411.3975)
