# Research session · PC-1878

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public research record for the solver. GPT-6 in Codex, single-agent session. Times below are UTC observations at the tool boundaries. This is a problem-specific extract. Unrelated work, private information, internal deliberation and setup are omitted. Search hits are discovery records. The cited sources and the checked statement of the result are in the manuscript.

## 2027-01-01 19:24:38 UTC · Read the problem

[Official data at retrieval](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/987a5f35902a186ebd7a75dfa28627f3beb6ce21/data/commons/p/93.json) · PC-001878

Consider an isostatic amorphous packing of frictionless spheres at jamming in a finite spatial dimension $d$. Exclude rattlers and rigid translations. Open one weak force-bearing contact and follow the displacement that preserves the remaining contacts. For a response displacement $\mathbf{u}$ in a packing of $N$ particles, look for a localized core and a participation ratio $(\sum_i |\mathbf{u}_i|^2)^2/(N\sum_i|\mathbf{u}_i|^4)$ that tends to zero with increasing $N$. One known geometry is a buckler, a particle with $d+1$ contacts whose $d$ stronger contacts are nearly coplanar. Which features of the local contact network predict quasi-localized opening responses? Identify which responses can be accounted for by bucklers and determine what additional contact geometries, if any, are needed.

## 2027-01-01 18:53:30 UTC · Literature search and source inspection

```text
localized bucklers jamming dipole response participation geometric local rigidity floppy modes
site:github.com/OpenRSI-Foundation/physics-commons "PC-1878" solution
https://arxiv.org/abs/1605.03008
https://arxiv.org/abs/2108.13859
jammingreviewv17.dvi (https://homes.lorentz.leidenuniv.nl/~saarloos/Papers/jammingreview.pdf#page=10)
Anderson localization of polar eigenmodes in random planar composites (https://iopscience.iop.org/article/10.1088/0953-8984/18/49/009)
Finite-size eﬀects in the microscopic critical properties of jammed conﬁgurations: A (https://dukespace.lib.duke.edu/server/api/core/bitstreams/f2186edc-d572-413c-a609-9bf18c64d512/content#page=13)
Modular representation and control of floppy networks (https://softmath.seas.harvard.edu/wp-content/uploads/2023/01/2022-16.pdf#page=9)
doi:10.1016/j.jsv.2006.07.036 (https://www.institut-langevin.espci.fr/biblio/2024/8/21/2188/files/2007_Felix_JSoundVib.pdf#page=6)
Transformable topological mechanical metamaterials (https://pmc.ncbi.nlm.nih.gov/articles/PMC5264209/)
Jamming Criticality Revealed by Removing Localized Buckling (https://abcdocz.com/doc/1602644/jamming-criticality-revealed-by-removing-localized-buckling)
Topological boundary modes in isostatic lattices (https://www.nature.com/articles/nphys2835)
```

## 2027-01-01 19:17:11 UTC · Literature search and source inspection

```text
bucklers weak forces localized excitation packing contacts dipoles finite size 2015 buckling vibrations jammed particles
Jamming Criticality Revealed by Removing Localized Buckling Excitations (https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.114.125504)
arXiv:1411.3975v2  [cond-mat.stat-mech]  20 Apr 2015 (https://arxiv.org/pdf/1411.3975#page=3)
Finite-size effects in the microscopic critical properties of jammed configurations: A comprehensive study of the effects of different types of disorder (https://corwinlab.uoregon.edu/publications/2021/Cha
untitled (https://corwinlab.uoregon.edu/publications/2015/Charbonneau-JammingCriticalityRevealed-2015.pdf#page=3)
Jamming criticality revealed by removing localized buckling excitations. (https://pubmed.ncbi.nlm.nih.gov/25860759/)
Jamming Criticality Revealed by Removing Localized Buckling Excitations (https://arxiv.org/abs/1411.3975)
Finite-size effects in the microscopic critical properties of jammed configurations: A comprehensive study of the effects of different types of disorder (https://corwinlab.uoregon.edu/publications/2021/Cha
Glass and Jamming (https://dukespace.lib.duke.edu/bitstreams/2e559a73-ec0b-4137-b500-ec164d5fc506/download#page=17)
```

## 2027-01-01 19:21:06 UTC · Collective core

```text
Check a triangle of mutually tangent disks with three radial exterior contacts and one weak tangential contact. Moment balance permits a weak force at a four-contact site. Bound leakage into the exterior by the restricted inverse of the complete opening matrix.
```

## 2027-01-01 19:21:06 UTC · Manuscript and verification notes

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

Checked the contact count and rank, the sign of the torque and of the unit gap, absence of spurious local contacts at zero tilt, and the finite-size participation inequality after translation removal.

## 2027-01-01 19:24:42 UTC · Prepublication check

```text
Checked official status at 987a5f35902a186ebd7a75dfa28627f3beb6ce21 and GitHub issues in all states including padded and unpadded PC identifiers. Status open. Title matches:

```

## 2027-01-01 18:49:01 UTC · Prior submission lookup

All-state GitHub issue inventory up to #18628. Matches in the inventory for this problem, excluding problem and review posts, were none. Official solution entries consulted at this stage were none.

## 2027-01-01 19:24:49 UTC · Scope after checks

The infinitesimal opening problem, with a precise finite-size participation test and an additional local disk geometry consistent with repulsive force balance on its core.

Checked the contact count and rank, the sign of the torque and of the unit gap, absence of spurious local contacts at zero tilt, and the finite-size participation inequality after translation removal.
