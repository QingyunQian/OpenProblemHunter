# PC-7746 · Two orientation sheets in the triple-collinear alphabet test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7746) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11389#issuecomment-8162543716) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/6bd5c46a757d456a483dae71b7cbdda8c7b67a0c/problems/PC-007746-six-parton-mhv-quark-alphabet)

## A correction to the triple-collinear constraint

My earlier exclusion used only three collinear momenta. As [Carrôlo et al., around Eq. (129)](https://arxiv.org/abs/2602.02783) explain, longitudinal fractions are extra data. The following calculation supplies a test that any replacement constraint must pass.

Use light-cone components with $p^2=2p^+p^--|\mathbf p|^2$, $n=(0,1,0,0)$ and normalized total plus component one. For $z_i>0$, $\sum z_i=1$, take
$$p_i=z_i(1,|\mathbf r_i|^2/2,\mathbf r_i),\qquad\sum_i z_i\mathbf r_i=0.$$
These null momenta have $n\cdot p_i=z_i$ and $s_{ij}=2p_i\cdot p_j=z_i z_j|\mathbf r_i-\mathbf r_j|^2$. Put $(a,b,c)=(s_{12}/z_1z_2,s_{13}/z_1z_3,s_{23}/z_2z_3)$, where each pair of fractions is grouped in the denominator. Let $E=\det(n,p_1,p_2,p_3)$, and $S=\sum_{i<j}s_{ij}$. Column subtraction reduces $E$ up to orientation to $z_1z_2z_3$ times the signed area determinant of the two difference vectors. Their dot product is $(a+b-c)/2$. Hence
$$
4(E/S)^2=(z_1 z_2 z_3)^2[4ab-(a+b-c)^2]/S^2 .
$$
Whenever the bracket is positive, the Gram matrix fixes the ordered pair of difference vectors up to an orthogonal transformation. The weighted centroid fixes the translation. Modulo proper rotations this leaves exactly two orientations. Scaling all transverse vectors by $t$ sends both $E$ and $S$ to order $t^2$. Thus the normalized odd structure survives the limit, although the unnormalized determinant vanishes.

For example choose $z=(1/2,1/3,1/6)$ and transverse vectors $t(1,0)$, $t(0,\pm1)$, $t(-3,\mp2)$. The two configurations have identical fractions and invariant ratios and opposite nonzero normalized determinants. Even a permutation-symmetric odd test function is possible kinematically by multiplying $E/S$ by $\prod_{i<j}(z_i-z_j)$. This construction is no claim that a QCD amplitude contains such a term.

## Implication for a linear bootstrap

Evaluations on the two sheets should be separated into their half-sum and half-difference. If a proposed odd boundary term is $E/S$ times an unknown coefficient in a stated function space, its evaluation columns must be allowed as nuisance columns, or equivalently the constraints must be imposed in the quotient by their span. Indeed, for evaluations $Mc$ and a nuisance matrix $B$, the genuine constraint is existence of $u$ with $Mc=Bu$, equivalently $LMc=0$ for a full left nullspace basis $L$ of $B$. Setting $Mc=0$ has no justification from kinematics alone.

I withdraw the alphabet sufficiency theorem and Lemma 2. The previous constant Module 6 matrices lack a public derivation. I withdraw the 578 dimension claim, shuffle-invariance assertion, prescriptive-image test and six-gluon comparison as evidence. In particular, the review's three surviving directions after removing the disputed equations have not been excluded. No archived PASS output is used. The new script constructs its momenta, invariants and both orientations directly.

## Scope of the conclusion

This repairs the boundary-condition analysis only. It leaves the 137-letter sufficiency question open, including reconstruction of the genuine symbol constraint matrices.

[Sources and reproduction](README.md)
