# PC-7517 · Sharp bound by closing a family of relative cycles

Here is a direct replacement for the estimate in Section 1 of the [proof](proof.md). It improves the constant and avoids the inverse reduction inequality. The facts about generating functions for the Hamiltonian orbit of the zero section and spectral numbers are the same as in the proof. See [Viterbo's lecture notes](https://www.imo.universite-paris-saclay.fr/~claude.viterbo/Cours-M2-2021/Quanti-chapters.pdf), especially Propositions 6.1–6.3 and the external product argument on p. 172. All (co)homology below is over the field with two elements.

**Claim.** Let $`L`$ be an embedded circle Hamiltonian isotopic to the zero section $`O`$ in $`T^*(\mathbb R/\mathbb Z)`$. If $`p\ge -t`$ everywhere on $`L`$, with $`t>0`$, then

```math
\gamma(L,O)\le t.
```

No upper bound on $`p`$ enters. The coefficient one is optimal. In Section 3 of the proof this replaces the defect bound $`3n`$ by $`n`$.

Write $`\mathbb T=\mathbb R/\mathbb Z`$. Take a generating function $`S(q,u)`$, $`u\in\mathbb R^k`$, equal to a nondegenerate quadratic form $`Q(u)`$ outside a bounded fiber set. An additive normalization is immaterial. Its fiber-critical locus parametrizes $`L`$ diffeomorphically by $`(q,u)\mapsto(q,S_q(q,u))`$. Denote the top-class selectors of $`S`$ and $`-S`$ by $`c_+(S)`$ and $`c_+(-S)`$. Duality gives $`\gamma(L,O)=c_+(S)+c_+(-S)`$.

## A top cycle of small height

Put $`X=\mathbb T_q\times\mathbb R^k_u\times\mathbb R^k_v`$, and define

```math
D_s(q,u,v)=S(q-s,u)-S(q,v),\qquad
N_R=\{(q,u,v)\in X: Q(u)-Q(v)\le -R\}.
```

We use $`s\in[0,1]`$ and identify its endpoints. Write $`D`$ for the resulting function on $`\mathbb T_s\times X`$. The index of $`Q(u)-Q(v)`$ is $`k`$, so $`H_{k+1}(X,N_R)`$ is one-dimensional and $`H_{k+2}(X,N_R)=0`$ for any $`R>0`$. This follows by contracting the positive directions, then taking a large disk in the negative directions relative to its boundary.

For every $`\delta>0`$ and sufficiently large $`R`$, we will represent the generator of

```math
H_{k+2}(\mathbb T_s\times X,\mathbb T_s\times N_R)
```

in $`\{D\le t+2\delta\}`$. In this argument the uncut difference is used throughout. The function $`D_s-(Q(u)-Q(v))`$ and all its first derivatives are uniformly bounded. In particular the space gradient of $`D_s`$ grows at least linearly at fiber infinity.

First, all space-critical values at $`s=0`$ are zero. Indeed the two fiber-critical points with the same base and momentum are the same point of the generating family. Hence for any $`b>0`$ inclusion of $`(\{D_0\le b\},N_R)`$ into $`(X,N_R)`$ induces an isomorphism, once $`N_R`$ lies below zero. On $`D_0\ge b`$ the normalized negative gradient $`-\nabla D_0/|\nabla D_0|^2`$ is bounded and decreases $`D_0`$ at unit speed. Flowing for time $`\max(D_0-b,0)`$ gives the retraction. Choose a relative cycle $`z`$ representing the top generator in $`\{D_0\le\delta\}`$.

At each space-critical point of $`D_s`$ the common momentum of the two fiber-critical points gives

```math
\partial_s D_s=-S_q(q-s,u)=-p\le t.
```

Consequently there is an isotopy $`\Phi_s`$ of $`X`$, starting at the identity and fixing $`N_R`$, such that

```math
D_s(\Phi_s x)\le \delta+(t+\delta)s
\quad\text{if }D_0(x)\le\delta.
```

Here are details for the noncompact domain. Choose a smooth cutoff $`\chi`$ of $`D_s`$ supported in $`(-1,t+2\delta+1)`$ and equal to one on $`[0,t+2\delta]`$, and a smooth cutoff $`\eta`$ of $`\partial_s D_s`$ equal to zero below $`t+\delta/4`$ and one above $`t+\delta/2`$. Both take values in $`[0,1]`$. Use the field

```math
Y_s=-C\chi(D_s)\eta(\partial_sD_s)\nabla D_s
```

in the space variables. It grows at most linearly, so its flow exists on the whole interval. For large $`R`$ it vanishes on $`N_R`$. Where $`\partial_sD_s\ge t+\delta/2`$ the gradient norm is bounded away from zero by the critical-point observation, compactness on bounded sets and growth at infinity. Since $`\partial_s D_s`$ is bounded, a sufficiently large $`C`$ makes the total derivative at the moving boundary at most $`t+\delta/2`$ in all cases. This is strictly less than the boundary speed, proving the comparison.

Sweep $`z`$ along $`(s,x)\mapsto(s,\Phi_s x)`$. After identifying the endpoints, the relative boundary is $`z+\Phi_1 z`$ at the seam. These two cycles lie in $`\{D_0\le t+2\delta\}`$ because $`D_1=D_0`$. They are homologous there relative to $`N_R`$ by the retraction and the isotopy. Close the sweep by a bounding chain in that sublevel at the seam.

The resulting relative cycle represents the generator. Indeed, the homotopy using $`\Phi_{as}`$ for $`0\le a\le1`$ compares the sweep with the product of the interval and $`z`$. Apart from the relative boundary it adds a chain at the seam from the endpoint $`s=1`$. After closing the sweep the discrepancy with the circle times $`z`$ is therefore homologous to a relative $`(k+2)`$-cycle at the seam, which vanishes in homology by $`H_{k+2}(X,N_R)=0`$. The product is the generator by Künneth. This proves the stated height bound without requiring periodicity of the transport.

## What the cycle detects

Change base coordinates to $`(x,y)=(q-s,q)`$, an automorphism of the two-torus. Now $`D=S(x,u)+(-S(y,v))`$. Suppose $`c_+(S)+c_+(-S)>t+2\delta`$. Choose

```math
a<c_+(S),\qquad b<c_+(-S),\qquad a+b>t+2\delta.
```

Write $`E=\mathbb T\times\mathbb R^k`$, $`A=\{S<a\}`$ and $`B=\{-S<b\}`$. Choose $`m`$ large so $`N_1=\{Q\le -m\}\subset A`$ and $`N_2=\{-Q\le -m\}\subset B`$, with the base coordinate understood. These are deep sublevels of the two individual functions. By definition of the selectors, the top Thom classes in $`H^*(E,N_i)`$ vanish on $`(A,N_1)`$ and $`(B,N_2)`$ respectively. Equivalently one can first restrict to closed sublevels slightly above $`a,b`$ but still below the selectors.

The exact sequences of triples lift the classes to $`H^*(E,A)`$ and $`H^*(E,B)`$. Their external product is relative to the open union

```math
W=(A\times E)\cup(E\times B).
```

This contains $`\{D\le t+2\delta\}`$. For $`R>2m`$ it also contains the deep set $`\mathbb T_s\times N_R`$, which already lies in $`(N_1\times E)\cup(E\times N_2)`$.

The image of this product in $`H^{k+2}(\mathbb T_s\times X,\mathbb T_s\times N_R)`$ is nonzero. To check it, take each base circle times a large disk in the negative eigenspace of the corresponding quadratic form $`Q`$ or $`-Q`$, with the complementary coordinates zero. Choose each nonempty boundary sphere at quadratic value $`-2R`$. The product of these two relative cycles has boundary in the deep set, since the other disk contributes a nonpositive value. Its pairing with the product class is one by the individual Thom pairings. An index-zero factor simply uses a point.

But the product comes from cohomology relative to $`W`$, so its pairing with the generator just built inside $`W`$ must be zero. This contradicts the one-dimensional top group. Since $`\delta`$ was arbitrary, the claim follows.

## Sharpness

Choose a nonnegative smooth unit-integral bump $`\rho`$ supported inside an arc of length $`\epsilon<1`$ on the unit circle. Let $`f'=t(\rho-1)`$. The mean of the right hand side is zero, so $`f`$ is periodic. Its differential has graph above or on $`p=-t`$, and on the complementary arc the function drops by $`t(1-\epsilon)`$. The graph has spectral distance $`\max f-\min f`$ from $`O`$, which proves sharpness by taking $`\epsilon`$ to zero.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
