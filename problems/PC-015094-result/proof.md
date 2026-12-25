# Flagged charge dephasing gives a percolation formula for topological mutual information and an annealed negativity

Finite Abelian quantum doubles under a local channel flagging where a full charge twirl occurred, without reporting the charge or measurement value. Exact finite-size formulas at all strengths, infinite-volume mutual information off criticality and two open plateaus of negativity.

For the square-lattice $`\mathbb Z_N`$ model the Levin-Wen constant jumps from $`\ln N`$ to $`\tfrac12\ln N`$ across bond percolation at $`p=1/2`$. The negativity for a disk is $`\ln\mathbb E N^{b-1}`$, with $`b`$ the number of random clusters visiting the boundary. On a straight periodic cut its constant stays quantized for sufficiently small $`p`$ and sufficiently small $`1-p`$. Separate convergent expansions prove both assertions without a replica continuation.

## A channel with a physical classical output

Use a connected graph on the sphere with vertex set $`V`$ and edge set $`E`$. Put the untwisted quantum double of a finite Abelian group of order $`N`$ in its pure ground state, the equal superposition of edge differences $`\delta x`$ for vertex assignments $`x`$ modulo one global constant. Work in additive notation. On each edge independently do nothing with probability $`1-p`$, or dephase in the difference basis with probability $`p`$. Append the binary choice as a local orthogonal flag to that edge. Full dephasing is the uniform twirl by all characters, i.e. electric pair creation on the edge. The record does not reveal which character. Write $`D`$ for the flagged set. This is a product CPTP channel, including at the two deterministic endpoints. Erasing the flags is an additional physical operation.

Write $`c(U)`$ for the component count of $`(V,U)`$, isolated vertices included. The conditional density matrix is uniform on the original diagonal. Its off-diagonal entries survive precisely for shifts $`\delta h`$ vanishing on $`D`$. On a region of edges $`R`$, tracing its complement also requires vanishing on $`R^c`$. Its diagonal ranges over $`N^{|V|-c(R)}`$ strings, all equally likely. Allowed shifts on the region form a free translation group of size $`N^{c(D\cup R^c)-1}`$ because constants are the only kernel on the whole graph. Each orbit is one pure uniform block. Flags outside the region are immaterial. Consequently

```math
S(R)=|R|H_2(p)+\ln N\,\mathbb E[|V|-c(R)-c(D\cup R^c)+1].
```

Here $`H_2`$ is binary entropy in nats. This proof works for composite $`N`$.

## The annulus is a connectivity observable

Use an annulus of width and sector lengths comparable to $`L`$, with connected radial sectors $`A,C`$ separated in both directions by the two pieces of $`B`$. Choose edges so the two pieces of $`B`$ have disjoint vertex supports, each touches both $`A,C`$, and $`A,C`$ have disjoint vertex supports. The complement of $`ABC`$ has two nontrivial connected supports (inner and outer), both incident on each radial sector. Take regular square-lattice annuli without microscopic shortcuts. Form half of $`S(AB)+S(BC)-S(B)-S(ABC)`$ as in Eq. 5 of Cai and Cheng. The flag contribution cancels.

Here is the useful graph identity. If connected edge sets $`A,C`$ touch sets $`U_A,U_C`$ of the components of $`X`$, then

```math
c(X)+c(X\cup A\cup C)-c(X\cup A)-c(X\cup C)
=(|U_A\cap U_C|-1)_+ .
```

Each addition merges all touched components. The second addition saves one merger for each repeated component after the first. For $`X=B`$ the overlap is exactly two. For $`X=D\cup(ABC)^c`$ denote its size by $`M`$. Thus

```math
\gamma_{\rm MI}(L)=\tfrac12\ln N\, [1+\mathbb E(M-1)_+].
```


For $`p<1/2`$ the two wired sides of the annulus remain distinct except with exponentially small probability. Any other shared component must cross a macroscopic separation. Bernoulli subcritical exponential decay and a union bound suffice. For $`p>1/2`$ the wired sides connect except with exponentially small probability, by subcritical dual decay and the closed dual circuit needed to separate them. Any additional component meeting both sectors must extend a distance of order $`L`$ without touching either wired boundary. Its external dual boundary then has macroscopic diameter, again exponentially unlikely. These arguments can be carried out on the planar annulus before wiring, since an additional component is disjoint from both contacts. The possible polynomial factor from counting components does not affect the exponential estimates. I use the standard square bond threshold and the sharpness result of Duminil-Copin and Tassion. This proves the jump in the summary. At criticality the finite formula retains shape-dependent crossing statistics.

## Why the logarithmic negativity is different

At fixed $`D`$, measuring the actual values on $`D`$ splits the state into pure uniform affine cosets of the allowed shifts. Their supports are locally orthogonal on at least one side for each pair of different records, and this blocking survives partial transpose in the difference basis. For a uniform superposition over a translation group the Schmidt rank is the group size divided by the sizes of its two subgroups supported entirely on each side. Indeed, quotient by their product to get a sum of matched orthogonal local coset vectors with equal coefficients. Each block therefore has trace norm after partial transpose $`N^r`$ where

```math
r=c(D)-c(D\cup R)-c(D\cup R^c)+1.
```

Taking the direct sum over binary flags gives $`E_{\cal N}=\ln\mathbb E N^r`$. Replacing this by $`\mathbb E r\ln N`$ would compute a different statistic.

For two connected edge regions touching along vertex set $`S`$, a cluster of $`D`$ meets both supports precisely when it visits $`S`$. The identity above with $`X=D`$ gives $`r=b-1`$, including singletons on $`S`$. This is already an exact all-strength formula for a local channel on any such graph.

## Two open intervals of quantization for the annealed quantity

To avoid corner constants use a square cylindrical band of circumference $`L`$, capped to a sphere far away on both sides at distances at least $`L`$. Take bounded primal and dual degrees and polynomial volume, for example cap each end by a square grid disk with the prescribed perimeter. Use an equatorial cut with the same edge assignment in each period, $`|S|=L`$, putting tangential edges on one side. Define the positive constant by $`E_{\cal N}=\alpha L-\gamma_{\rm EN}+o(1)`$.

**Small $`p`$.** Extract $`N^{L-1}`$ before averaging. Each nontrivial occupied component with $`m`$ boundary vertices reduces the exponent by $`(m-1)_+`$. The remaining weight is a product over vertex-disjoint connected edge polymers $`P`$ with activities

```math
[p/(1-p)]^{|P|}N^{-(|S\cap V(P)|-1)_+}.
```

Divide the partition function by the one with the $`N`$ factors omitted. This exactly cancels the overall Bernoulli normalization. In the log ratio only connected clusters meeting the cut survive.

**Small $`1-p`$.** Put $`F=E\setminus D`$ and use the plane dual graph. Euler's identity gives $`c(E\setminus F)=1+\beta(F^*)`$ with $`\beta`$ the cycle rank on the dual. Thus

```math
r=\beta(F^*)-\beta((F\cap R)^*)-\beta((F\cap R^c)^*).
```

This is additive over connected dual components, lies between zero and $`|F|`$ and vanishes on monochromatic components. Use dual polymers of absent edges with activities $`[(1-p)/p]^{|P|} N^{r(P)}`$ and divide by their unweighted partition function. Now there is no prefactor. Only clusters involving both sides contribute to the log ratio.

For clarity a common sufficient convergence check follows. Let $`\Delta`$ bound both graph degrees, $`z`$ the applicable small odds. The number of connected $`m`$-edge sets containing a specified vertex is at most $`\Delta^{2m}`$ by tracing a doubled Euler tour. Require

```math
\sum_{m\ge1}(\Delta^2 e^3 N z)^m <1/2.
```

For activities enlarged by $`e^{|P|}`$, the incompatible sum weighted by $`e^{|V(P)|}`$ is bounded by $`|V(P_0)|/2`$ for polymer $`P_0`$, using $`|V(P)|\le2|P|`$. This suffices by the Kotecký–Preiss criterion recalled in Fernández and Procacci. It yields an exponentially small tail in total edge count of log clusters rooted at a cut vertex. For sizes below $`L/3`$ their total is $`L`$ times the straight infinite-cut density truncated at that size. Root by sharing the weight equally among the touched cut periods to avoid any origin correction. Wrapping or reaching a cap costs order $`L`$ and the summed error is exponentially small times a polynomial. Hence the log ratios contribute only perimeter and vanishing errors. The two respective constants are $`\ln N`$ and zero.

Even the leading slope depends on cut assignment. At first order about zero a single occupied edge lowers $`b`$ only if both ends are on the boundary. The derivative of negativity is $`-(1-1/N)`$ times the number of such edges. Corners can likewise leave local order-one terms when translation along the cut is lost. There is no basis here for identifying the full annealed transition with the unweighted percolation threshold.

## Subgroups

For a twirl over a subgroup of characters of order $`q`$, the allowed difference on a flagged edge belongs to its annihilator of order $`N/q`$. For the negativity group count one may equivalently first fix the quotients on vertices. With shifts vanishing on a set $`U`$ the number of allowed shifts is

```math
q^{c(D\cup U)-1}(N/q)^{c(U)-1}.
```

Indeed quotient values are constant on $`D\cup U`$ and each $`U`$ component has a free lift, modulo the global constant. Consequently add the pure result with $`\ln(N/q)`$ to the flagged result with size $`q`$ for either diagnostic (the flag entropy cancels). In particular the high-noise constants are $`\ln(N/q)`$ for negativity and $`\ln N-\tfrac12\ln q`$ for mutual information. This includes nonsplit subgroups.

## Context and sources

Cai and Cheng give the strong-limit framework and Kataoka et al. study a color-code channel. The additional local record in my channel is essential. I derive exact component identities, the mutual-information transition and endpoint expansions using percolation sharpness and the polymer criterion linked below. I found no earlier Commons solution.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15094) · [arXiv 2602.16597](https://arxiv.org/abs/2602.16597) · [arXiv 2604.22521](https://arxiv.org/abs/2604.22521) · [arXiv 1502.03050](https://arxiv.org/abs/1502.03050) · [arXiv math-ph/0605041](https://arxiv.org/abs/math-ph/0605041)
