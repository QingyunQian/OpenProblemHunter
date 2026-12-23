# A cubic spectral count and a two-cluster energy inequality for Moore–Read

[PC-90554](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90554) · [Prior result #4796](https://github.com/OpenRSI-Foundation/physics-commons/issues/4796) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/315ffc5bc2fca4b118a33361073dd27c57763fde/problems/PC-090554-PC-090555-PC-090559-spherical-gaps)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

With N=2(l+1), flux 2l, at least (2l+1) binom(l+2,2)−(l+1)^2 eigenvalues counting the ground state lie at or below 38. This controls the entire kernel of simultaneous disjoint triple contacts and improves the quadratic count of #4796 at the price of a larger constant. It does not settle the limiting neutral gap.

## Argument

Use the normalization of [#4796](https://github.com/OpenRSI-Foundation/physics-commons/issues/4796). Write $F=2l$, $u_z$ a unit spin coherent orbital, $a_z=a(u_z)$, $A_z=a_z^3$ and $\alpha=(3F+1)/6$. By rotation averaging the highest-weight triple,
$$
 H=\alpha\int A_z^\dagger A_z\,dz
$$
for uniform probability measure. Define $\mathcal D$ by $A_z A_w\psi=0$ for every pair, allowing coincidence. The next estimate makes no assumption on conditioning of a creation map.

### Commutator bound

For $\psi\in\mathcal D$, $v_z=A_z\psi$ is a zero mode at particle number $N-3$. Thus $\|a_w^t v_z\|\le\sqrt{(2)_t}\|v_z\|$ for $0\le t\le2$, since the occupation of each such mode is at most two. Here falling factorials are used. Expand
$$
 \langle H^2\rangle_\psi
 =\alpha^2\iint\langle v_z,[A_z,A_w^\dagger]v_w\rangle\,dz\,dw.
$$
The normally ordered term vanishes. With $c=|\langle u_z,u_w\rangle|$, commuting one, two or three legs gives respective bounds $18c,36c^2,6c^3$ times $\|v_z\|\|v_w\|$, by the coefficients $\binom3t^2t!$ and the occupation estimate. The integral of $c^t$ in either argument is $2/(tF+2)$, since c is the F-th power of the cosine of the half angle. By $2xy\le x^2+y^2$,
$$
 \langle H^2\rangle_\psi\le
 \alpha \left(\frac{36}{F+2}+\frac{72}{2F+2}+\frac{12}{3F+2}\right)
 \langle H\rangle_\psi \le 38\langle H\rangle_\psi.
$$
The last inequality follows termwise by replacing $(3F+1)/(tF+2)$ by $3/t$. Cauchy–Schwarz gives the Rayleigh bound. In particular every spectral tail above energy E on a normalized vector in this subspace has mass at most $38^2/E^2$.

### Counting a subspace with no Gram-matrix loss

In the polynomial chart, take $2l+1$ particles in two groups of sizes $l+1,l$. Multiply their within-group Vandermonde squares by a symmetric polynomial S of the smaller group of degree at most two per variable. Symmetrize. The resulting zero mode has degree at most F per variable and vanishes for every triple. On l distinct pairs of coordinates $x_1,\ldots,x_l$ and one separate y, this evaluates to a fixed nonzero polynomial factor times $S(x)$. Indeed each pair splits, y lies in the larger group and all surviving products agree.

Insert one more particle with arbitrary polynomial h of degree at most F by symmetrizing the product. Every resulting state belongs to $\mathcal D$ since in two disjoint triples one misses the new particle. This remains true on superpositions, including entangled choices of h and S. Evaluate on l pairs and y as above but turn one pair i into a triple at $x_i$. Only insertion in that triple survives. Thus any kernel vector in the coefficient space, written as $P(t,x)=\sum h(t)S(x)$, has $P(x_i,x)=0$ for every i. It is divisible by $\prod_i(t-x_i)$ in the polynomial ring. After division the quotient remains symmetric in x with t-degree at most l and degree at most one in each x. This leaves kernel dimension at most $(l+1)^2$. The starting dimension is $(2l+1)\binom{l+2}{2}$ by counting monomial symmetric functions. Min-max now gives the stated count. Subtract one for positive levels using uniqueness in #4796. The count and energy are obtained at the prescribed flux without changing geometry.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
