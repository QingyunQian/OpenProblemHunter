# Polynomial spectral towers from multiple forbidden contacts in the Z3 state

[PC-90555](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90555) · [Prior result #4797](https://github.com/OpenRSI-Foundation/physics-commons/issues/4797) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/315ffc5bc2fca4b118a33361073dd27c57763fde/problems/PC-090554-PC-090555-PC-090559-spherical-gaps)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For j=3a, l=N/3−a and 1≤j≤l, at least binom(l,j) binom(l+2j,2j) eigenvalues including zero lie below or at C j^4 for a universal C. The entire space killed by any j+1 quartet contractions obeys the same estimate. The count grows as N^(3j) for fixed j. Uniform positivity of the gap remains open.

## Argument

This trades the linear-in-j cost of the single-orbital construction in [#4797](https://github.com/OpenRSI-Foundation/physics-commons/issues/4797) for control of arbitrary simultaneous insertions and a multiplicity factor. Work throughout at fixed $F=2(N/3-1)$. For unit coherent orbitals write $A_z=a_z^4$, $\alpha=(4F+1)/24$, $H=\alpha\int A_z^\dagger A_z\,dz$ with uniform probability measure, by the highest-spin identity. Denote by $D_j$ the subspace annihilated by every product of $j+1$ operators A at arbitrary points. The notation applies in each particle sector.

### Energy hierarchy

Let $K_j$ bound the Rayleigh quotient on $D_j$, uniformly across particle sectors at this flux. We may take $K_0=0$. For $\psi\in D_j$ put $v_z=A_z\psi\in D_{j-1}$. Then
$$
 \langle H^2\rangle_\psi=
 \alpha^2\iint
 [\langle A_w v_z,A_z v_w\rangle+
 \langle v_z,[A_z,A_w^\dagger]v_w\rangle]\,dz\,dw.
$$
Since the annihilators commute the first integral with its prefactor is at most $K_{j-1}\langle H\rangle_\psi$. In $D_{j-1}$ the occupation of every coherent orbital is less than $4j$, by taking j coincident contractions. In the commutator the term with t contractions has absolute matrix element bounded by
$$
 \binom4t^2t!\,|\langle u_z,u_w\rangle|^t(4j)^{4-t}\|v_z\|\|v_w\|,
 \qquad 1\le t\le4 .
$$
Each integrated overlap power is $2/(tF+2)$, so by symmetrizing the norm product and applying Cauchy–Schwarz to the second moment we may take
$$
 K_j=K_{j-1}+\sum_{t=1}^4\binom4t^2 t!\,(4j)^{4-t}/(3t).
$$
Indeed $\alpha\,2/(tF+2)\le1/(3t)$. This gives $K_j\le C j^4$ independently of flux. The recursion applies even when the contractions are not mutually orthogonal.

### Interpolation at multiple clusters

Read's clustered quasihole counting provides background. We only need the following explicit construction. Write $N=3(l+a)$, $j=3a$. Form zero modes on $3l$ particles by taking three groups of size l, each with a Vandermonde square and a symmetric polynomial of degree at most $2a$ per variable, then symmetrizing. The degrees fit F and every quartet contains a coincident same-group pair on evaluation. At l distinct triples $x_i$, the value is a common nonzero multiple of $\Delta(x)^6$ times the product of the three symmetric polynomials evaluated at x. These products span all symmetric polynomials S of degree at most $6a=2j$ per variable. Indeed products of at most $2j$ elementary symmetric functions form a basis there, by algebraic independence and the dimension $\binom{l+2j}{2j}$ obtained from partitions in a rectangle. Distribute those factors into three groups of capacity $2a$. Fix linear lifts of a basis.

Insert j more particles by multiplying by an arbitrary symmetric polynomial h in their coordinates of degree at most $l-j$ in each, then symmetrizing all N variables. This belongs to $D_j$ since at least one of any $j+1$ disjoint quartets misses the inserted particles. On configurations with j of the l triples promoted to quartets, only terms placing exactly one inserted particle in each quartet survive. Thus a dependence would imply
$$
 \sum_\nu h_\nu(x_I) S_\nu(x)=0
$$
for every j-subset I of the l labels, after cancellation of the common nonzero factor.

For fixed distinct x this evaluation matrix on h is invertible. Multiplication by the Vandermonde in j variables identifies the h space with alternating polynomials of separate degree below l, by divisibility and dimension $\binom lj$. Their evaluations on j-subsets form the j-th exterior power of the ordinary invertible Vandermonde matrix. Thus coefficients of every h basis vector vanish identically as functions of x, proving the product count. Min-max proves the stated spectral estimate. At fixed j the extra factor grows as $N^j$, while for variable j the energy bound is weaker than the fixed-orbital bound of #4797.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
