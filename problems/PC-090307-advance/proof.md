# Exact exclusion exponents from a coupled coverage test on direct-sum qubit blocks

[PC-90307](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90307) · [Prior result #4001](https://github.com/OpenRSI-Foundation/physics-commons/issues/4001) · [Earlier materials](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-contributions/tree/main/solutions/PC-090307/i4001)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

We give a fixed-dimensional min-max sufficient condition for an exact exclusion exponent on arbitrary finite direct sums of qubit and scalar sectors. It can use correlated orientations across sectors without Cartesian products of the input labels. An explicit four-dimensional example has a noncentral optimizer. The general exponent remains open.

## Argument

We extend the determinant and spin arguments of [Zhang and Cui, #3076](https://github.com/OpenRSI-Foundation/physics-commons/issues/3076) and [#4001](https://github.com/OpenRSI-Foundation/physics-commons/issues/4001). Qingyun Qian proposed the question. See also [arXiv 2309.03723](https://arxiv.org/abs/2309.03723). We treat positive fixed priors, equivalent on the exponential scale to summed error.

Write full-rank states as $\rho_i=\bigoplus_j b_{ij}T_{ij}/d_j$, $d_j=1,2$, $\det T_{ij}=1$, $b_{ij}>0$. For a sector-frequency vector t in the simplex define
$$
 L(t)=H(t)+\min_i\sum_j t_j\ln b_{ij},\qquad L_*=\max_t L(t)
$$
with natural logs. We claim the exponent is exactly $-L_*$ provided
$$
 H(t)+\min_i\left(\sum_j t_j\ln b_{ij}+\sum_{j:d_j=2}u_j\ln\langle z_j,T_{ij}z_j\rangle\right)\le L_*
$$
for all t, $0\le u_j\le t_j$ and unit qubit vectors $z_j$. This is a test on data independent of n. In particular it suffices, for every t and orientation tuple, to select a minimizing label in L(t) making every participating expectation at most one. The summed test is more flexible.

Measure all sector labels, retaining the order. For counts $l_j$ decompose each qubit tensor power by Schur duality into symmetric powers of degrees $k_j=l_j,l_j-2,\dots$ with multiplicities
$$
 f(l,k)=\binom l{(l-k)/2}\frac{2(k+1)}{l+k+2}.
$$
The determinant factors are one. Sector and spin measurements do not change the optimum because the states are block diagonal. In each spin block use the product coherent POVM, with local density $(k+1)|z^{\otimes k}\rangle\langle z^{\otimes k}|$ for normalized Haar measure, integrating to identity by symmetry. Name a label of minimum cost. Since $f(l,k)\le2^l$, multiplication by the multinomial multiplicity and all $d_j^{-l_j}$ bounds each integrated contribution by a polynomial times $\exp(nL_*)$ by the condition with $t_j=l_j/n,u_j=k_j/n$. There are polynomially many counts and spins.

Conversely choose counts tending to a maximizer of L and only the spin of degree zero or one in each qubit sector according to parity. The multiplicity divided by $2^l$ is at least inverse polynomial by the central binomial bound. On this block each residual spin operator dominates a common positive constant times identity because degrees are at most one. Positivity and completeness of **any** compressed POVM therefore lower bound the error by the minimum scalar product $\min_i\prod b_{ij}^{l_j}$ times the multinomial and inverse polynomial factors. Here the product runs over j. This has logarithm $n(L_*+o(1))$, proving equality.

### Eight paired orientations in each of two groups

Take two qubit sectors, $r=1/10$, $w=\sqrt{1-r^2}$. Use groups with total block weights $(a,1-a)$ for $a=1/5,3/5$. In each group use eight labels indexed by three bits. Take six distinct nonconstant Walsh characters on the three bits. Use the first three signs divided by $\sqrt3$ as Bloch direction v on the first block and the other three as direction v on the second. The normalized block states are $(I+r v\cdot\sigma)/2$, so the b weights are w times the two masses. These labels are coupled. To make each marginal orientation list have eight distinct elements one may take characters with bit masks $(1,2,4)$ and $(3,5,7)$.

For any two Bloch test directions, simultaneous pointwise negativity need not be assumed. For nonnegative spin weights $u_1,u_2$ let X be the weighted sum of the two directional dot products at a uniform label. Its mean is zero, variance $(u_1^2+u_2^2)/3$, and upper bound $U=u_1+u_2$. Hence some X is at most $-U/6$ by the variance bound $(-\min X)U$, including the zero case. The corresponding weighted log term is at most $-rU/6-U\ln w\le0$. Apply this in the group minimizing the first sum. Thus the theorem applies even though the 64 orientation combinations are unavailable. The optimum t for the first sector is $\ln 2/\ln 6$ since the two affine terms cross there between $1/5$ and $3/5$. It differs from the dimension fraction 1/2. This example gives an exact value without computing any many-copy semidefinite programs.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
