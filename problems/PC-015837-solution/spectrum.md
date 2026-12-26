# An infinite-time calculation with an independent integer verifier

The claim concerns the standard centered grid and the centered, periodized $`b=0.9`$ packet, with the ideal real parameters $`k=28/100`$ or $`29/100`$. Write $`P`$ for the projector onto the exterior and $`Q=I-P`$. The [certificate summaries](cert2.dat) have one row per validated case. The code reconstructs the witnesses from scratch. Only the final outward bounds need be saved. A different eigensolver may supply different witnesses and bounds.

## Two meanings of long time

Let $`H`$ multiply by $`\exp(-i\pi NV)`$, let $`T`$ be the free step, and put

```math
S=HTH=H^\dagger U H,\qquad \chi=H^\dagger\psi_0 .
```

Since $`H`$ commutes with $`P`$, both experiments can use $`S,\chi`$. Simultaneous spatial inversion commutes with $`S`$ and $`Q`$ on this grid. The packet is even, including the chirp. We need only the even subspace of dimension $`m=N^2/2+2`$ (four singleton orbits). If $`S`$ has simple spectrum there and $`v_j`$ is an orthonormal eigenbasis, then

```math
A_\infty=\lim_{T_0\to\infty}\frac1{T_0}\sum_{t=1}^{T_0}\|P S^t\chi\|^2
 =\sum_j w_j d_j,\qquad w_j=|\langle v_j,\chi\rangle|^2,\quad d_j=\|P v_j\|^2.
```

This follows by summing the nonconstant geometric progressions. It does not require nondegenerate phase **differences**.

Moreover, if every $`d_j>0`$, then $`(QS)^t`$ tends to zero on this sector. A unit-modulus eigenvalue of this contraction would force $`PSv=0`$ by equality of norms, hence $`Sv`$ would be proportional to $`v`$ with $`Pv=0`$. Simplicity and positivity of all the $`d_j`$ exclude this. In finite dimension a spectral radius below one suffices even for nonnormal matrices. This proves eventual detection with probability one for **every even initial state** at these parameters. No quantitative spectral gap of the open evolution, or uniform detection time as $`N`$ grows, is inferred.

## Getting candidates

In one coordinate let

```math
J_{jl}=N^{-1/2}\exp(i\pi(j-l)^2/N).
```

Then $`T=J\otimes\overline J`$. Indeed completing the square in the discrete free kernel produces the displayed chirps and two conjugate Gauss factors. A single sum $`\sum_{\ell\bmod N}\exp(-i\pi\ell^2/N)`$ has squared magnitude $`N`$, seen by differencing the two indices and doing the sum of roots of unity. The evenness of $`N`$ makes the chirps periodic. Thus the phases cancel in two dimensions. This also holds with the spatial grid offsets, since both endpoints have the same offset.

Take one representative $`a`$ from each inversion orbit and put $`r_a`$ equal to the square root of its orbit size. In the normalized orbit basis the matrix is

```math
S^{(+)}_{ab}=\frac{r_a r_b}{2}H_a H_b (T_{ab}+T_{a,-b}).
```

This complex symmetric unitary has commuting real symmetric real and imaginary parts. [spectrum.py](spectrum.py) diagonalizes a real combination, resolves close projected eigenvalues with the other combination, then applies a Jacobi correction using the complex separations. These steps only propose vectors. Even an unreliable diagonalization cannot pass by relying on its own internal accuracy estimate.

## Validation

[certify.py](certify.py) and [verify.cpp](verify.cpp) specify the complete test. The only transcendental inputs to the test are enclosed with 160-bit Arb arithmetic. Let $`D=2^{56}`$. A coordinate pair of integers denotes a complex number divided by $`D`$. For each component of each $`J,H`$ entry, Arb checks an absolute rounding error smaller than $`1/D`$. The same rounding check is made for the unnormalized packet, multiplied by the conjugate half kick, with images $`-2,\ldots,2`$ along each axis.

For this last step, the modulus of each unsummed image is bounded by $`\exp(-10(x^2+y^2))`$ at $`N\ge42`$, since $`\pi N b^2/10>10`$. In one direction the omitted sum is at most $`2e^{-62.5}/(1-e^{-60})`$, and the full envelope sum is below 2. By a union bound over directions the omitted modulus is below $`10^{-25}`$. Thus for the resulting unnormalized vector $`G`$, recorded as integers, the total Euclidean error of $`G/D`$ is at most $`2N/D`$. On normalization the error is at most $`4N/\|G\|_2`$ by the triangle inequality.

For each proposed real vector $`x`$, stored on the full grid in units of $`1/D`$, the verifier checks inversion symmetry and $`1/2\le\|x\|^2\le 2`$. Let $`a_j=x/\|x\|`$. Each complex candidate eigenvalue $`z_j`$ is used as an **exact** dyadic center, with no accuracy assumption. Products accumulated in 128-bit signed integers give
* $`v=D^2\|x\|^2`$, $`d=D^2\|Px\|^2`$ and $`a+ib=D\langle x,G\rangle`$,
* $`r`$, the sum of squares of the integer-coordinate differences between the computed $`Sx`$ and $`z_j x`$.

In computing $`Sx`$, apply the rounded half kick, the two one-dimensional transforms and the rounded half kick in order. Each dot product is accumulated exactly and rounded once per component, as is $`z_j x`$. The transposes in the kernel just reorder coordinates. Multiplicands have signed components bounded by $`2D`$, checked on input and after each stage. Even $`8ND^2`$ is below the signed 128-bit maximum, with room for rounding, and the longer sums have overflow checks.

The exact normalized residual obeys

```math
\|(S-z_j)a_j\|\le R_j=\sqrt{r/v}+20N/D.
```

Indeed each exact factor is unitary and its rounded matrix differs in operator norm by at most $`2N/D`$ (use the Frobenius norm in one dimension and the supremum for diagonal factors). Each output rounding costs at most $`N/D`$ in norm. Writing $`u=N/D`$, the total added normalized error, including the eigenvalue product, is bounded by

```math
(1+2u)^4-1+\sqrt{2}u\left(1+\sum_{i=0}^3(1+2u)^i\right)<20u
```

for the full tested range. No roundoff estimate for FFT, BLAS or LAPACK enters this inequality.

Let $`g_j`$ be a lower bound on the distance from $`z_j`$ to any other center. The test takes the minimum of a grid cell width and all $`\ell^\infty`$ distances to points in the same or adjacent cells, using exact integer arithmetic. Other points are at least one cell width away. Put $`R=\max R_j`$. The test checks $`\min g_j>2R`$. By the spectral theorem each disk contains an eigenvalue on the even sector. There are $`m`$ disjoint disks and only $`m`$ dimensions. This proves simplicity and a bijection. Expanding $`a_j`$ in the exact eigenbasis then gives

```math
\sin\angle(a_j,v_j)\le \delta_j=R_j/(g_j-R).
```

Up to phase the vector displacement is at most $`2\delta_j`$, and a projector expectation changes by at most $`\delta_j`$ (the trace distance of the pure states).

Set $`\tilde d=d/v`$, $`\tilde w=(a^2+b^2)/(v\|G\|^2)`$ separately for each row. The check requires $`\sqrt{\tilde d}>2\delta_j`$ and uses

```math
d_j\ge(\sqrt{\tilde d}-2\delta_j)^2,\quad
 |w_j-\tilde w|\le e_j=2\sqrt{\tilde w}L_j+L_j^2,\quad
 L_j=2\delta_j+4N/\|G\|.
```

This gives an enclosure of $`A_\infty`$ around $`\sum\tilde d\tilde w`$ with radius

```math
\sum_j\left(\tilde w\delta_j+(\tilde d+\delta_j)e_j\right).
```

All these evaluations use balls, with outward endpoint rounding. The largest $`w_j`$ is also isolated from all other weights by disjoint bounds to identify which mode carries the most initial probability. A floating sort only proposes its index.

## Reading a row

After $`N,1000k,m`$, a column's numerical suffix gives the number of decimal places. For example, `lo10` is a lower bound divided into units of $`10^{-10}`$. In order, the columns give a lower bound on minimum center separation, an upper bound on maximum residual, an upper bound on the worst sine error, a lower bound on minimum exterior mass over all eigenvectors, both endpoints for $`A_\infty`$, both endpoints for the dominant weight, then both endpoints for that mode's exterior mass.

The enclosures are computer-assisted results, conditional on correct execution of the supplied integer kernel, the interpreter and the ball arithmetic implementation. They concern exact real map parameters in these finite dimensions. The Monte Carlo and larger-grid time series in the main text have their own separate uncertainties.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
