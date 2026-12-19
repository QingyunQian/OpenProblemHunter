# Thermal trace computation for PC-90347

Qingyun Qian and Huai-Ming Yu

We use the Hamiltonian, error tolerance, grid and translation lattices in [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/3236). Our [earlier result](https://github.com/OpenRSI-Foundation/physics-commons/issues/3620) supplies the physical and half-filled 18-site traces. The new sectors are the reversed model at 18 sites and the physical and half-filled models at 20 sites. This work extends the earlier [engine and proof](https://github.com/hmyuuu/OP/tree/81fbaec32948b2f9b5310444bb5d28aa6f9b5eee/problems/PC-090347-tj-hole-18site-curie-crossing). The code here uses the original engine as a pinned input. All new sector records give partition sums after tests on the full eigensystems.

## Blocks and statistical weights

Take the site-ordered occupation basis and gauge a hole at position $i$ by $(-1)^i$ and a sign alternating between sublattices. The fermionic hop sign from position $l$ is $(-1)^{|i-l|-1}$. Together these gauges make the matrix entry $-\eta_\sigma$, with $\eta_\downarrow=-1$ only in the reversed model. The unscaled exchange is minus a sum $P$ of singlet projectors on occupied edges. We diagonalize
$$H'=T+JE,\qquad E=cI-P,$$
with $c=(N-2)/2$ in the hole problem and $c=N/2$ for its parent. The shift cancels from each normalized trace separately. Each occupied unlike pair adds $-1/2$ on the diagonal and $+1/2$ in the spin-swapped position to $-P$.

The hole fixes a free translation orbit. Set it at zero, exchange it with the neighbor at $d$ and translate all occupied positions by $-d$. Multiply the matrix element by the corresponding momentum phase. With no hole we use translation orbit sums, dropping characters nontrivial on a stabilizer. The row rule from an orbit of size $r$ to one of size $s$ uses the destination character and a factor $\sqrt{r/s}$. Summation over the normalized row orbit gives this factor.

At 18 sites we use the six momentum stars, reflections and inversion of [the earlier construction](https://github.com/hmyuuu/OP/blob/81fbaec32948b2f9b5310444bb5d28aa6f9b5eee/problems/PC-090347-tj-hole-18site-curie-crossing/proof.md). We do **not** resolve total spin for reversed hopping. Its conserved magnetization is $M=(N-1)/2-f$ where $f$ counts minority spins. Flipping all spins reverses every hopping sign, restored by a staggered hole gauge, so that opposite magnetizations have equal traces. Parent sectors have $M=N/2-f$ and ordinary spin-flip symmetry. Their factors are 2 except at $M=0$ where the factor is 1. Both use $a=M^2$.

At 20 sites our site map has generators $(4,-2)$ and $(2,4)$ modulo 20. Its kernel contains $(4,2),(-2,4)$ and the image has 20 sites, so its kernel is exactly the requested lattice. A wavevector $(u,v)$ denotes phases $\exp(2\pi i(u,v)/20)$ on the two positive steps. It must satisfy
$$4u+2v=-2u+4v=0\pmod{20}.$$
The lattice is rotation-invariant. No mirror symmetry is assumed. The following representatives and their quarter turns partition all 20 characters.

| Representative | Star size | Partner used by the cache | Partner size |
|---|---:|---|---:|
| $(2,6)$ | 4 | $(12,16)$ | 4 |
| $(2,16)$ | 4 | $(12,6)$ | 4 |
| $(0,0)$ | 1 | $(10,10)$ | 1 |
| $(0,10)$ | 2 | same star | — |

Adding $(10,10)$ negates the entire hopping matrix and leaves exchange fixed. The cached large-block computation uses this identity to share both projections across a pair. Direct representatives $(4,12),(6,8)$ are quarter turns of the first two partners. Inversion conjugates the momentum phases. In an inversion parity basis multiply odd vectors by $i$ to get real matrices on the one-hole problem. Equal parities couple by cosines and opposite ones by sines. At real characters the two parities separate. The parent uses the complex translation basis.

For physical hopping, restrict to highest-weight spin $S=(N-1)/2-f$. The multiplicity at each momentum is
$$d_f=\binom{19}{f}-\binom{19}{f-1}.$$
We use the coupling construction of #3620, extended to 19 spins. Inversion has three occupied fixed points and eight pairs. Each pair is coupled to a triplet (even) or singlet (odd). We successively couple these and the single spins, retaining paths ending at $S$ and the specified inversion parity. The individual coefficients are calculated by expanding the highest-weight polynomial $(xv-yu)^t x^{a-t}u^{b-t}$ for doubled spins $a,b$ and applying simultaneous lowering. In normalized monomials the squared amplitudes are proportional to
$$v_{pq}^2p!(a-p)!q!(b-q)!,\quad v_{pq}=\sum_i(-1)^i\binom ti\binom{a-t}{p-i}\binom{b-t}{q-t+i}.$$
Here $p+q$ is $t$ plus the number of lowering steps. Signs come from $v_{pq}$. The normalization uses integer arithmetic. Even $20!$ fits signed 64 bits, and $5\cdot 2^{38}19!<2^{127}$. Distinct coupling paths have distinct intermediate spin labels or local states. This gives real isometries $U$ into the orbit basis. We verify the column norms and dimension sums. The spin weights are $2S+1$ and $a=S(S+1)/3$ by summing $M^2$ over the multiplet.

In each model, multiply the Boltzmann sums by star sizes and the factors just given. Write $z_i$ for the weighted terms. Then $C=\sum_i a_i z_i/\sum_i z_i$. The increment subtracts the parent. For $K$ the parent cancels exactly. Every physical spin sector has a total dimension over the stars of $20 d_f$. The reversed and parent sums must instead give $18\binom{17}{f}$ and $\binom{20}f$. The verifier checks these identities at every grid point, the full number of eigenpairs tested in every block and positive partition sums.

## Numerical assumptions and error budget

These are residual-based bounds under explicit floating-point assumptions. We do not claim the optional validation of every rounding operation. We assume round-to-nearest binary64 arithmetic and square roots, absolute errors at most $100u$ for the unit phases, relative error below $10^{-12}$ for scalar exponential evaluation, and usual dot-product bounds for the matrix products including blocked library kernels. Here $u=2^{-53}$ and $\gamma_k=ku/(1-ku)$. A real length-$k$ dot product has error at most $\gamma_{k+1}$ times the sum of absolute products. For a complex one we allow $\gamma_{8k+16}$. We allow the corresponding accumulation error on sums and norms of nonnegative numbers. Negligible subnormal errors below $10^{-300}$ per operation fit within our slack. The eigensolver is tested a posteriori. The exact rational comparisons in errors.py audit the following constants.

For the shifted one-hole exchange, a spin mask with $D$ unlike bonds has diagonal $(N-2-D)/2$ and $D$ entries of modulus $1/2$. Write $b=2(N-2)$, $c'=6(N-5)+12$ for the counts of bonds and unordered incident bond pairs. The endpoints of the deleted four edges have degree 3. All others have degree 4. For fixed minority count $f$, sums of $D,D^2$ over masks are
$$t=2b\binom{N-3}{f-1},$$
$$t_2=t+2\left[c'\left(\binom{N-4}{f-1}+\binom{N-4}{f-2}\right)+4\left(\binom b2-c'\right)\binom{N-5}{f-2}\right].$$
This counts the two possible opposite assignments per bond, giving two compatible patterns for an incident pair and four for disjoint pairs. Consequently
$$\operatorname{Tr}(E^2)=\left((N-2)^2\binom{N-1}f-(2N-5)t+t_2\right)/4.$$
Subtract the adjacent $f-1$ value in a highest-weight sector. Restriction to a reflection or parity sector can only reduce the squared Frobenius norm. Hopping has operator norm at most 4 by the four permutations. Thus in dimension $d$ we can take the square root of this exchange bound plus $4\sqrt d$ for the sum of the two Frobenius norms. The parent norm is checked directly against $\sqrt{150d}$.

| Class | Maximum order | $s$ bounding $\sqrt d$ | $h$ bounding assembled Frobenius norm | Product index $q$ | Energy error used |
|---|---:|---:|---:|---:|---:|
| P20, parent | 9999 | 101 | 1230 | 1640 | $3\,10^{-8}$ |
| S20, $f\le4$ | 2907 | 55 | 378 | 2912 | $3\,10^{-8}$ |
| L20, $f\ge5$ | 25194 | 160 | 1076 | 457 | $3\,10^{-8}$ |
| R18s, CPU | 3200 | 57 | 420 | 3206 | $1.5\,10^{-8}$ |
| R18l, GPU | 12600 | 113 | 845 | 457 | $1.5\,10^{-8}$ |

The exchange squared norms for the four hole rows are bounded respectively by 25323, 187434, 34489, 150007. A parity split at real momentum can reuse the bound for the unsplit exchange. The separate bounds leave room for assembly errors.

### Assembly

For unprojected rows the orbit factors are at most $\sqrt{20}$ (parent) or 2 (reversed). Including the diagonal, absolute row sums of the elementary contributions are below 110. Bound the coefficient, phase and summation errors by $\gamma_{350}$ on those contributions (at most 41 terms, including orbit normalization and the complex phase). Copying a triangle costs at most $\sqrt2<1.42$ in Frobenius norm. We use $1.42\,s\cdot110\gamma_{350}+1300\gamma_6$ with the last term allowing for linear combination.

For spin projection we work before the final projection in the parity orbit basis. Each entry of $U$ is a product over at most 11 local orbits, with one local coefficient, one coupling coefficient and the common orbit normalization. The exact integers above, conversion, square roots and products cost less than $\gamma_{180}$ on each nonzero entry. Thus $\|\delta U\|_F\le d_U=s\gamma_{180}$. The sparse exchange and four hops have combined absolute row and column sums below 50 even with orbit factors (here at most $\sqrt2$). Acting on $U$ gives both products with combined error bounded by $d_B=50d_U+60(s+d_U)\gamma_{350}$. We use the operator norm bound 31 for the combined exact action ($|9I-P|\le27$ in operator norm and hopping adds at most 4). The spin subspace is invariant, hence the sum of the exact product Frobenius norms is bounded by $h-1$. Projection with the other copy of $U$, reflecting a triangle, and the final linear combination therefore cost at most
$$1.42\left(31d_U+(1+d_U)d_B+(s+d_U)(h-1+d_B)\gamma_k\right)+h\gamma_6.$$
There are at most $2^{11}$ inversion-fixed masks. The parity orbit count is bounded by $(\binom{19}f+2^{11})/2$, so for $f\le4$ we use $k=2970$. For large sectors the inner length is at most 47213. Summation in panels of 224 with an update to the running sum takes at most $224+\lceil47213/224\rceil+5=440$ rounded operations along a summand path. The same argument for residual products uses panels of 384 on GPU and 96 for the complex parent on CPU. This gives the conservative $q$ in the table. The small CPU residuals use a single product. The GPU code requests pedantic binary64 BLAS arithmetic.

### Ordered energies and thermal means

Let $V$ be the returned eigenvectors (as rows), $D$ the diagonal eigenvalues, $H$ the assembled Hermitian matrix. We check the Frobenius norms of the eigenpair residual and a unitary Gram defect, using adjoints when the vectors are stored as columns. Either Gram order has the same Frobenius defect for a square matrix. The measured upper limits are $10^{-9}$ on CPU and $5\,10^{-10}$ on GPU. Allow $\tau=1.2\,10^{-9}$ for the measured norms including accumulation (fewer than $7\,10^8$ entries) and final Gram subtraction. With $p=\gamma_q$, $g=\|V^\dagger V-I\|_F$, we have $\|V\|_F^2\le d+sg$. Consequently
$$g\le(\tau+pd)/(1-sp)<10^{-7},\qquad \|V\|_F\le s.$$
Writing $r=\|VH-DV\|_F$ and using $\|DV\|_F\le sh+r$, we can tighten the bound on the initial diagonal product to $\|DV\|_F\le 2h+r$ since $\|V\|_{\rm op}<2$. The product bound, diagonal multiplication and subtraction give
$$r\le(\tau+p s h+\gamma_8(2+p)sh+2h\gamma_{500})/(1-\gamma_8-\gamma_{500}).$$
For the GPU accumulation starting from $-DV$, the absolute error on that initial term must also allow for the updates across panels. The term is added once per panel. The $\gamma_{500}$ term covers this initial product and even a full panel followed by the remaining updates. The corresponding error on the Gram identity is below $s\gamma_{500}$, within $\tau$.

With the polar decomposition $V=LQ$, put $X=QHQ^\dagger-D$. Adding $(VH-DV)Q^\dagger$ to its adjoint gives $LX+XL$. In an eigenbasis of $L$ every entry of $X$ is multiplied by a sum of two singular values of $V$. Thus $\|X\|_F\le r/(1-g)$. The min-max principle covers the ordered eigenvalues including all degeneracies. Add the assembly budget above. For a parent eigenvalue subsequent multiplication by $J\le1$ cannot enlarge its error in exact arithmetic.

For energy error $e$, relative thermal weights lie between $\exp(-5e)$ and $\exp(5e)$. We allow an additional relative $10^{-10}$ for scaling, exponentials, sums of at most 25194 positive terms and serialization. The rational test uses $1-x\le e^{-x}$ and $e^x\le1/(1-x)$ for $0\le x<1$. This gives sector errors $\epsilon=1.6\,10^{-7}$ on the new 20-site sums and $8\,10^{-8}$ on the reversed 18-site sums. Earlier 18-site physical and parent inputs retain the published relative bounds $2.2\,10^{-7},1.1\,10^{-7}$. Aggregation uses rational arithmetic. For any weighted mean $C$, subtract $C$ times the perturbed denominator to obtain the bound
$$|\delta C|\le\frac{\epsilon}{1-\epsilon}\frac{\sum_i z_i |a_i-C|}{\sum_i z_i}.$$
We add errors on the two means and allow for rounding each printed result.

## Off-grid certification

Set $x=20J$. We use the [BMV theorem proved by H. Stahl](https://arxiv.org/abs/1107.4875). On any sector the partition sum before shifting equals
$\operatorname{Tr}\exp[-5T+5P-5(1-J)P]$.
The representation as a Laplace transform in $1-J$ gives a positive moment measure in $x$. Including the shift and dividing by $b^x$, its nodes are $y=\exp((s-5c)/20)/b$ with $s\ge0$. They exceed $1/256$ for the scalings used ($b\le8$ for the hole and $b\le16$ for its parent). Starting the index at 6 only reweights the measure by a positive factor. This argument also applies to linear combinations with nonnegative weights.

The exact rational interpolation routine in the [earlier verifier](https://github.com/hmyuuu/OP/blob/81fbaec32948b2f9b5310444bb5d28aa6f9b5eee/problems/PC-090347-tj-hole-18site-curie-crossing/verify_all.py) applies Hermite interpolation to $y^t$ using doubled positive nodes, optionally also the left endpoint $1/256$ once. With $k$ nodes counted with multiplicity the error has the sign of $\prod_{i=0}^{k-1}(t-i)$ on the whole support by the interpolation remainder. After multiplying by the starting power of $y$, integration uses consecutive available moments. Interval operations on rational coefficients include their signs and the input trace uncertainties. The nodes are selected heuristically, but the validity of each side follows from the sign of the remainder. All evaluation exponents have dyadic fractional part and the powers at rational nodes are bounded by repeated outward-rounded integer square roots. The earlier physical 18-site data include $x=0,\ldots,20$, whereas the new grids use $6,\ldots,20$.

For $K_{18}$ compare the physical and reversed means of $M^2-1/4$ (a nonnegative observable in both). The parent cancels. For either model let $U$ denote the positive moment sum weighted by that observable and $Z$ its unweighted counterpart. The sign is the sign of $A-B$ with $A=U_{\rm phys} Z_{\rm rev}$ and $B=Z_{\rm phys} U_{\rm rev}$. Both logarithms are convex by Hölder. To certify $A>B$ on $[l,r]$ of length $h$ we lower-bound $\log A$ by the secant extended from $[l-h,l]$ or $[r,r+h]$ and upper-bound $\log B$ by its chord. For instance, in addition to both endpoint tests, $A(l)^2>A(l-h)B(r)$ suffices. Exchange the roles for a negative interval. If
$$ A(r+h) B(l-h)< A(r) B(l), $$
the upper derivative bound on $\log A$ is below the lower derivative bound on $\log B$ throughout the interval. Every comparison uses the unfavorable endpoints of the rational enclosures.

The subdivision in curve.py gives 29 leaves for $K_{18}$. In $x-6$ coordinates these combine to a positive region up through $41/32$, one strictly decreasing **log ratio** interval from $41/32$ to $21/16$, and a negative region thereafter through 14. Thus exactly one crossing occurs in the requested continuous interval. This does not require monotonicity of $K_{18}$.

For the tighter endpoint test, tight.py separately encloses each sector and optimizes the mean over the resulting independent boxes. In descending order of the observable the maximum uses the upper weights above a threshold and the lower weights below it, since the derivative with respect to each weight has the sign of its observable minus the mean. The minimum uses the reverse rule. Enumerating all splits includes both extrema. The endpoints are
$$K_{18}(0.3652587890625)=(8.595187\pm3.90941)\,10^{-6},$$
$$K_{18}(0.36529541015625)=(-6.996029\pm3.90907)\,10^{-6}.$$
These off-grid uncertainties are separately reported. The maximum grid error for the new reversed increments is $1.92\,10^{-7}$ up to the displayed rounding. The width of the sign interval is $0.00003662109375$.

## Independent controls

All twelve small-cluster values are recomputed by the port and compared to the published 8-, 10- and 16-site data. A deliberate duplicate of a sector is rejected. As a separate check, walks.py uses the quotient in ordinary coordinates, reducing the first coordinate modulo 3 at 18 sites or modulo 2 at 20 sites. One reduction step adds 3 or 4 respectively to the second coordinate, whose period is 6 or 10. It builds the unshifted real-space hopping matrix at zero or one minority spin, without a spin transform or Fourier phases. At $J=0.30,0.50,1$ the matrix $8(-5H)$ is integral. Diagonal walks starting with the hole at the origin yield the full trace divided by $N$. The degree-160 exponential series after division by $8^{160}160!$ has per-diagonal omitted magnitude below $2\cdot40^{161}/161!<10^{-26}$ by the row norm. We compare ratios, canceling the common shift. In the physical calculation the one-minority sector includes the fully polarized multiplet as well. The maximum relative discrepancy across both clusters was below $1.1\,10^{-14}$. This tests the reversed hopping sign, the quotient lattices, high-spin multiplicities and phases independently of the main construction.

## The 20-site crossing

The grid shows a sign change in the first cell. A first application of the moment rule to the total traces near the crossing gave uncertainties above $10^{-3}$. We rejected those interpolated signs. We instead diagonalize the physical model at both selected endpoints and evaluate the parent there from a fresh diagonalization. The parent is linear in $J$ with no hopping. We compare the second parent run to the first at $0.30,0.35,0.40$ before using its full spectra in ends.py. The endpoint data and errors are checked separately from the following uniqueness argument.

Put $t=20J-6$ and write $D(t)=C_1-C_0-1/4$. The previous product argument, now using weight $M^2-1/4$ (multiplet average $S(S+1)/3-1/4$) for the hole and $M^2$ for the parent, gives strict positivity through $t=21/128$ and strict negativity from $t=59/128$ through 14. The verifier checks all leaves outside the middle interval, even if some central leaves are undecided by that test.

For the middle interval we prove $D$ strictly decreasing. This step uses no fitted derivatives. Normalize the sector weights $z_i(t)$ of each model by their common $Z(0)$ estimate and by $b^t$ with $b=8$ for the hole and $16$ for the parent. Each is a positive mixture of $e^{wt}$ with $|w|\le6$. Indeed the BMV spectral parameter $s$ lies between 0 and $5\|P\|_{\rm op}$, and
$$w=(s-5c)/20-\log b.$$
The support bound also follows by differentiating the Laplace representation at $0^+$ to get the moments. The ordered exponential integral formula for the $k$th derivative gives the bound $\dim(\mathcal H)e^{\|A\|}\|5P\|^k$ for the trace with generator $A-5xP$. Any positive mass above $\|5P\|$ would violate it for large $k$. Here $\|P\|\le36$ or $40$. The inequalities follow even at those extremes. We use only dyadic evaluations of $t$ for the moment interpolation. The internal rescaling in tight.py is canceled before applying the common factor in slope.py.

Partition $[42/256,118/256]$ into 38 cells of radius $r=1/256$. At the center $x$ of each cell take $h=1/16$. For each sector, put
$$s_1=\frac{z(x+h)-z(x-h)}{2h},\quad
s_2=\frac{z(x+h)+z(x-h)-2z(x)}{h^2}.$$
Positivity gives $0\le z''(x)\le s_2$ from the series for $\cosh$. For $|u|\le 3/4$, $|\sinh(u)-u|\le(26/25)|u|^3/6$ by bounding the tail of the series by a geometric series of ratio $9/320$. Consequently $|z'(x)-s_1|\le (26/25)h^2s_2$. Throughout the cell, $z''(t)\le z''(x)/(1-6r)$. Therefore
$$|z'(t)-s_1|\le [(26/25)h^2+r/(1-6r)]s_2.$$
Use the rational bounds on the three point values in both differences, and the resulting derivative bound times $r$ to enclose $z(t)$ from its central value. Finally apply interval arithmetic to
$$C'(t)=\frac{\sum_i(a_i-C(t))z_i'(t)}{\sum_i z_i(t)}.$$
The 38 rational tests give $-0.033<D'(t)<-0.002$ throughout this middle interval. These derivatives are with respect to $t$, not $J$. Hence the 20-site crossing is unique on $[0.30,1.00]$ under the numerical assumptions of this solution.

