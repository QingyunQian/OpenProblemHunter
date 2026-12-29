# A root-polytope flux construction of the sunrise letters and a K3 test

The input is a choice of kinematic family, here the two-dimensional equal-mass banana with $N$ lines. The only variable is $t=p^2/m^2$. The method uses a decorated polytope. Unweighted combinatorics alone cannot determine a varying elliptic modulus. I use the differential-equation version of the question.

The benchmark operators, constants, curves and toric interpretations are known. See [Bloch–Vanhove, (4.13), (5.1)](https://arxiv.org/abs/1309.5865) and [Bloch–Kerr–Vanhove, §2](https://arxiv.org/abs/1406.2664). My construction uses one equivariant vector per lattice point of a dilated root polytope to produce both the operator **and its relative source**, by evaluating fluxes in the normal fan. The source is needed to give the differential alphabet of the uncut period. No value, series coefficient or boundary value of the Feynman integral is used.

## 1. The kinematic polytope

Put $d=N-1$. Take the Minkowski difference of simplices in the sense of the sum $\Delta+\left(-\Delta\right)$, $\Delta=\operatorname{conv}(e_1,\ldots,e_N)$. Give each root $e_i-e_j$, $i\ne j$, coefficient one and the center coefficient $N-t$. Work on the torus modulo common rescaling. Thus

$$D=(\sum x_i)(\sum x_i^{-1})-t.$$

The variety is $D=0$ in the torus, with the toric compactification and resolution understood. This rule follows directly from the spanning trees and two-forests of the banana: the first graph polynomial is $\prod x_i\sum x_i^{-1}$ and the separating two-forest monomial is $\prod x_i$. In two dimensions at unit powers the parametric integrand is $d^d y/D$, $y_i=\log(x_i/x_N)$, with $x_N=1$, up to the overall scale fixed here by this measure. Write its positive-torus period as $I_d$. Work at real $t<0$ first and continue. Nonzero torus critical values are $(N-2j)^2$ by the logarithmic derivative equations, which force all squared coordinates equal when both sums are nonzero.

For $N=3$ this gives the hexagon. Project along one lattice coordinate by taking the discriminant in $x_2$ of $x_1 x_2 D$. With $x=x_1$ the answer is

$$ Y^2=[x^2+(3-t)x+1]^2-4x(x+1)^2. $$

The four roots $r_i(t)$ specify the modulus explicitly. For any ordering take their cross-ratio $\lambda$ and $j=256(1-\lambda+\lambda^2)^3/(\lambda^2(1-\lambda)^2)$. There are four distinct roots generically. For example after division by $x^2$ the branch equation is $(u+3-t)^2-4(u+2)=0$ with $u=x+1/x$. Collisions are confined to $t=0,1,9$ and infinity. The residue of the form is $\pm dx/Y$.

## 2. Finding the differential system by a finite linear problem

For integer $r$ with $\sum r_i=0$ set $w(r)=\sum_{r_i>0}r_i$. The lattice points of the $d$-fold dilate are exactly $w(r)\le d$. Attach a vector $a_r$ in the sum-zero space, equivariant under coordinate permutations and odd under $r\mapsto-r$. Define $A=\sum a_r x^r$ as a log vector field modulo common translation, so its action on $x^s$ is $\sum_r(a_r\cdot s)x^{r+s}$. Solve for these vectors and $c_0,\dots,c_d$ over $\mathbb Q(t)$ by coefficient comparison,

$$
 D\operatorname{div} A-d A(D)
 =\sum_{j=0}^d c_j j!\,D^{d-j}. \tag{1}
$$

Only lattice addition and dot products are needed. Indeed the contribution of a monomial $D_s x^s$ on the left is $D_s\,a_r\cdot(r-ds)$ at $r+s$. At boundary points $w=d$ with zero coordinates require the normal component to vanish on every containing facet. This says the sum of entries on positive sites vanishes and each zero site has zero entry. In the two certificates below the vectors at all such points actually vanish. Normalize only the common rational scale of the output, using $c_d=t^{d-1}\prod_{0<N-2j\le N}(t-(N-2j)^2)$.

For the hexagon the vectors on the permutations and negatives of $(1,0,-1)$ are $-(t+1)r/2$, those on $(2,-1,-1)$ and its orbit are $-r/3$, and the others vanish. This gives $c=(t-3,p',p)$ with $p=t(t-1)(t-9)$. The machine-readable [certificate](certificate.py) solves the joint system and substitutes back all its coefficients in both dimensions. Its [output](check_output.txt) lists the full orbit table.

Divide (1) by $D^{d+1}$. The left side is $\operatorname{div}(A/D^d)$ and the right side applies $L=\sum c_j\partial_t^j$ to $1/D$. In particular compact closed torus cycles avoiding the hypersurface give the homogeneous equation by Stokes, including tubes over residue cycles. The noncompact positive contour requires one more step.

## 3. The missing boundary letter from the fan

Work in log coordinates modulo a common shift. For each nonempty proper subset $H$ of size $k$, complement $J$ of size $l=N-k$, use the cutoff
$$b_H=\operatorname{mean}_{H}(\log x)-\operatorname{mean}_{J}(\log x)\le R.$$
Take all these inequalities simultaneously. They exhaust the domain by compact polytopes. The two-height direction high on $H$ and low on $J$ exposes exactly the roots from $J$ to $H$. Its representative with height difference one has $b_H=1$ and every other cutoff strict.

Use coordinates $b_H$ and log ratios to one pivot within each group. The absolute Jacobian relative to $d^d y$ is one: changing the overall pivot is unimodular and replacing the pivot difference by the mean difference adds a linear combination of internal ratios. The outward flux coefficient of $a_r$ is consequently
$$db_H(a_r)=\frac{N}{kl}\sum_{i\in H}a_{r,i}.$$

For the displayed certificates terms with $w<d$ vanish exponentially on the boundary, since $D\ge\exp(\max\log x-\min\log x)$ for $t<0$. For $w=d$ the nonzero terms have no zero coordinates. The exponent bound $r\cdot\log x\le d(\max\log x-\min\log x)$ is then an equality only at the two-height direction with high set $\{r_i>0\}$. On any other scaled facet there is a strict uniform gap by compactness. Its contribution vanishes even with the polynomial growth of facet area.

On the matching facet all fixed internal log ratios eventually occur. Divide the numerator and denominator by the cross-group scale to power $d$. The limit of $x^r/D^d$ is the product of two factors
$$\frac{\prod_{i\in H}u_i^{r_i}}{(\sum_{i\in H}u_i)^d}
 \ \frac{\prod_{i\in J}v_i^{-r_i}}{(\sum_{i\in J}v_i)^d},$$
where $u$ are the high ratios and $v$ the inverse low ratios, each group with one pivot set to one. This same expression dominates pointwise by keeping just the cross monomials in $D$. It is integrable by the simplex beta integral in each group. Consequently the full source is the finite sum

$$
 LI_d=\sum_{w(r)=d,\ \prod r_i\ne0}
 \frac{N\sum_{r_i>0}a_{r,i}}{kl}
 \frac{\prod_i (|r_i|-1)!}{((d-1)!)^2}. \tag{2}
$$

Differentiation under the original integral follows from the exponential bound and polynomial volume growth. In the hexagon each of six terms contributes $-1$, so $(pI_2')'+(t-3)I_2=-6$.

## 4. The actual elliptic letters

Take a nonzero local period $\psi=\oint dx/Y$, and a second period $\psi_2$ normalized so $p(\psi\psi_2'-\psi'\psi_2)=1$. Set $\tau=\psi_2/\psi$. Equivalently one may keep an integral period basis and include the constant Wronskian multiplier. In the basis $F=I_2/\psi$, $G=p\psi^2 F'$, $1$, the only two nonzero entries of the connection are

$$
 dF=G\,\frac{dt}{p\psi^2}=G\,d\tau,\qquad
 dG=-6\psi\,dt=-6p\psi^3\,d\tau .
$$

Thus the period-normalized differential letters, including the source, come from the weighted hexagon. The formula holds on simply connected charts avoiding singular fibers and period zeros. The result matches the cited sunrise equation without evaluating the integral. The period basis, unlike the integral itself, is determined by the output variety up to constant change of basis.

## 5. Surface test and scope

For $N=4$ the twelve-root polytope gives the K3 pencil of Bloch–Kerr–Vanhove (use their resolved model). The same two finite rules give

$$
 (c_0,c_1,c_2,c_3)=(t-4,7t^2-68t+64,6t(t^2-15t+32),t^2(t-4)(t-16)).
$$

The eight sign patterns with a singleton side contribute $-4(5t+4)$ in total and the 24 other contributing monomials give $4(5t-2)$. Hence $LI_3=-24$, the known inhomogeneity. Explicit connection letters follow by forming the companion system on $(I_3,I_3',I_3'')$. If $Y_0$ is its homogeneous fundamental matrix, the period-normalized column has differential $-24Y_0^{-1}e_3\,dt/c_3$. This is a test on a surface, not an inference from the dimension-one example.

For larger banana polytopes the coefficient search, residue construction and face integration make sense verbatim. Formula (2) applies directly when the lower-face terms vanish as in these certificates. One can enlarge the search and separate additional faces if needed. No completeness claim for other graphs, the ten-point double box, or the minimality of an alphabet is required for these two examples.
