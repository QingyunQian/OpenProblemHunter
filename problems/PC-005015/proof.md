# A high-mass test for physical tachyons after the orientifold projection

## 1. Statement and input

Work at tree level and strip the noncompact momentum integral. Count physical polarizations at fixed mass. The data are the heavy, level-resolved multiplicities of **projected** open and closed strings, separately, in string units. Keep statistics sectors separate if cancellations between statistics at negative mass are possible. One may equally use a supertrace if every possible tachyon has the same statistics. A positive mass level and its multiplicity must be known, including gaps. A smoothed exponential slope is insufficient input for the test.

Here are two versions of a criterion.

* **Ordinary multiplicities.** In the finite-character Rademacher setting of the question, even the full collection of exponential scales of the heavy projected multiplicities, modulo an arbitrary subexponential remainder defined below, determines the physical polar multiplicities. We prove a rigidity theorem for coefficientwise quadratic products. It gives a tail-only test and a finite linear-algebra implementation with a known character library.
* **One extra bit of spectral resolution.** For a discrete transverse oscillator spectrum, one can drop rationality and negative-weight character assumptions if at least one free common transverse oscillator direction survives as specified in Section 6. A fixed two-valued quantum number then gives an explicit inversion using just heavy levels. It does not require knowing any character library.

The first version assumes the usual finite set of dressed chiral characters (including any needed twining sectors), holomorphic in the upper half plane, meromorphic at infinity with finite polar part, transforming together with unitary multiplier of common weight $w=1-D/2<0$ in $D>2$ flat dimensions. Use a basis diagonalizing translation. Allow finite direct sums and rational translates. In particular the alternating signs in a hatted character are allowed. We state the algebraic input precisely below. We do not assume a scalar modular law for the physical, level-matched partition sum.

For conventions see [Leone, especially Sections 2, 3 and 7](https://arxiv.org/abs/2308.09757) and [the subsequent review, Section 3.2](https://arxiv.org/abs/2509.24703). In the oriented closed sector the coefficient at chiral mass level $x$ is bilinear in left and right coefficients at that **same** $x$. Starting powers can differ by integers, so matching oscillator indices without the shifts would be incorrect. A Klein trace is linear because exchange identifies the left and right states. In its direct-channel modulus one must undo the doubling of the argument to use the same physical $x$. An annulus trace is linear and a Möbius trace is linear with the hatted phases. Thus after the common normalization the closed and open degeneracies are respectively $(T_x+K_x)/2$ and $(A_x+M_x)/2$. Chan–Paton multiplicities are included. Only the sums are needed as spectral observations.

Take a residue tower $x=n+\alpha$, $n\in\mathbb Z$, $0\le\alpha<1$, filling absent levels with zero. Write $F(n)$ for a finite column of coefficients at $x$ of the chiral functions above. Complex conjugated coefficients can be included using the reflected conjugate function $\overline{f(-\bar\tau)}$. Define the comparison space by all finite sums of the form

$$
 H(n)=Q_n(F(n),F(n))+L_n(F(n)), \tag{1}
$$

with periodic complex symmetric bilinear forms $Q_n$ and linear forms $L_n$ of finite integer period. All components in a comparison have the same weight. Mixed left and right products are included by polarization. Open and closed sectors can have different towers and are tested separately. For a missing residue tower the zero sequence is allowed.

**Rigidity theorem.** If for every $\epsilon>0$,

$$ |H(n)|=O_\epsilon(\exp(\epsilon\sqrt n))\qquad(n\longrightarrow+\infty),\tag{2} $$

then $H(n)=0$ for every integer $n$, including $n+\alpha<0$ and $n+\alpha=0$. The constant in (2) can depend on the sequence. No bound on the dimension of the finite modular vector is needed.

**Asymptotic spectral criterion.** In each statistics and mass tower, test whether its high sequence agrees, up to (2), with an element of (1) whose entries at $n+\alpha<0$ are all zero. Require this in both sectors. The comparison class is mathematical and permits arbitrary coefficient forms, without imposing string consistency or a choice of vacuum. Necessity follows by using the actual character expression. For sufficiency subtract the comparison sequence from the actual one in a direct sum. Rigidity makes every polar coefficient of the actual projected sequence zero. Thus the property depends only on the high data. It is unchanged by any error satisfying (2). In particular one cannot change a physical tachyon while preserving this asymptotic equivalence class. Section 5 describes a test by linear combinations of heavy counts that avoids a search for a comparison model.

The criterion constrains strictly negative $x$ only. A massless exchange in a degeneration limit can carry a tadpole without violating it. No one-loop stationarity or absence of radiative mass shifts is inferred.

## 2. Exact rate expansion, including nonpositive indices

For clarity we derive the extension to nonpositive indices. Put $\nu=1-w>1$ and

$$
 \Phi_\lambda(x)=\sum_{j\ge0}\frac{(\lambda^2x/4)^j}{j!(\nu+1)_j}.
$$

There is a locally finite set of positive rates away from zero, bounded above, and periodic vectors $V_\lambda(n)$ such that

$$
 F(n)=\sum_\lambda V_\lambda(n)\Phi_\lambda(n+\alpha),\qquad
 \sum_\lambda\sup_n\|V_\lambda(n)\|<\infty .\tag{3}
$$

The equality holds for **all** integer $n$. The rates belong to $\{4\pi\sqrt{|\beta|}/k:\beta<0\text{ a polar exponent},\ k\ge1\}$. Moreover, for real $x\ge0$,

$$
 \Phi_\lambda(x)=\int_{-\lambda}^{\lambda} e^{s\sqrt x}\,p_\lambda(s)\,ds,\qquad
 p_\lambda(s)=\frac{\Gamma(\nu+1)}{\sqrt\pi\,\Gamma(\nu+1/2)\lambda}
 \left(1-\frac{s^2}{\lambda^2}\right)^{\nu-1/2}.\tag{4}
$$

Set the density to zero outside its interval. The beta integral gives (4) by expansion and shows it has mass one.

**Contour argument for (3).** Project onto the translation eigenspace of $\alpha$. Extract the coefficient at $x$ by integrating $f(\tau)e^{-2\pi i x\tau}\,d\tau$ over a period. The projected integrand is periodic. Deform to the upper Ford arcs over the Farey fractions of order $N$, identifying the two endpoint pieces modulo translation. For a reduced fraction $h/k$ choose $\gamma$ with bottom row $(k,-h)$, upper-left entry $a$ and determinant one. Substitute

$$\tau=h/k+i/(k^2 u),\quad \gamma\tau=a/k+iu,\quad k\tau-h=i/(ku).$$

On that arc $\Re u=1$ and the imaginary part runs from $-k_{\rm left}/k$ to $k_{\rm right}/k$, where the neighboring denominators come from the Farey list. These endpoints follow from tangency of the circles of radii $1/(2k^2)$ and $1/(2k_{\rm neighbor}^2)$ and the neighboring determinant one. For each fixed fraction both neighboring denominators exceed $N-k$, so the segment exhausts the line. One can start and end at translates of a tangency point, with vertical sides canceling by periodicity.

Up to constant unitary matrices and unit phases independent of $u$, the differential contributes $k^{w-2}u^{w-2}du$. Indeed $d\tau=-i\,du/(k^2u^2)$ and the inverse automorphy factor is $(i/(ku))^{-w}$. The transformed function is bounded on the line $\Im(\gamma\tau)=1$, and the remaining real exponential is bounded by $\exp(2\pi|x|)$. Hence for fixed $x$ the absolute integral per fraction is $O_x(k^{w-2})$. Summing at most $k$ fractions for each denominator converges because $w<0$. Dominated convergence gives complete vertical lines. The Fourier series at height one is absolutely convergent.

For a transformed exponent $\beta$, the line integral after removal of constant factors is

$$\frac1{2\pi i}\int_{1-i\infty}^{1+i\infty}
 u^{-\nu-1}\exp(-2\pi\beta u+2\pi x/(k^2u))\,du.$$

Expand the last exponential. This is dominated on the line for either sign of $x$. The inverse Laplace integral of $u^{-\nu-1-j}$ at $-2\pi\beta$ is zero for $\beta\ge0$ and otherwise $(2\pi|\beta|)^{\nu+j}/\Gamma(\nu+1+j)$. This follows directly by Fourier inversion of the gamma integral at real part one, including its continuous value zero at the origin. Thus the integral is the constant $(2\pi|\beta|)^\nu/\Gamma(\nu+1)$ times $\Phi_{4\pi\sqrt{|\beta|}/k}(x)$ for a polar exponent. All $n$ dependence outside $\Phi$ is through $e^{-2\pi i nh/k}$. Group equal rates, which have finitely many representations. The same summable bound proves (3). In particular the negative levels are recovered with the alternating-sign series, not by treating them as positive arguments of a growing Bessel function.

## 3. Two separation lemmas

**Lemma 1 (finite rates on a progression).** Let $l$ be a fixed linear functional. Suppose on an entire residue class of integers $n\bmod b$ all $l(V_\lambda(n))$ vanish except for finitely many rates. Then on that class they vanish at every rate.

Refine the progression by a common period for the remaining finite list. On one refined class, the generating function of $l(F(n))$, retaining only that class, continues holomorphically through the unit circle except at finitely many points. To see it, omit the finitely many terms of negative index, set $z=e^{2\pi i\tau}$, and factor off $z^\alpha$ locally. For each remaining rate apply the series for $\Phi_\lambda$ in the operator $z\,d/dz+\alpha$ to the geometric progression series. Off its finitely many poles the $j$th operator power on a compact set grows at most as $C j! R^j$ by Cauchy estimates in the variable $\log z$. The second factorial in the denominator gives normal convergence. Inside the disk the same series has the required coefficients.

On the other hand the progression filter is a finite combination of rational translates of $l(f)$ projected to the chosen translation eigenspace. At a rational $\tau_0$ each translate along $\tau_0+iy$ has a cusp expansion equal to $y^{-w}$ times a finite sum of growing real exponentials in $1/y$ and a bounded remainder, with constant phases. This follows from the same cusp substitution with $u=1/(k^2 y)$. At a regular continuation point boundedness forces all growing terms of the combination to cancel. The remainder tends to zero since $w<0$. The continuation therefore vanishes at a dense set on an arc, so the filtered function vanishes identically. In a finite constant-coefficient sum of the $\Phi_\lambda$ the largest nonzero rate dominates as $n$ grows on the class. This follows from (4) by restricting to any small interval next to the right endpoint. Thus each coefficient vanishes. Repeat for all refined classes.

**Lemma 2 (separation above an accumulation edge).** For (1), group products of rates by endpoint $\lambda+\mu$ and single rates by endpoint $\lambda$. Call a term active when its periodic scalar multiplier is not identically zero, grouping the two orders of a bilinear pair. Suppose a number $A>0$ bounds every individual rate appearing in an active *product*. If (2) holds, then at each endpoint $s>A$ the sum of the corresponding densities with their periodic multipliers vanishes on a left neighborhood of $s$, for every integer residue of those multipliers.

Indeed, fix $A<a<s$ and retain endpoints greater than $a$. There are finitely many of them and finitely many terms since each retained pair has both rates greater than $a-A$. The discarded terms are uniformly $O(e^{a\sqrt x})$ by (3)–(4). Freeze the retained multipliers on a common progression. The resulting density is a sum of single densities $p_\lambda$ and convolutions $p_\lambda*p_\mu$. Between $A$ and its own right endpoint each such term is real analytic. For a convolution this uses $|\lambda-\mu|\le A$. More explicitly at $t=\lambda+\mu-z$ substitute the first integration coordinate $\lambda-zu$. For $0<z<2\min(\lambda,\mu)$ the density is a positive constant times

$$
 z^{2\nu}\int_0^1 [u(1-u)(2\lambda-zu)(2\mu-z+zu)]^{\nu-1/2}\,du .
$$

The integral is analytic also at $z=0$. The single density is $z^{\nu-1/2}$ times an analytic function near its right endpoint. Hence a sum at a common endpoint is either zero near that endpoint or has a first nonzero power $c z^\kappa$ with $\kappa>-1$. In the latter case its Laplace integral has leading term $c\Gamma(\kappa+1)e^{s\sqrt x}x^{-(\kappa+1)/2}$, by rescaling the endpoint distance by $\sqrt x$. This contradicts (2) at the largest retained endpoint. In the former case the grouped density vanishes down to $a$ by analyticity, so it can be discarded at this precision. Descend the finite list. All progressions are infinite towards positive indices, proving the lemma for every residue. This argument avoids any independence assumption on products with the same exponential rate.

## 4. Proof of rigidity

Suppose some bilinear product is active. Let $A$ be the largest individual rate in any active pair. It exists by local finiteness away from zero. All smaller active component rates are bounded by $A-\delta$ for some $\delta>0$. For sufficiently small positive rates $\mu$, the endpoint $A+\mu$ can only come from the pair $\{A,\mu\}$. In fact pairs avoiding $A$ with sum above $A$ must have both components larger than or equal to $\delta$, leaving finitely many such sums. There are also only finitely many single rates above $A$. Remove these finitely many exceptions by decreasing the cutoff on $\mu$.

By Lemma 2 and positivity of the convolution inside its support, $Q_n(V_A(n),V_\mu(n))=0$ for every integer $n$ and every sufficiently small $\mu$. Now freeze $Q_n$ and $V_A(n)$ on a common residue class. The resulting fixed functional $l(\cdot)=Q_n(V_A(n),\cdot)$ annihilates all but finitely many rates on the whole class. Lemma 1 annihilates the remaining ones. This contradicts the choice of $A$. Therefore all bilinear multipliers vanish identically.

If a single linear rate is active, freeze its coefficient on a progression where it is nonzero, choosing the largest such rate. The rest is bounded by a smaller exponential by absolute summability and the gap to the next rate. Equation (4) again contradicts (2). Thus every linear multiplier vanishes as well. Substitution into the absolutely convergent formula (3), valid also for negative $x$, proves the theorem.


## 5. Finite implementation using ordinary high masses

For a known finite character library form a row $R(x)$ of all allowed **basis** sequences at $x$. These are the list of products of chiral coefficients at the same $x$, direct traces and alternating traces, before assigning unknown physical weights. Redundant columns are harmless. For each potential polar index $z<0$ and **any** high cutoff $H$ solve

$$
 R(z)=\sum_{x>H} b_{zx} R(x)
$$

with finitely supported coefficients. A solution always exists. Otherwise there would be a vector annihilated by the high rows but not by $R(z)$, contradicting the theorem. Equivalently, enumerate high rows until all possible polar rows are in their span. Only finitely many polar rows need testing because of the library pole bound. Stop by membership, never merely by observing a rank plateau. Then the tests are

$$\sum_{x>H} b_{zx}\,D_{\rm phys}(x)=0\quad\text{for every candidate } z<0.$$

These use only high observations of the **physical** spectrum. The precomputed weights use the mathematical basis functions, including their possible initial powers, but require no polar observation of the vacuum and no Chan–Paton or projection coefficients. Even when the latter are unidentifiable, the tested numbers are independent of the row solution. This finite implementation assumes exact measurements and need not be well-conditioned. The asymptotic comparison in Section 1 does not require picking a library in advance.

### Type 0′B and a tachyonic control

Use the ten-dimensional conventions of [Leone, Eqs. (3.1)–(3.8) and the subsequent tadpole conditions](https://arxiv.org/pdf/2308.09757). Only the dressed $O_8/\eta^8$ character has negative starting power, $-1/2$. Write $a_j$ for its coefficient at $x=j-1/2$. The other three start at zero and have integer levels. With $u=q^{1/2}$, the generating function after removing the leading power is the even part in $u$ of

$$\prod_{m\ge1}\frac{(1+u^{2m-1})^8}{(1-u^{2m})^8}.$$

Thus $a_0=1$ and $a_1=36$. In the half-integral closed tower the physical heavy counts have the form $D_j=(a_j^2+s a_j)/2$ with $s=\pm1$ from the Klein coefficient. Choose two heavy indices $j,k$ with $u_1=a_j\ne u_2=a_k$. Form the number

$$
 \frac{1-u_2}{u_1(u_1-u_2)} D_j+
 \frac{1-u_1}{u_2(u_2-u_1)} D_k.
$$

The weights take $(a^2,a)$ to $(1,1)$, so this equals $(1+s)/2$. It is zero for the type 0′B projection ($s=-1$), one for the tachyon-retaining sign. The parent term and the projection term enter with their physical multiplicities even when their separately averaged growth exponents differ.

For the two tachyon-removing closed projections the Möbius character is a spinor, so it adds no negative or half-integral contribution. In the $U(32+n)\times U(n)$ family the half-integral open tower has multiplicity $2n(32+n)a_j$ from the conjugate bifundamentals. A single ratio $D^{\rm op}_j/a_j$ already tests its polar multiplicity. For $n=0$ it gives zero and for $n=1$ it gives 66. The tachyon-free choice still permits a dilaton tadpole. The test discards the entire $x=0$ row when deciding absence of tachyons.

## 6. An independent inversion with a fixed two-valued refinement

This second result uses a different input. It works without the finite modular character hypothesis and without separate direct and transverse channels. Resolve each heavy mass by the eigenvalue of **one fixed involution** commuting with the mass and projection. Here are its definition and the exact physical assumptions.

Use a free transverse noncompact light-cone boson with the standard integer oscillators. In the closed sector assume the projection acts on this direction by left-right exchange, allowing a simultaneous sign, and preserves level matching. In the open sector take a common integer-moded Neumann direction on which parity may multiply an oscillator by a sign. Other projections on this coordinate must commute with the pair ladders below. Internal states, GSO restrictions and endpoint multiplicities may otherwise be arbitrary. These hypotheses hold for the usual flat Poincaré-invariant direct products with an untouched noncompact transverse direction. For the oscillator mass formula see [Beisert, Chapter 4](https://people.phys.ethz.ch/~nbeisert/lectures/Strings-13HS-Notes.pdf). We assume a discrete, locally finite mass spectrum after removal of continuous center-of-mass momentum and a finite lower bound.

At positive frequency $j$, define a nonnegative integer $b_j$ by

* closed strings: $b_j=\min(N_{Lj},N_{Rj})$ in the chosen direction,
* open strings: $b_j=\lfloor N_j/2\rfloor$ in that direction.

One unit of $b_j$ adds $j$ to the common matched chiral level in the closed case, or $2j$ to the open oscillator level. Use $E=\alpha' M^2/4$ for closed and $E=\alpha' M^2/2$ for open, so both increments are $j$. Take the involution $P=(-1)^{\sum_j b_j}$. This is an occupation-space grading. It need not be a spacetime symmetry or an interaction symmetry.

To see that the projection does not spoil the count, write the closed occupation pair uniquely as its common minimum plus an ordered residual with at least one zero entry. Exchange acts only on the residual. A common sign to the two oscillators raised to $2b_j$ is one. Level matching depends only on the difference. In the open case the residual is $N_j\bmod2$, and every sign depends only on that residual. Thus in a normalized occupation basis the pair occupations factor off freely, even after the projections. Equivalently, the maps increasing the two closed occupations together or increasing the open occupation by two are normalized shifts intertwining the projections. This proof requires no assumption that the residual is a single character.

Let $D(E)$ be the ordinary projected multiplicity and $T(E)$ the difference of the two parity multiplicities. Form the series separately on each residue modulo one in $E$. With the common residual series $R$ and suppressing a possible common fractional power,

$$
 D(q)=R(q)\prod_{j\ge1}(1-q^j)^{-1},\qquad
 T(q)=R(q)\prod_{j\ge1}(1+q^j)^{-1}.
$$

The [Jacobi triple product, DLMF 20.5.4](https://dlmf.nist.gov/20.5.E4) at zero gives

$$
 T(q)=D(q)\prod_{j\ge1}\frac{1-q^j}{1+q^j}
     =D(q)\left(1+2\sum_{k\ge1}(-1)^k q^{k^2}\right).
$$

This identity also holds as a formal Laurent series. There is no division by a possibly vanishing physical partition sum.

**Heavy-only formula.** For a candidate $z<0$ choose an integer $J$ so large that $z+2J-1>H$ and $z-2J-1$ lies below the spectral lower bound. Then

$$
 D(z)=\frac{(-1)^J}{2}
 \left[T(z+J^2)-D(z+J^2)-2\sum_{k=1}^{J-1}(-1)^kD(z+J^2-k^2)\right].
$$

The $k=J$ term of the convolution is the desired count, earlier terms use only heavy observations and later terms vanish. One can equally ask that the bracket eventually vanish for every negative $z$, without knowing a numerical lower bound. The same formula recovers missing nonnegative levels, but none of them is tested. Every tower with a state continues to arbitrarily high mass by the pair ladder, so there is no hidden finite tower. This explains why an extra bit suffices even when there are many internal sectors. The refinement is fixed once for all masses and has no dependence on the cutoff or the level being tested.

## 7. Scope

The ordinary test is about complete level-resolved high spectra in the negative-weight finite modular framework. The refined test needs projected high states sorted into two bins and the free pair ladders. Neither statement asserts that the leading Hagedorn exponent or a sector average alone suffices. The second test makes no assertion about unrefined multiplicities in arbitrary nonrational backgrounds. Continuous internal spectra, backgrounds without a surviving free oscillator of the stated kind and quantum corrections to the mass shell require additional analysis.
