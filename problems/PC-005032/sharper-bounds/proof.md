# Two sharper form bounds for the photon boost radius

For [PC-5032](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5032) write $R=Q_{[\rho]}$ and $q=q_\rho$. I obtain
\[
 R\le\sqrt{3/2}\,q,\qquad
 R\le \sqrt{1+121/(50m^6)}\,q
 \quad\text{if }j\sigma\,\mathrm{sgn}(k_z)=-m,\quad m\ge2. \tag{1}
\]
Take the better bound with [#9124](https://github.com/OpenRSI-Foundation/physics-commons/issues/9124) in each sector. The new estimates improve the global factor $\sqrt{5/3}$ and the large-$m$ order $1+O(m^{-3})$. In particular the second bound improves the previous one from $m=3$ on. These are one-sided form estimates. The unit-factor direction in the complementary sectors is still open here.

## 1. Radial setup and passage from disks

Use the fiber reduction and form domains of [#9124, Sections 1 and 4](https://github.com/QingyunQian/OpenProblemHunter/blob/2e4748348b431dbc75a56f8b830789f0ea2825ea/problems/PC-005032/proof.md) with $c=\hbar=1$, scaled to $|k_z|=1$. In $L^2(r\,dr)$ put
\[
 p=\sqrt{1+r^2},\quad x=p^{-1},\quad V=(m+x)^2/r^2,\qquad
 D_b[f]=\int b(|f'|^2+V|f|^2)\,r\,dr .
\]
For these sectors $R=\sqrt A$, $A=D_1$ in form notation, $K=\sqrt{\sqrt p\,D_p\sqrt p}$ and $q=p^{-1/2}Kp^{-1/2}$. The last form has domain $\{f:p^{-1/2}f\in D(K^{1/2})\}$. Use Friedrichs radial realizations and Dirichlet disks of radius $B$. All the multipliers here and their inverses are bounded on each fixed disk. The positive congruences of the roots by $\sqrt p$ or $1/\sqrt p$ are self-adjoint there (bounded invertible congruence with the transported domain). Compactly supported smooth annular functions are form cores for the second-order realizations.

Both bounds below are first proved on every disk. They pass to the full fiber on compact annular tests. Indeed the two second-order Dirichlet form domains increase to cores, giving strong resolvent convergence by the variational principle. Expectations of the positive roots converge by spectral truncation since the second-order form values on any fixed compact test are eventually constant. For $q$ apply this to $f/\sqrt p$. Annular tests form a core also for $q$: one first cuts off at large radii, using the bounded action and strong convergence of smooth cutoffs on $D(K)$ by the product rule and $p|\chi'_B|=O(1)$, then interpolates to $D(K^{1/2})$. On bounded support approximate $f/\sqrt p$ by annular tests there with a fixed outer cutoff before undoing the multiplier. Closedness extends the comparisons and gives the domain inclusions. Undoing the dilation multiplies both radii by the same positive scalar. The null fiber does not affect the direct integral.

## 2. A rational weight on the zero angular sector

Here $m=0$. In a disk eigenbasis of $R$ define $\mathcal L(Y)=RY+YR$. Its inverse square is positivity preserving entrywise on finite spectral blocks, by
$\mathcal L^{-2}Y=\int_0^\infty t e^{-tR}Y e^{-tR}\,dt$.
Set $E_b=D_b-RbR$. The disk identity (4) of the earlier proof gives
\[
 E_{p^2}\ \ge\ I-4\mathcal L^{-2}(x^4).
\]
For recall, $D_{p^2}=\{A,p^2\}/2+2I$ and $[A,p^2]=-4(r\partial_r+1)$. A second commutation in the radial eigenbasis gives $\mathcal L^2(E_{p^2}-I)=-4x^4+2B^2(u_i'(B)u_j'(B))_{ij}$, with the positive boundary matrix from Green's formula.

We claim the localized bound
\[
 4\mathcal L^{-2}(x^4)\le \tfrac14 I+h,\qquad
 z=x^2,\quad h=\frac{z}{1+z/4}\le z . \tag{2}
\]
Since $\mathcal L^2(I)=4A$, it suffices to prove
\[
 x^4\le \{A,b\}/2,\qquad b=1/4+h/2 .
\]
Indeed $(1/4)\mathcal L^2((1/4)I+h)=\{A,b\}/2+RhR/2$.

The form on the right is $D_b-\Delta b/2$, with radial $\Delta$. Take
$g=(r/p)(1+2z)^{-5/8}$. Writing $D_b^{\rm op}$ for the corresponding differential expression, differentiation yields
\[
 \frac{(D_b^{\rm op}g)/g-\Delta b/2-z^2}{z^2}
 =
 \frac{192z+784z^2+2244z^3-1953z^4-127z^5}
 {1024(1+2z)^2(1+z/4)^3}\ \ge0 .
\]
Indeed $2244>1953+127$. One way to check the identity is to use $A(r/p)=3z^2(r/p)$, $|z'|^2=4z^3(1-z)$ and $\Delta z=4z^2(1-2z)$. The ground-state formula leaves the nonnegative integral of $b g^2|(f/g)'|^2$ in radial measure. This proves the claim by form closure and spectral-block division.

The product identity
\[
 2\Re E_p(p f,f)=E_{p^2}[f]-\|p'f\|^2+\|[R,p]f\|^2
\]
now bounds the left side below by $-\|f\|^2/4$ since $(p')^2=1-z$. Integrating on $e^{-tp}f$ gives $E_p[f]\ge-\langle f,x f\rangle/8$. Substitution of $\sqrt p f$ yields
$(\sqrt p R\sqrt p)^2\le K^2+I/8$. In $L^2(dp)$ the unitary change $u=\sqrt p f$ gives the derivative part of $K^2$ as $\int(p^2-1)|u'|^2 dp$, which dominates $\|u\|^2/4$ by integrating $((p-1)|u|^2)'$. Hence $K^2+I/8\le(3/2)K^2$. Operator monotonicity of the square root and congruence give the first estimate on this sector. On the other sectors the earlier bounds already suffice: factor one for positive signed index and at most $\sqrt{1+1/(8(m^2+1/4))}$ for $m\ge1$.

## 3. A different square comparison at large angular index

Now let $m\ge2$. Instead of squaring the previous congruence, compare $q^2$ and $R^2$ on the disk. In the $K$ representation set
\[
 E=KxK-\sqrt p\,A\sqrt p=x^3-\tfrac12[K,[K,x]] .
\]
Indeed $\{K^2,x\}/2=\sqrt p A\sqrt p+x^3$ by $\mathrm{div}(p\nabla x)=-2x^4$. We use $s=\operatorname{arsinh}r$, so $p=\cosh s$, $x=\mathrm{sech}\,s$, $y=\tanh s$. The unitary change $f\mapsto\sqrt{rp}\,f$ puts
\[
 H=K^2=-\partial_s^2+U,\qquad
 U=\tfrac14+\frac{(m+x)^2-x^2/4}{1-x^2}
\]
in $L^2(ds)$ with right endpoint $b_0=\operatorname{arsinh}B$. Here and below primes in this coordinate refer to $s$.

In the $K$ eigenbasis let $\mathcal S(Y)=KY+YK$. The key identity, with a positive boundary term dropped, is
\[
 \tfrac12\mathcal S^2(E)[u]\ \ge\
 \int \left[x y^2|u'|^2-(x/4+mx^2)|u|^2\right]\,ds
   +\|x^{3/2}K u\|^2 . \tag{3}
\]
To check it expand $\mathcal S^2(E)=\{H,x^3\}+2Kx^3K-[H,[H,x]]/2$. The double commutator in the eigenbasis has form
\[
 \int -4x''|u'|^2+(x''''+2x'U')|u|^2\,ds
    +2 x'(b_0)|u'(b_0)|^2 .
\]
This follows by applying Green's formula to $[H,x]=-2x'\partial_s-x''$ on each eigenfunction. At zero the regular behavior is $s^{m+3/2}$ times a smooth even factor, so there is no boundary term. At the outer wall $x'<0$. The potential simplifies using $x''=x-2x^3$ and $2x^3U-x'U'=-x^3-2mx^2$. This proves (3) on finite spectral sums.

## 4. Two weighted root estimates

For $a=1/2,3/2$ put $T_a=x^a Kx^{-a}$. Then
\[
 \Re\langle v,T_a v\rangle\ \ge\
 \langle v,(H-a^2 y^2)^{1/2}v\rangle .
 \tag{4}
\]
Here is a resolvent proof on a fixed interval. The real part of the form of $G=T_a^2$ is $H-a^2 y^2=:H_a$ by the product rule. It is strictly positive in our range. For $w=(G+t)^{-1}v$, the real part of $\langle v,w\rangle$ equals $\|(H_a+t)^{1/2}w\|^2$ and is at most $\langle v,(H_a+t)^{-1}v\rangle$ by Cauchy–Schwarz. Use $G(G+t)^{-1}=I-t(G+t)^{-1}$ and integrate with $dt/(\pi\sqrt t)$. This gives (4) by similarity to the positive $H$, first on the operator core for the second-order expression and then on the first-order form domain by approximation.

For $a=1/2$, $H_a\ge m^2$, so $\|x^{1/2}Ku\|\ge m\|x^{1/2}u\|$ and
$\|x^{1/2} e^{-tK}u\|\le e^{-mt}\|x^{1/2}u\|$ by differentiation.

For $a=3/2$ set $v_0=m+x+mx^2/2$. Then $U-9y^2/4\ge v_0^2-2$. For example, after multiplying the difference by $1-x^2$ the numerator is
$2x^2+mx^3+(3m^2/4-5/4)x^4+mx^5+m^2x^6/4$.
Since $v_0\ge m\ge2$, $\sqrt{v_0^2-2}\ge v_0-6/(5m)$. Apply square-root monotonicity in (4) and $\|T_{3/2}v-mv\|^2\ge0$ to obtain
\[
 \|x^{3/2}K u\|^2\ge
 \int x^3(m^2+2mx+m^2x^2-12/5)|u|^2\,ds . \tag{5}
\]

## 5. Cancellation and the sixth power

Insert (5) in (3) and write $u=\sqrt p\,v$. Expanding the derivative and integrating the cross term gives
\[
 \tfrac12\mathcal S^2(E)[u]\ge
 \int y^2|v'|^2+
 \big[(m^2-22/5)x^2+2mx^3+(m^2+7/4)x^4-mx\big]|v|^2\,ds .
\]
The integral of $|yv'-mxv|^2$ contributes exactly $m^2x^2+2mx^3-mx$ in addition to the derivative term, since $(yx)'=2x^3-x$. The remaining potential is bounded below by $-121/(25m^2)$ by completing the square in $x^2$. Thus
\[
 \mathcal S^2(E)\ge-\frac{242}{25m^2}\,x.
\]
Division by the squared sum of $K$ eigenvalues preserves positivity on finite blocks. The semigroup estimate above bounds $\mathcal S^{-2}(x)\le x/(4m^2)$. Hence
\[
 E\ge-\frac{121}{50m^4}x
 \ge-\frac{121}{50m^6}K x K .
\]
Finite spectral sums are a form core for $H$, and the two forms in the definition of $E$ are continuous there on each disk. By congruence with $p^{-1/2}$ this gives $R^2\le(1+121/(50m^6))q^2$. Apply square-root monotonicity and the exhaustion of Section 1. No square-root comparison in the reverse direction is needed.
