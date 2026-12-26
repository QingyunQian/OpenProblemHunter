# Recovering the complex survival amplitude from flavor probabilities

For the normalization and class in [PC-90964](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90964), let $a_V=U_{11}(1,t)$ and $b_V=U_{21}(1,t)$. These are entire by the ordered series. Write $h^\#(t)=\overline{h(\bar t)}$.

**Theorem.** Equal probabilities on the band imply

1. $\int V=\int W$ and **$a_V=a_W$ as entire functions**, without a symmetry hypothesis.
2. If either profile is symmetric about $1/2$, the profiles agree a.e., even if no symmetry is required of the competitor.
3. More generally, if $b_V$ has at most one nonreal zero counted with multiplicity, the only possibilities are $V,V^R$.

This does not resolve arbitrary nonsymmetric BV pairs. The finite-layer theorem of [Zhang and Cui, #8628](https://github.com/OpenRSI-Foundation/physics-commons/issues/8628) is independent of our symmetry condition. None of the steps here requires finitely many heights.

## 1. Large complex parameter

Put $c=\int_0^1 V$, $\theta=t-3c/5$. Uniformly in the closed plane as $|t|\to\infty$,
\[
 a_V=\cos\theta+(3i/5)\sin\theta+o(e^{|\Im t|}),\qquad
 b_V=-(4i/5)\sin\theta+o(e^{|\Im t|}).
 \tag{1}
\]
This holds uniformly also for the family $sV$, $0\le s\le1$, with $c$ changed to $sc$.

Here are details useful later for uniqueness. In a real orthogonal eigenbasis of $M$ write $M=J=\operatorname{diag}(1,-1)$ and the transformed $Z$ as $D=-.6J+.8X$, choosing the signs of the axes. In this basis the propagator $F(x,t)$ equals
\[
 E(x,t)+\int_{-x}^x K(x,v)e^{-itv}\,dv,\qquad
 E(x,t)=\exp[-iJ(tx-.6\int_0^x V)] . \tag{2}
\]
The kernel is bounded and measurable. Expand in the off-diagonal term, keeping the diagonal evolution on each subinterval. In the term with $n\ge1$ transitions the signed travel length is in $[-x,x]$ and has derivative $\pm2$ in the last transition position. Change that variable to the length. Each entry has density bounded by $1.6^n x^{n-1}/(2(n-1)!)$ from the other ordered positions. This also proves continuity in $s$ in $L^1$ at fixed $x$. The integral divided by $e^{x|\Im t|}$ tends to zero by the bounded density for large imaginary parts, and by Riemann–Lebesgue uniformly on compact sets of imaginary parts and $s$ by compactness in $L^1$. Rotating back gives (1).

On the real axis $|a|^2=1-P$. Equalities of probabilities extend to all real parameters by the entire identity $b_V b_V^\#=b_W b_W^\#$. Applying (1) along $t=u+n\pi$ for every real $u$ identifies $.6c$ modulo $\pi$, hence exactly. In the lower half-plane the leading term of $a$ is $.8 e^{i\theta}+.2e^{-i\theta}$ of modulus at least $.6 e^{|\Im t|}$.

## 2. A one-zero bound for $a$ in the open lower half-plane

We give the count in detail. At $s=0$ there are no such zeros. By (1) all changes in this count for $a_{sV}$ are confined to a bounded region. We control crossings through the real axis by a winding number.

Fix a complex number $w$ with $|w|<.001$ outside the real-axis image of $a_V$. Such numbers approach zero since a smooth curve has area zero. Count zeros of $a_{sV}-w$ instead, so that both end contours avoid zero. In the $(t,s)$ real parameter strip set
\[
 c_s=sc,\quad h=\sqrt{(.8t)^2+(c_s-.6t)^2},\qquad z=(c_s-.6t)/h .
\]
For constant matter $c_s$, the diagonal amplitude is $a_0^{\rm flat}=\cos h-iz\sin h$. Write $\delta=s(V-c)$ and $L=\|\delta\|_1\le1/2$ (variance bound for a variable in $[1,2]$). Duhamel expansion through first order gives
\[
 a_{sV}=a_0^{\rm flat}
 -i(1-z^2)\int_0^1\delta(x)\cos((2x-1)h)\,dx+\mathcal E,
 \qquad |\mathcal E|\le L^2/2 . \tag{3}
\]
Indeed the part of $Z$ parallel to the constant Hamiltonian integrates to zero. Its perpendicular part anticommutes with that Hamiltonian, has 11 entry $1-z^2$ and its product with the unit Hamiltonian has zero 11 entry. The twice iterated integral has unitary factors and ordered simplex weight $L^2/2$.

The even part $(\delta(x)+\delta(1-x))/2$ has mean zero and oscillation at most $1/2$, since its variation on the left half is at most half the total variation of $sV$. Its $L^2$ norm is at most $1/4$. Hence the integral in (3) is at most
\[
 \tfrac14\sqrt{\tfrac12+1/(4h)}
\]
in absolute value by integrating the squared cosine.

**Localization.** If $a_{sV}=w$, then $|\cos h|\le .126$, $|\sin h|>.992$ (since $1-.126^2>.992^2$). Thus $1.44<h<1.70$ or $h>4.58$. In the latter case (3) gives $|z|<.316$, forcing $t>0$ since for $t\le0$ one has $z\ge.6$ away from the origin. Consequently
\[
 c_s=h\,g(z),\qquad g(z)=z+.75\sqrt{1-z^2}.
\]
Here $g$ is increasing on $[-.36,.36]$. We get $c\ge c_s>4.58g(-.316)>1.80$. Now $L\le 2(2-c)(c-1)\le.32$ by the chord bound on $|V-c|$. Repeating (3) gives $|z|<.241$ and $c_s>4.58g(-.241)>2$, impossible. In the first band (3) gives $|z|<.36$, again $t>0$. The origin has $a=1$.

**Counting.** All zeros of the real two-variable map $a_{sV}(t)-w$ inside the strip lie in the image of
\[
 1.44\le h\le1.70,\quad -.36\le z\le .36,\quad h g(z)\le c,
 \qquad (t,s)=\left(h\sqrt{1-z^2}/.8,\ h g(z)/c\right).
 \tag{4}
\]
This coordinate change is one-to-one with nonzero Jacobian. The lower edge is uncut since $1.70g(-.36)<1$. On it the imaginary part of $a_{sV}-w$ is strictly positive by (3), using $\sin h>.991$ throughout (4). On the vertical sides $h=1.44,1.70$ the real part is strictly positive and strictly negative respectively by (3). On the top, either $z=.36$ or $s=1$, the real part is strictly decreasing as $h$ increases.

To verify the last assertion, compare the derivatives of the true and flat propagators. For fixed $s$, the $t$ derivatives differ in norm by at most $L$. Indeed each inserts $-iM$ at a point, and telescoping the surrounding propagators costs at most the sum of the two subinterval $L^1$ perturbations. Also
\[
 \partial_t h=.8\sqrt{1-z^2}-.6z>.53
\]
in (4). Hence at fixed $s$ the error in the $h$ derivative is at most $.5/.53<.991$. At fixed $z$ the true and flat Hamiltonians are proportional to $h$. Insert the derivative of the flat Hamiltonian (norm one) and bound the additional derivative of the perturbation by $L/h$ in integrated norm. The error is at most $.5(1+1/1.44)<.991$ here too. The flat real derivative is $-\sin h$. The two portions join continuously.

Thus the boundary winds at most once in absolute value, by counting crossings of the downward imaginary ray. This winding up to sign is the change of the lower-half-plane zero count. Indeed truncate at a sufficiently large lower semicircle, where (1) excludes zeros uniformly in $s$. The two argument-principle contours at $s=0,1$ differ by the real-axis strip boundary, as the semicircle homotopy cancels the two vertical end segments. The strip boundary can be replaced by (4) by excision since there are no zeros outside it or on either boundary. No transversality of the interior crossings is assumed. At $s=0$ the leading term is exact and dominates $w$. Thus the lower-half-plane count at $s=1$ is at most one. Letting $w\to0$ and using small circles around any interior zeros proves the same for $a_V$ itself, with multiplicity.

## 3. Removing the last possible phase ambiguity of $a$

Divide $a_V$ by $B_\xi(t)=(t-\xi)/(t-\bar\xi)$ if it has a lower-half-plane zero $\xi$, and use $B=1$ otherwise. Do the same for $W$. The quotient of the resulting functions and its reciprocal are analytic in the lower half-plane and continuous up to its boundary, with removable singularities at common real zeros because the moduli agree. They have boundary modulus one and tend uniformly to one at infinity by (1) and the equal means. The maximum principle on expanding half-disks gives equality of the two divided functions.

The original amplitudes also have identical value $e^{-ic}$ and logarithmic derivative $.6i$ at zero, by differentiating the propagation at $t=0$ (the off-diagonal insertion does not contribute). The factors $B$ must therefore agree in value and logarithmic derivative there. For an interior zero these data are $\xi/\bar\xi$ and $-1/\xi+1/\bar\xi$. They determine its direction in the open lower half-plane and its modulus, and the value is never one. This proves part 1.

## 4. A symmetric profile has a real transition zero set

If $V=V^R$, then $U(1,t)$ is symmetric by transposing the ordered series. By unitarity and determinant one, $i b_V$ is real for real $t$. At zero its derivative is
\[
 .8\int_0^1\cos(2\int_0^xV-c)\,dx>0 .
\]
Indeed the argument runs from $-c$ to $c$ with density $dx/dy$ between $1/4$ and $1/2$. For $c\le\pi/2$ positivity is immediate, and for $\pi/2<c\le2$ the integral is at least $1/2-(1-\sin c)>0$.

For $j\ge1$ put $h_j=(j+1/2)\pi$ and
\[
 t_j^\pm=.6c\pm\sqrt{h_j^2-.64c^2}.
\]
At each such point $i b_V$ has the sign of $.8t_j^\pm(-1)^j/h_j$. In fact the flat value has modulus at least
$.8\sqrt{1-(1.6/h_1)^2}-.96/h_1>.5$, and the perturbation is bounded by $L\le.5$. Hence there are at least $n$ zeros on each side of zero up to $t_n^\pm$ (one before the first marker and one in each successive gap), plus zero itself.

Take rectangles centered at $.6c$ with both half-width and half-height $h_n$. The markers are inside. On the boundary $|\sin(t-.6c)|$ is bounded below by a fixed positive multiple of $e^{|\Im t|}$ for large $n$. By (1) and Rouché there are exactly $2n+1$ zeros with multiplicity. Thus all are real and simple.

When the two profiles have equal data, common real zeros of $b$ have identical multiplicities. Off the line the zeros of $b b^\#$ give conjugate pairs with their total multiplicities. If $b_V$ has at most one nonreal zero, either $b_W$ or $-b_W^\#$ has precisely the zeros of $b_V$. The latter amplitude is that for reversed $W$ by transposition. Divide the matching functions. The quotient is entire and tends uniformly to one on the preceding rectangles by (1), so is identically one. In the all-real case we can take $W$ without reversal.

## 5. Full transfer data determine the potential

For completeness we give a direct argument avoiding inverse-scattering hypotheses. Knowing $a,b$ determines the matrix on the real axis by $SU(2)$. With (2), equality of endpoint matrices gives, by differentiating $F_W^*F_V$ in position at real $t$,
\[
 0=\int_0^1 (V-W)(x)\,[F_W(x,t)^*D F_V(x,t)]_{12}\,dx .
\]
The bracket is
\[
 .8 e^{2itx-.6i\int_0^x(V+W)}
   +\int_{-2x}^{2x}G(x,u)e^{itu}\,du .
\]
Here $G$ is bounded because the remaining terms are translates or convolutions of the bounded densities in (2) with integration lengths at most two. Fourier uniqueness on $0<u<2$ yields
\[
 .4 |V-W|(u/2)\le \|G\|_\infty\int_{u/2}^1 |V-W|(x)\,dx
\]
a.e. Backward Grönwall gives equality of the profiles. This proves parts 2 and 3.

## Remaining issue

For a general asymmetric profile there can be many prospective assignments of the nonreal zeros of $b b^\#$ to $b$. The survival amplitude is fixed by part 1. Showing that only the original and fully reflected assignments can arise from a real scalar matter profile, or realizing a different assignment by such a profile, remains open here. All continuation arguments concern exact data. There is no claim of numerical stability on a band.
