# PC-11578 | Power saving by stopping before the cusp loses separation

**Theorem.** For every surface in PC-11578 there are $\sigma<1/2$ and $\eta>0$ for which the unit-window count in the question is $O_X(T^{\delta-\eta})$, with multiplicity. The constants need not be uniform in $w$.

The input is [Naud, Pohl and Soares (NPS), formula (3), Propositions 2.1–2.2 and the finite-index reduction after Theorem 1.1](https://arxiv.org/pdf/1810.04489). We replace their operator by a finite stopped sum plus a **single** cusp tail with a prefix multiplier. Branches of the finite sum have enough separation for a square-sum bound. The cusp tail need not have small norm, but uses so few input coordinates to polynomial accuracy that it costs a smaller power in the logarithmic determinant.

## 1. Setup and real intervals

Put $I=[-1,1]$, $\phi_n(z)=-1/(z+nw)$ for $n\in\mathbb Z\setminus\{0\}$, $K=\Lambda(\Gamma_w)\cap(-1,1)$, $\Omega_h=K+D(0,h)$, $h=T^{-1}$. Here $1/2<\delta<1$ and $|\Omega_h|\le C h^{2-\delta}$. On the Bergman space $\mathcal H_h=A^2(\Omega_h;V)$ use

$$
 L_s=\sum_n L_{n,s},\qquad L_{n,s} f(z)=\phi_n'(z)^s U_n f(\phi_n z)
$$

with logarithms real on $I$. The $U_n$ are the unitary matrices of the induced finite permutation twist in NPS, periodic in $n$. Initially $\Re s>1/2$. Then $\det(1-L_s)=Z_X(s)$. Off the real axis resonance multiplicities are given by the zeta zeros, see [Borthwick–Judge–Perry](https://arxiv.org/abs/math/0310364). We give the continuation needed below explicitly.

For a word $u$ let $L_u$ denote the product in written order, and $d_u$ the maximum on $I$ of the derivative of its argument map $\phi_u$ (composition in reverse order), with $d_\varnothing=1$. Each generator maps $I$ into $I$ with derivative at most $(w-1)^{-2}<1$, and maps $K$ into $K$. These maps are uniformly contracting by some $q<1$ on a fixed thin complex neighborhood of $I$. The logarithmic derivatives of the individual derivative weights have uniformly bounded first derivative there, so the chain rule and geometric summation give bounded distortion for every word. In particular

$$
 c\,d_u d_v\le d_{uv}\le d_u d_v,\qquad d_n\asymp |n|^{-2}.
$$

For a fixed $r_0>1$ sufficiently close to one, all nonempty words map $\Omega_{r_0 h}$ into $\Omega_{\rho h}$ for $\rho=r_0q<1$. For $|\Im s-T|\le C_0$ and $\Re s$ in a fixed bounded interval, all weights there have norm $\le C d_u^{\Re s}$ since the lifted argument of the derivative is $O(h)$.

There is $p<1$, $p>1/2$, such that

$$
 \sum_{u}d_u^p<\infty . \tag{1}
$$

Indeed the disjoint intervals $\phi_n I$ omit a fixed open subinterval of $I$. By bounded distortion the descendants obtained by putting these intervals inside any outer word omit a uniform fraction of its length. Thus $\sum_{|u|=k} d_u$ decays exponentially. Choose a level with sum less than one. Its $p$-sum is continuous near one by $d_n\ll n^{-2}$ and submultiplicativity. The strict inequality persists at some $p<1$, and grouping into blocks proves (1).

Distinct equal-depth words with $d_u,d_v\ge D$ have image intervals separated by $\gg D$. For the first differing maps after removing the common outer composition, the gap between $\phi_n I,\phi_m I$ is at least a constant times the larger of their lengths. This follows from the endpoints $-1/(nw\pm1)$ and $w>2$, using the adjacent gap on the side of the larger interval. Apply the common outer map with bounded distortion. Descending farther can only shrink the intervals.

## 2. Stopping and factorization

Choose

$$
 1-\delta<a<1/2,\qquad 0<b<1-2a,\qquad N=\lfloor T^a\rfloor .
$$

Use words in $0<|n|\le N$. Start with the empty word, continue while $d_u>T^{-b}$, and stop on first reaching $d_u\le T^{-b}$. Let $\mathcal I$ denote internal words and $\mathcal G$ the stopped leaves. Depth is $O(\log T)$ by contraction. Write

$$
 P_s=\sum_{\mathcal I}L_u,\quad G_s=\sum_{\mathcal G}L_u,\quad
 B_s=\sum_{|n|>N} L_{n,s},\quad A_s=G_s+P_sB_s .
$$

Expanding each internal node gives

$$
 1-A_s=P_s(1-L_s),\qquad
 \det(1-A_s)=\det(P_s) Z_X(s). \tag{2}
$$

Indeed $P_s$ is identity plus trace class. As proved in Section 4, the tail $B_s$ continues as a trace-class operator holomorphically on $\{\Re s>0\}\setminus\{1/2\}$ (excluding the simple pole at $s=1/2$), so the identities in (2) extend holomorphically to $\{\Re s>0\}\setminus\{1/2\}$. Thus every desired zero in that region (in particular in the high-frequency rectangle for large $T$) is counted at least with its original order. Word order matters here. The stopping test concerns successively appended operators, whereas interval separation is used only **within each depth**.

## 3. The good leaves

Fix $p/2<\sigma_0<1/2$ and work on any fixed bounded rectangle translated up by $iT$, with left edge $\Re s=\sigma_0$. Constants may depend on that rectangle. Each good leaf satisfies

$$
 T^{-b}\ge d_u\gg T^{-b-2a}\gg h .
$$

At fixed depth and fixed $z\in\Omega_{r_0h}$, the evaluation points $\phi_u z$ therefore have disjoint disks of radius $c_0 h$ inside $\Omega_h$ for a small fixed $c_0>0$. The real separation estimate applies since moving to $z$ from a nearby real point changes each image by $O(h)$. The mean-value bound gives

$$
 \sum_u\|f(\phi_u z)\|^2\le C h^{-2}\|f\|^2_{\mathcal H_h}
$$

at that depth. Cauchy–Schwarz bounds the norm squared of the weighted evaluation functional by $C h^{-2}\sum_u d_u^{2\sigma_0}$. Its Hilbert–Schmidt norm squared costs at most the same bound times $\dim V$. Integrate over $\Omega_{r_0h}$ and sum depths by Cauchy–Schwarz. By (1),

$$
 \|G_s:\mathcal H_h\to\mathcal H_{r_0h}\|_{\rm HS}^2
 \le C T^\delta\log T\, T^{-b(2\sigma_0-p)} .
$$

Restriction from the larger space to the smaller domain has squared Hilbert–Schmidt norm $O(T^\delta)$ by the disk mean-value inequality and the area bound. Factoring through this restriction gives

$$
 \|G_s\|_1\ll T^{\delta-b(2\sigma_0-p)/2}\sqrt{\log T}. \tag{3}
$$

We use $\|\cdot\|_1$ for trace norm. The same one-word argument gives $\|L_u\|_1\ll T^\delta d_u^{\Re s}$ for nonempty words. By (1) the number of internal nodes is $O(T^{bp})$, so $\|P_s\|$ is polynomial.

## 4. The long digit costs rank, not one rank per prefix

We detail both the continuation and approximation. On the larger output domain all tail arguments are in $\Omega_{\rho h}$ with real part of modulus $\le C/N$. Subtract $f(0)$ in every term. The coefficient of $f(0)$ continues holomorphically to $\{\Re s>0\}\setminus\{1/2\}$ with polynomial sup norm on the high-frequency rectangle for large $T$. Indeed replace the weights by $(|n|w)^{-2s}U_n$. Since $U_n$ is periodic in $n$ of some fixed period $q\ge 1$, splitting $n>N$ and $n<-N$ into residue classes $|n|=qm+r$ ($1\le r\le q$) expresses this sum as a finite linear combination of Hurwitz zeta functions $(qw)^{-2s}\zeta(2s,r/q)$ minus finite initial sums. For any integer $M\ge 1$ and $\Re s>1/2$, comparing $\sum_{m\ge M}(m+r/q)^{-2s}$ to $\int_M^\infty (x+r/q)^{-2s}\,dx$ by integration by parts yields

$$
 \zeta(2s,r/q)
 =\sum_{m=0}^{M-1}\left(m+\frac{r}{q}\right)^{-2s}
 +\frac{(M+r/q)^{1-2s}}{2s-1}
 +2s\int_M^\infty (1-\{x\})\left(x+\frac{r}{q}\right)^{-2s-1}\,dx,
$$

where $\{x\}=x-\lfloor x\rfloor$. The finite initial sum is entire, the error integral converges locally uniformly (hence holomorphically) on $\{\Re s>0\}$ with modulus bounded by $\int_M^\infty |2s|(x+r/q)^{-2\Re s-1}\,dx=\frac{|s|}{\Re s}(M+r/q)^{-2\Re s}$, and the integrated term $(M+r/q)^{1-2s}/(2s-1)$ contributes a simple pole at $s=1/2$ and is holomorphic on $\mathbb{C}\setminus\{1/2\}$. Thus each $\zeta(2s,r/q)$ continues holomorphically to $\{\Re s>0\}\setminus\{1/2\}$. Taking $M=\lceil|2s|\rceil+1$ gives polynomial strip bounds on the high-frequency rectangle for large $T$, since $|\Im s-T|\le C_0$ keeps $|2s-1|\gg T$ bounded away from the simple pole at $s=1/2$. The weight differences $\phi_n'(z)^s-(|n|w)^{-2s}$ are $O((1+|s|)|n|^{-2\Re s-1})$ by integrating in $z$ from zero along the segment $[0,z]$ (using $\phi_n'(z)^s=(|n|w+\operatorname{sgn}(n)z)^{-2s}$ and $|\Im z|\le r_0 h$), so their sum converges absolutely and locally uniformly on all of $\{\Re s>0\}$.

The subtracted sum $\sum_{|n|>N}\phi_n'(z)^s U_n(f(\phi_n z)-f(0))$ also converges locally uniformly on $\{\Re s>0\}$. Up to $|n|\le C_1/h$ use the disk value estimate. Beyond this, the segment from zero to $\phi_n z$ lies in $D(0,\rho h)$ by choosing $C_1$ large ($0\in K$). Use the derivative estimate $O(h^{-2}\|f\|)$ and $|\phi_n z|\ll |n|^{-1}$. This gives a polynomial bound into $\mathcal H_{r_0h}$.

More precisely, cover the target region just described, including $D(0,\rho h)$, by $O(1+T/N)$ disks of radius $c_1 h$ centered in $\Omega_{\rho h}$ with quadruple disks in $\Omega_h$. This follows by packing a rectangle of width $O(1/N)$ and height $O(h)$. Impose the vanishing of the first $k$ Taylor coefficients at each center, including zero as an extra center. On the resulting subspace the preceding value and derivative estimates improve by $O(2^{-k})$, by the Taylor series on concentric larger disks. Its codimension is $O(k T^{1-a})$. Thus singular values of $B_s$ into the larger space after that index are bounded by $C T^C2^{-k}$, uniformly for all $k\ge1$. Composing the Hilbert–Schmidt map into the larger space with the Hilbert–Schmidt restriction (together with the finite-rank $f(0)$-term continued above) shows that the trace-class continuation of $B_s$—and hence of $A_s=G_s+P_s B_s$ and the determinant factorization (2)—holds holomorphically on $\{\Re s>0\}\setminus\{1/2\}$. For all sufficiently large $T$, this punctured half-plane $\{\Re s>0\}\setminus\{1/2\}$ contains both the high-frequency rectangle and the fixed-radius Jensen disk centered at $S+iT$ in Section 5.

Taking $k$ a sufficiently large multiple of $\log T$ and summing the geometric singular value tail shows that $P_sB_s$ is a rank $O(T^{1-a}\log T)$ operator of polynomial norm plus an operator of trace norm $\le1$. The one multiplier $P_s$ acts after the long digit operator. No factor counting all prefixes enters the rank.

By the singular-value product bound for determinants and the rank perturbation inequality $s_{j+r}(D+F)\le s_j(D)$ for $\operatorname{rank}F\le r$, equations (2)–(3) give

$$
 \log|\det(1-A_s)|
 \le C\big(T^{1-a}\log^2 T+
       T^{\delta-b(2\sigma_0-p)/2}\sqrt{\log T}+1\big)
 = O(T^{\delta-\eta})
$$

for some $\eta>0$. Only a pointwise rank approximation is used for this bound. The determinant itself is holomorphic.

## 5. Center and counting

At $s=S+iT$ choose $S$ large and fixed. The one-word bounds and (1) give $\|G_s\|_1\ll_S T^\delta T^{-b(S-p)}$, $\|P_s\|\ll_S 1+T^\delta$, and $\|B_s\|_1\ll_S T^\delta N^{1-2S}$ by absolute summation. Thus $\|A_s\|_1=o(1)$ and the determinant at the center tends to one.

Take $\sigma_0<\sigma<1/2$. Increase $S$ so $\sqrt{(S-\sigma)^2+1}<S-\sigma_0$. A disk centered there of the former radius contains the desired rectangle up to $\Re s=1$ (there are no further high zeros by the Euler product). Use a slightly larger inner radius and a still larger outer radius below $S-\sigma_0$, both fixed. Jensen's formula and (2) give the asserted bound with multiplicities.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [redacted session record](trace/session_trajectory_redacted.jsonl) and [research log](trace/log.md).
