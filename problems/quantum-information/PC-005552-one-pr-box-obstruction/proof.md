# An 18-by-10 obstruction to simulating entangled qubits with one PR box

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## PC-005552 • Extended exclusion interval

**Theorem.** Exact simulation of all local binary projective measurements on $\cos\theta\,|00\rangle+\sin\theta\,|11\rangle$ requires more than one PR box, even with arbitrary shared randomness, for

$$
 0<\theta\le \tfrac12\arccos(223/500).
$$

The upper endpoint is about $0.554$ radians. [Brunner, Gisin and Scarani, Sec. IV A](https://arxiv.org/pdf/quant-ph/0412109#page=5) give a four-by-three test with a numerically estimated endpoint around $\pi/7.8$. Here the violation holds on an entire certified interval. Angles closer to $\pi/4$ remain open.

## 1. Inequality

Use sign outputs. Let $i$ run over $\mathbb Z/9\mathbb Z$. Alice has settings $A_i,C_i$ and Bob has $B_i$ plus a pole setting $Z$. Brackets denote linear combinations of measured correlations and marginals. In particular $\langle A_i(1+Z)\rangle$ means $\langle A_i\rangle+\langle A_i Z\rangle$.

$$
 \begin{aligned}
 L={}&5\langle Z\rangle-\sum_i\langle B_i\rangle\\
 &+\sum_i\langle A_i(1+Z-B_{i-1}-B_{i+1})\rangle\\
 &+\sum_i\langle C_i(1+B_{i-1}-B_i+B_{i+1})\rangle.
 \end{aligned}
 \tag{1}
$$

**One-box bound.** $L\le 50$ and the bound is attained.

Condition on the parties' random tapes, including any private coins. A setting either returns a constant sign, or feeds a bit to the box and multiplies the returned sign by a fixed sign. This lists every Boolean output function of the local box bit. A skipped call can be padded by a call with ignored output. Bob thus has six types per setting. Encode them as $\pm e_d,\pm e_0,\pm e_1$ on three distinct coordinate axes, corresponding to deterministic output or active input 0 or 1. Write $m(b)=b_d$.

For an Alice row with marginal coefficient 1 and coefficients $\lambda_j$ on correlations with Bob types $b_j$, put $f=e_d+\sum_j\lambda_j b_j$. Its best score is

$$
 U(f)=\max\{|f_d|,\ |f_0+f_1|,\ |f_0-f_1|\}.
$$

Indeed a constant Alice output sees only Bob's deterministic terms. An active output sees only Bob's active terms. For Alice input $u$ and Bob input $v$ their box signs have product $(-1)^{uv}$. Alice can take either overall sign, giving the formula. The rows optimize independently once Bob's types are fixed.

For fixed pole type $z$ the contribution centered on consecutive types $i,j,k$ is

$$
 W_z(i,j,k)=-m(j)+U(e_d+z-i-k)+U(e_d+i-j+k).
$$

Thus the desired maximum is $5m(z)$ plus the maximum weight of a length-nine closed walk on the 36 ordered pairs, where $(i,j)\to(j,k)$ has weight $W_z(i,j,k)$. The cyclic word of Bob types and the closed walk give each other by reading the middle type. To evaluate this small integer maximum, start with value 0 on one pair and $-\infty$ elsewhere. Repeat nine times

$$
 D_{r+1}(j,k)=\max_i\{D_r(i,j)+W_z(i,j,k)\}.
$$

Read the final value at the starting pair and maximize over all 36 starts. Including the pole contribution gives

| Pole type | $+e_d$ | $-e_d$ | $+e_0$ | $-e_0$ | $+e_1$ | $-e_1$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Maximum | 50 | 40 | 50 | 50 | 50 | 50 |

The attached integer calculation implements exactly this recurrence. The all-constant strategy $Z=+1$, $B_i=-1$, $A_i=+1$ attains 50 with either sign for each $C_i$. Convex mixing leaves the upper bound valid.

## 2. Quantum strategy

Put $c=\cos(2\theta)$, $s=\sin(2\theta)$, $t=(1+4c)/5$, $D=s\sqrt{1-t^2}$ and $K=2\cos(\pi/9)$. Let $\hat z$ denote the vertical unit vector. Bob uses $\hat z$ for $Z$ and the nine directions

$$
 b_i=(\sqrt{1-t^2}\cos(8\pi i/9),
      \sqrt{1-t^2}\sin(8\pi i/9),-t).
$$

The state has reduced Bloch vectors $c\hat z$ and correlation matrix $T=\mathrm{diag}(s,-s,1)$. For $A_i,C_i$ use the unit vectors pointing along

$$
 c\hat z+T(\hat z-b_{i-1}-b_{i+1}),\qquad
 c\hat z+T(b_{i-1}-b_i+b_{i+1}),
$$

respectively. These vectors are nonzero on the claimed interval. The transverse components of $b_{i-1}+b_{i+1}$ are $-K$ times those of $b_i$. The quantum value of (1) therefore equals

$$
 Q=5c+9ct+
 9\sqrt{(1+c+2t)^2+K^2D^2}
 +9\sqrt{(c-t)^2+(1+K)^2D^2}.
 \tag{2}
$$

## 3. Strict violation uniformly up to the product limit

Take $y=1-c\in(0,277/500]$ and $a=4/5$. Then $t=1-ay$, $D^2=y^2B(y)$ where $B(y)=a(2-y)(2-ay)$, and $1+c+2t=A(y)=4-(1+2a)y$. Both $A,B$ are positive and decreasing on the closed interval starting at 0. Replace $K$ in (2) by $k=187938/100000$ to obtain a lower bound $Q_k$. Indeed $K^3-3K=1$ by the triple-angle identity, while $k^3-3k<1$ and $K,k>1$.

Rationalizing the first radical gives the continuous expression

$$
 \frac{Q_k-50}{9y}
 =-2-3a-\frac59+ay+
 \frac{k^2 y B(y)}{A(y)+\sqrt{A(y)^2+k^2y^2 B(y)}}+
 \sqrt{(1-a)^2+(1+k)^2B(y)}.
 \tag{3}
$$

Dividing out $y$ avoids any loss of the strict sign as $\theta$ tends to zero. At $y=0$ the right hand side denotes the continuous extension only.

For clarity, the complete rational verification rule for (3) is as follows. Split $[0,277/500]$ into 16384 equal closed intervals $[l,r]$. In (3) replace the positive linear term by $al$, the fraction by

$$
 \frac{k^2 l B(r)}{A(l)+\sqrt{A(l)^2+k^2r^2 B(l)}}
$$

and the final radical by its value at $r$. These are lower bounds by positivity and monotonicity. For a rational $x\ge0$, define $u(x)=10^{-10}\lfloor\sqrt{\lfloor10^{20}x\rfloor}\rfloor$. Round the denominator radical up using $u(x)+10^{-10}$ and the final radical down using $u(x)$. The minimum of the resulting rational lower bounds is at least $353/10^6$ as checked by integer square roots in the verifier.

It follows that $Q-50\ge 9(1-c)\cdot353/10^6>0$ throughout the claimed interval. Thus one box fails on the displayed finite test and consequently on the continuum of directions. The strict inequality vanishes in the product limit as it must.
