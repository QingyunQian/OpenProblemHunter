# The sharp full-Schmidt-number threshold for the anticommuting Pauli witness

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Result and scope for PC-006940

Put $d=2^n$, $m=2n+1$, $n\ge2$. Write $S_1,\ldots,S_m$ for the Pauli strings in the question. Thus they are Hermitian involutions and anticommute in pairs. Let $\mu(n,k)$ denote the largest adjacency eigenvalue obtainable on an induced $k$-vertex subgraph of the binary $n$-cube.

**Theorem.** For every $n\ge2$,
$$
\max_{\mathrm{SN}(\rho)\le 2^n-1}
\sum_{j=1}^{m}\operatorname{Tr}[(S_j\otimes S_j^T)\rho]
=1+2\mu(n,2^n-1)=m-2\alpha,
\qquad
\frac1\alpha=\sum_{j=1}^n\frac{\binom n j}{2j-\alpha},
\quad 0<\alpha<2.
$$

This gives the exact cutoff for witnessing the largest possible Schmidt number. Other intermediate Schmidt numbers remain outside the claim.

[Goel et al., Eq. (7) and Appendix D](https://arxiv.org/abs/2608.02439) give the computational-basis optimization. [Jiang Han, Physics Commons #7321](https://github.com/OpenRSI-Foundation/physics-commons/issues/7321) gave the singular-vector reduction and secular equation and proved the upper bound for $2\le n\le6$. The contribution here is the extension through every $n\ge7$. It uses a positive distribution on a single congruence class of signed frequencies and a uniform integral estimate. A finite range is covered by an exact integer and rational certificate.

## 1. The one-dimensional obstruction

The two sides of the equation defining $\alpha$ are strictly decreasing and increasing respectively with opposite endpoint behavior, so the root exists uniquely. A pure bipartite state vectorizes a matrix $X$ of Hilbert–Schmidt norm one and rank equal to the Schmidt rank. The witness evaluates to $\langle X,\Phi(X)\rangle$ where $\Phi(X)=\sum_j S_j X S_j$. Later we use convexity to cover mixtures.

For even $|A|$ take $T_A=i^{|A|/2}\prod_{j\in A}S_j$ with increasing indices. These are Hermitian unitaries, and conjugation by $S_j$ multiplies them by $(-1)^{1_{j\in A}}$. The distinct sign patterns imply orthogonality, so the $2^{m-1}=d^2$ matrices form a basis. The corresponding eigenvalues of $\Phi$ are $m-2|A|$.

If $X$ is singular, fix a unit vector $v$ in its kernel. Set $r_A=\langle v,T_Av\rangle$ and $X=\sum_A x_A T_A/\sqrt d$. Then $x_\varnothing=-\sum_{A\ne\varnothing}x_A r_A$. Cauchy–Schwarz gives
$$
\alpha |x_\varnothing|^2\le
\left(\alpha\sum_{A\ne\varnothing}\frac{r_A^2}{|A|-\alpha}\right)
\sum_{A\ne\varnothing}(|A|-\alpha)|x_A|^2.
$$
If the parenthesis is at most one then $\langle X,\Phi(X)\rangle\le m-2\alpha$. This argument applies directly to arbitrary complex $X$.

For $v=|0^n\rangle$, precisely the subsets consisting of complete $X,Y$ pairs contribute, with $r_A^2=1$. Indeed an incomplete pair flips its qubit, and the unpaired all-$Z$ generator cannot occur alone with complete pairs because $|A|$ is even. Hence $F_v(t)=\sum_A r_A^2t^{|A|}=(1+t^2)^n$. Equality is realized by $x_A=r_A/(|A|-\alpha)$ for nonempty $A$ and $x_\varnothing=-1/\alpha$, rescaled together to norm one. This matrix is diagonal and vanishes at $v$. On diagonal matrices the action is $I+2\operatorname{Adj}(Q_n)$, so this gives the required cube value once the upper bound is proved. Testing the normalized diagonal matrix constant off one deleted vertex and zero there gives $m-2n/(d-1)$. The same Cauchy–Schwarz bound already holds for that deleted vertex by the defining equation. Thus
$$0<\alpha\le n/(d-1).$$

## 2. A probability distribution for the even-degree enumerator

Let $H=\sum_j S_j\otimes S_j$. The summands commute and square to the identity. In the state $v\otimes v$ let $L$ be the random spectral value of $H$, an odd integer in $[-m,m]$. Expanding the product of $I+it S_j\otimes S_j$ and taking the real part gives
$$F_v(t)=\mathbb E\,F_L(t),\qquad
F_l(t)=\Re[(1+it)^{(m+l)/2}(1-it)^{(m-l)/2}].$$
The phase $i^{|A|}$ in each even term cancels the phase from squaring the unadjusted product expectation. Parseval on $|v\rangle\langle v|$ gives $F_v(1)=d$. Yet $F_l(1)=2^{m/2}\cos(l\pi/4)$ equals either $d$ or $-d$. Only $l\equiv\pm1\bmod 8$ can have positive probability. Since $F_l=F_{-l}$, replace each frequency by its unique sign with $l\equiv1\bmod 8$. Denote the resulting random integer by $l$.

For this sign, $F_l'(1)=d(m-l)/2$. On the other hand, applying the diagonalization of $\Phi$ to $|v\rangle\langle v|$ shows that
$$m-2F_v'(1)/d=\sum_j\langle v,S_jv\rangle^2.$$
The sum is at most one since $\|\sum_j a_j S_j\|=\|a\|_2$ for real $a$. Consequently $\mathbb E\,l\le1$.

Since $F_1(t)=(1+t^2)^n$, the parenthesis in Section 1 is at most one provided
$$
\mathbb E \int_0^1 \big(F_l(t)-F_1(t)\big)t^{-1-\alpha}\,dt\le0.
$$
The constant terms cancel. It suffices to find $b\ge0$ for which every allowed $l\ne1$ satisfies
$$
J_l:=\int_0^1\frac{F_l(t)-F_1(t)}{l-1}t^{-1-\alpha}\,dt
\quad\begin{cases}
\le b & l>1,\\
\ge b & l<1 .
\end{cases}\tag{1}
$$
Indeed multiplication by $l-1$ then gives the desired supporting line and averaging completes the proof.

## 3. An exact finite certificate up to $n=249$

For each allowed $l$ write $F_l-F_1=\sum_{j=1}^n c_jt^{2j}$. Put $u=n/(d-1)$ and $A_h=\sum_{j=1}^n c_j/(2j)^h$. Taylor expansion of the denominators with the geometric-series remainder gives
$$
(l-1)J_l\le B_l :=
A_1+\max(0,uA_2)+\max(0,u^2 A_3)+
\frac{(d^2+d)u^3}{8(2-u)}.
$$
Here $\sum |c_j|\le 2^{m-1}+2^n=d^2+d$ by majorizing the even coefficients by binomial coefficients. The accompanying [verify.py](verify.py) checks exactly for every $2\le n\le249$ that
$$
\max\left(\{0\}\cup\{B_l/(l-1):l>1\}\right)
\le \min\{B_l/(l-1):l<1\},
$$
with the empty minimum taken as infinity. Thus the left side works as $b$ in (1). The program generates coefficients $a_k$ of $(1+x)^{(m+l)/2}(1-x)^{(m-l)/2}$ from $a_{-1}=0,a_0=1$ by $(k+1)a_{k+1}=l a_k-(m+1-k)a_{k-1}$, obtained by differentiation. Then $[t^{2j}]F_l=(-1)^j a_{2j}$. This finite step needs no eigenvalue computation or approximation to $\alpha$.

## 4. Uniform estimate from $n=250$ on

Here $m\ge501$ and $\alpha\le1/m$ by $n(2n+1)\le2^n-1$. Take $b=2d/m^2$. Write $z=l/m$, $q=1/m$, and define
$$
f(z)=\frac{1+z}{1+z^2},\qquad
g(z)=\frac{1+3z-3z^2-z^3}{(1+z^2)^3},\qquad
D a=\frac{a(z)-a(q)}{z-q}.
$$
We claim
$$\left|\frac{m^2J_l}{2d}-Df-\frac{2}{m}Dg\right|\le\frac{600}{m^2}.\tag{2}$$

First see why this proves the needed signs. The elementary identity
$$Df-1=\frac{-(z+q)-z^2-zq-q^2-z^2q^2}{(1+z^2)(1+q^2)}$$
will be useful.

* If $z\ge9q$, then $1-Df\ge 10q$. Indeed $(z+q+z^2)/(1+z^2)$ increases for $0\le z\le1$, and substitution of $9q$ gives the bound after dividing by $1+q^2$. Also $g'(z)=3(\cos(4\theta)-\sin(4\theta))/(1+z^2)^2$ with $\theta=\arctan z$, so $Dg\le3$ on this interval. The resulting gap is at least $4q$ before the error.
* If $z=-a$ with $7q\le a\le1$, then
  $$Df-1=\frac{(a-q)(1-a)-(1+a^2)q^2}{(1+a^2)(1+q^2)}.$$
  For $a\le1/2$ this exceeds $2q$ and $Dg\ge0$, since $g(-a)\le1\le g(q)$. For $a\ge1/2$ it is at least $-q^2$, and $g(-a)\le0$ gives $Dg\ge1/(1+q)$. Thus in both cases the positive gap exceeds $600q^2$.

These cases exhaust $l\equiv1\bmod 8$ except $l=1$.

### Proof of (2)

Change variables to $y=\pi/4-\arctan t$, $0\le y\le\pi/4$, and put
$$
R(y)=\frac{\cos(ly)+\sin(ly)-\cos y-\sin y}{l-1},\qquad
w(y)=(\cos y+\sin y)^{-m}\sec(2y)\tan(\pi/4-y)^{-\alpha}.
$$
Because of the signed congruence, $J_l/(2d)=\int_0^{\pi/4}R(y)w(y)\,dy$. Differentiation in the frequency gives $|R(y)|\le\sqrt2\,y$. Replacing $w$ by $e^{-my}(1+my^2)$ and integrating up to infinity gives exactly
$$m^2\int_0^\infty R(y)e^{-my}(1+my^2)\,dy=Df+(2/m)Dg.$$
This follows by taking real parts of $(1-i)\int_0^\infty e^{-(1-iz)x}x^k\,dx$ for $k=0,2$ after $x=my$.

On $0\le y\le1/8$ write $w=e^{-my+v}$, where
$$v=m[y-\log(\cos y+\sin y)]+\log\sec(2y)-\alpha\log\tan(\pi/4-y).$$
The second derivative of the bracket is $2/(1+\sin 2y)$ between $2-4y$ and $2$, and the bracket and first derivative vanish at zero. The last two log terms before the factor $\alpha$ are bounded above by $3y^2$ and $3y$ respectively, by integrating their derivatives. Hence
$$
0\le v\le(m+3)y^2+3y/m\le my/6,\qquad
|v-my^2|\le(2/3)my^3+3y^2+3y/m.
$$
The exponential remainder satisfies
$$
|e^v-1-my^2|\le(2/3)my^3+3y^2+3y/m+
\left[(m+3)^2y^4+9y^2/m^2\right]e^{my/6}.
$$
Multiplying by $\sqrt2\,m^2 y e^{-my}$ and integrating the upper bound to infinity gives at most
$$
\frac{\sqrt2}{m^2}
\left(16+18+6+120(1+3/m)^2(6/5)^6+
54(6/5)^4/m^2\right)<590/m^2.
$$

For the original tail $y\ge1/8$ put $r=\pi/4-y$. Here $\cos y+\sin y\ge 11/10$, $\sec(2y)\le\pi/(4r)$ and $\tan(r)^{-\alpha}\le r^{-1/2}$. Since $R(\pi/4)=0$ and $|R'|\le\sqrt2(|l|+1)/|l-1|\le2$, the scaled tail is bounded by $4m^2(10/11)^m$. For the approximating integral, the scaled tail is at most
$$\sqrt2\,e^{-m/16}\int_0^\infty x(1+x^2/m)e^{-x/2}\,dx
=\sqrt2(4+96/m)e^{-m/16}.$$
Both are below $1/m^2$ at $m=501$ and remain so by monotonicity after multiplying by $m^2$. This proves (2), and hence (1). The pure-state bound extends by linearity to all mixtures in the stated Schmidt-number class.
