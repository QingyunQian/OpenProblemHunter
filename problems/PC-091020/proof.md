# Arbitrary-mask escape down to 51 percent by first-passage coupling

Let $1/2<c<3/4$, $q=1-c$, $b=a/c$ and assume the strict reinforcement condition of [#9140](https://github.com/OpenRSI-Foundation/physics-commons/issues/9140). I prove escape for **every** deterministic array with $k_n/n\to c$ provided
$$
 -\log q>\log b-1+2/b . \tag{1}
$$
This covers all the requested $a$ for $0.51\le c<0.75$, including $(0.60,0.85)$. It does not cover the entire open strip.

I use the deterministic response, subset estimate and innovation argument from [Zhang and Cui, ``3–8](https://github.com/DelicateNorman/majority-memory/blob/2e06149adefa9ec2960ca77488463b576cc80ac3/proof.md). The new ingredient is a coupling of **stopped** backward kernels. It removes their requirement of more than half the *weight* in each sampling set and separates two growth exponents.

## 1. A small exponent suffices for deterministic regularity

Here $1<b<2$. Write $s=\sqrt q$. At the lower endpoint $b_*=1/[2(1-s)]$, the margin in (1) is
$\log(2(1-s)/s^2)+4s-3$. It decreases on $[1/2,0.7]$ since $1/(1-s)+2/s>4$. At 0.7 it is $\log(60/49)-1/5>0$ by $\log x\ge2(x-1)/(x+1)$ for $x\ge1$. Increasing $b$ toward two only improves the margin.

Put $K(d,B)=B((1-d)/(B-d))^{1-d}$. Since $K(0,b)=1$ and $\partial_d\log K(0,b)=\log b-1+1/b$, (1) implies
$$
 b(1-K(d,B)q^d)>d
$$
for some small $d>0$ and then some $B>b$ by continuity. Set $z_i=1$ for $i\le N$ and $z_{n+1}=(a/k_n)\sum_{i\in A_n}z_i$ afterwards, with $N$ sufficiently large. Write $Z_n=\sum_{i\le n} z_i$. Then
$$
 d\le nz_{n+1}/Z_n\le B,\qquad
 z(I)/Z_n\le K(d,B)(|I|/n)^d\quad (I\subset[1,n]), \tag{2}
$$
where $z(I)$ denotes the sum. For clarity, the subset induction of `3 works for $0<d<1$. For an old set divide by $1+d/n\ge(1+1/n)^d$. For a set adding the new index to $l$ old ones, use $1+B/n\le(1+1/n)^B$ on its complement. The needed inequality follows because $(n+t)^B[K((l+t)/(n+t))^d-1]$ is nondecreasing: with $x=(l+t)/(n+t)$ its derivative has the sign of $Kx^{d-1}[d+(B-d)x]-B\ge0$ by the defining maximum for $K$. The omitted set bound now gives the next lower ratio, and $an/k_n<B$ gives the upper one. Initial uniform weights satisfy the subset bound. In particular $Z_u/Z_v$ lies between constant multiples bounding it below by $(u/v)^B$ and above by $(u/v)^d$ for $N\le u\le v$.

Separately, $Z_n\gtrsim n^\tau$ for some $\tau>1/2$. Indeed choose $\tau<1$ just above half with $b(1-q^\tau)/\tau>1$ using the strict condition on $a$. A sufficiently small multiple of $i^{\tau-1}$ is a subsolution: the smallest allowed sum is on the most recent $k_n$ indices, and the ratio of the update to the proposed next value tends there to $b(1-q^\tau)/\tau$. Start below the finitely many initial positive values. This second exponent will control the noise series.

## 2. The cut lemma

For $i>N$ jump backwards from $i$ to $r\in A_{i-1}$ with probability $z_r/z(A_{i-1})$. Stop at the first index at most $l$, $l$ large. Denote the hitting distribution from $i>l$ by $\pi_{i,l}$. There are uniform constants $C,\kappa>0$ such that
$$
 \pi_{i,l}(D)\le C z(D)/Z_l,\qquad
 |D|\ge l/2\ \Longrightarrow\ \pi_{i,l}(D)\ge\kappa
 \quad(D\subset[1,l]). \tag{3}
$$

Choose $1<r_0<1.1$ sufficiently close to one. Partition $(l,\infty)$ into intervals $(m,m']$ with $m'=\lfloor r_0 m\rfloor$, starting at $l$. At any state $j$ in an interval there are at least $(1/2+\delta)m$ allowed parents at most $m$ for some fixed $\delta>0$: at most $j-1-m$ are above $m$, so use $m-(1-c+o(1))(j-1)$. Conditional on exiting this interval in the next jump the distribution is the $z$-weighted law on these eligible parents. The same exit bounds hold at random exit by mixing over the last state. Every interval visited is exited once.

Any subset of $[1,m]$ with at least $\delta m$ elements carries at least $\eta Z_m$ for fixed $\eta>0$. Discard indices below $\delta m/2$ and use both ratio bounds (2) on the others. Thus an exit hits a particular $D\subset[1,l]$ with probability at most $z(D)/(\eta Z_m)$. Sum over intervals, including possibly skipped ones as upper bounds. Since $Z_l/Z_m\lesssim(l/m)^d$ and endpoints grow geometrically this gives the first inequality.

For the second let $B_l=[1,l]\setminus D$. Even after deleting $B_l$ there are at least $\delta m$ eligible exit parents, so the conditional chance of avoiding $B_l$ at each exit is at least $\eta$. It is also at least $1-C_0(l/m)^d$. The probability of avoiding $B_l$ all the way down is bounded below by the product over all intervals of the larger of these bounds, uniformly positive by the geometric series (take $m\ge l[(1+r_0)/2]^j$ at level $j$). This product bound follows by downward induction over visited or skipped levels. Avoiding $B_l$ means the terminal state lies in $D$, proving (3).

Consequently any two hitting laws have common mass at least $\kappa$: for every cut set either it or its complement has at least half the labels, so their difference in probability is at most $1-\kappa$ in absolute value. Also each law puts at most $C'(u/l)^d$ on $[1,u]$ by (2).

## 3. Quantitative forgetting

For an arbitrary deterministic homogeneous response $h_i$ following the same recursion after index $j\ge N$, enlarge $N$ in the cut estimates if needed. The ratios $y_i=h_i/z_i$ are harmonic for the backward jumps. Write $D_t=\sup_{r,s>t}|y_r-y_s|$ and $H=\max_{r\le j}|y_r|$. All values are bounded by $H$.

For $n\ge 3j$ stop two starts greater than $n$ at $l=\lfloor n/2\rfloor$ and maximally couple the two laws. Call the terminal indices $U,V$ and put $M=\min(U,V)$. On a match there is no difference. Otherwise use $D_{M-1}$. Uniformly
$$
 \mathbb E[{\bf1}_{U\ne V}((n+1)/M)^\gamma]\le
 1-\kappa+C_1\gamma/(d-\gamma)<1
$$
for some $\gamma\in(0,d)$. Indeed integrate the tail of $(n+1)/M$ above 1 using $\Pr((n+1)/M>x)\le C_1 x^{-d}$ by (3). Induction on $n$, including the trivial bound for $0\le n<3j$, proves $D_n\le C H(j/(n+1))^\gamma$. This proves convergence of the ratios to a constant. The $z$-weighted means have the same limit with error $O(H(j/n)^\gamma)$, by summing on dyadic intervals using $Z_u/Z_n\lesssim(u/n)^d$ and $\gamma<d$.

## 4. Stochastic conclusion

Let $h^{(j)}$ be the unit impulse at $j$ with zero earlier entries and the walk's linear recursion later, and $w_{nj}=\sum_{i\le n}h^{(j)}_i/Z_n$, zero for $j>n$. For $j$ sufficiently large the harmonic formula and the first bound (3) give $h^{(j)}_i/z_i=\pi_{i,j}(\{j\})/z_j\le C/Z_j$ for $i>j$. The spike contributes $1/Z_n$. By `3 and $1/z_j\lesssim j/Z_j$ we therefore have
$$
 0\le w_{nj},w_j\le Cj^{-\tau},\qquad
 |w_{nj}-w_j|\le Cj^{1-\tau}(j/n)^\gamma,\quad j\le n ,
$$
where $w_j$ is the limit and constants absorb the finite prefix. Splitting at $j=n^\delta$ with $\delta>0$ small gives $\sum_j(w_{nj}-w_j)^2=O(n^{-\zeta})$ for some $\zeta>0$: the two bounds are $O(n^{-2\gamma+\delta(3-2\tau+2\gamma)})$ and $O(n^{-\delta(2\tau-1)})$.

Write $\xi_j=X_j-\mathbb E_{j-1} X_j$. Then $S_n/Z_n=\sum_j w_{nj}\xi_j\to Y=\sum_j w_j\xi_j$ in mean square and almost surely. The series is an $L^2$ martingale limit and the error at any fixed tolerance has summable tails by the bounded martingale difference inequality with the preceding square sum.

For completeness, following the proposal, no finite prefix exhausts $Y$. Drive the deterministic recursion to output zero through $l$ and $z_i$ afterwards. The required inputs after $l$ are $e_{n+1}=(a/k_n)z(A_n\cap[1,l])\le C Z_l/n$, hence square summable. Passing to the limit gives $\sum_{j>l} w_j e_j=1$. Thus $s_l^2=\sum_{j>l}w_j^2>0$. Conditional on the prefix the centered tail has variance at least $(1-a^2)s_l^2$ and fourth moment at most $C s_l^4$ by the same bounded-difference tails. Applying conditional Paley–Zygmund to $(Y-x)^2$ gives a uniform positive lower bound on the conditional chance of $Y\ne x$, for any fixed $x$, since the second and fourth moments include the deterministic shift $Y_l-x$. Conditional probabilities converge to their indicators, so $Y$ has no atoms. Hence $|S_n|\to\infty$ almost surely with eventual fixed sign.

The only additional parameter constraint used is (1). The proof does not decide the residual strip just above half when (1) fails.
