# Propagation near a nonthermal HMF state up to every power below one third

[PC-90622](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90622)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For the exact initial distribution and dynamics in the question we prove the stated bounded-Lipschitz convergence on |t|≤N^a for every fixed a<1/3. This includes a=1/4 and goes beyond the N^(1/8) result discussed in #5004. It does not reach N^(1/2).

## Argument

Use [the stated problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/5004), with the background of [Caglioti and Rousset](https://www.math.unipd.it/~marson/IPERPD/Caglioti.pdf). The argument keeps oscillatory time integrals throughout a finite Duhamel expansion. In particular it needs no smoothness of the empirical distribution.

Fix $0<a<1/3$ and put $T_*=N^a$, $B=\sqrt{T_*\log N/N}$. All constants may depend on a. Use
$$
 F_k(t,\eta)=N^{-1}\sum_i e^{i(k\theta_i(t)+\eta p_i(t))},\qquad
 m_k(t)=F_k(t,0).
$$
Direct differentiation gives, with $u=\eta+k(t-s)$,
$$
 F_k(t,\eta)=F_k(0,\eta+kt)
 +\tfrac12\sum_{\sigma=\pm1}\sigma\int_0^t u\,m_\sigma(s)F_{k-\sigma}(s,u)\,ds .
$$
The sign follows by writing the force as $(m_1 e^{-i\theta}-m_{-1}e^{i\theta})/(2i)$. For $0\le H\le T_*$ put
$$
 M(H)=\sup_{\lambda\in\mathbb R,\,I\subset[0,H]}
 \left|\int_I m_1(s)e^{i\lambda s}ds\right|
$$
with I any interval. This also bounds the negative mode, is continuous in H by $|m_1|\le1$, and vanishes at zero.

### Initial estimates

For each fixed K and C, with probability tending to one, the centered functions
$$
 Z_k(u)=F_k(0,u)-{\bf1}_{k=0}\widehat g(u),\qquad |k|\le K,
$$
have the same oscillatory interval norm at most $C_0 B$ on $[-CT_*,CT_*]$. Indeed for fixed interval and frequency the independent summands before centering have absolute value at most $2CT_*$ and second moment at most $2\pi\|g\|_\infty |I|$ by Plancherel in p. Bernstein's inequality gives a tail smaller than any prescribed inverse power by choosing $C_0$ large, since $T_*\log N/N=o(B)$. Use a mesh of size $N^{-4}$ in endpoints and frequency up to modulus $2N^2$. The respective Lipschitz costs are at most 2 per endpoint and $O(T_*^2)$ in frequency. Outside the mesh, on the high-probability event $\max |p_i(0)|\le N^2$, oscillatory integration gives $O(N^{-2})$ for the empirical part. For the mean use the same estimate on $|p|\le N^2$ plus $O(T_*\,\Pr(|p|>N^2))$ on the tail. Also $\sup_{|u|\le CT_*}|Z_k(u)|=o(1)$ in probability by Hoeffding on a similar mesh and the first moment bound. We only use finitely many fixed K,C per estimate.

Here $b=\sqrt{2000}$ and $\widehat g(u)=e^{-b|u|}(1+b|u|+b^2u^2/3)$, for example by differentiating the Fourier transform of $(p^2+b^2)^{-1}$ twice in $b^2$ with the normalization restored. In particular $\tfrac12\int_0^\infty u\widehat g(u)du=5/(2b^2)<1$.

### Time-order estimate

We detail the norm estimate to keep track of the cost of ordering. At fixed iteration depth J, write $s_0=t$, $k_0=k$, $k_i=k_{i-1}-\sigma_i$ and
$$
 u_i=\eta+kt-\sum_{h<i}\sigma_h s_h-k_{i-1}s_i,\qquad
 v_j=\eta+kt-\sum_{h\le j}\sigma_h s_h .
$$
The depth j initial term integrates $\prod_{i\le j}u_i m_{\sigma_i}(s_i)$ times $F_{k_j}(0,v_j)$ on $t>s_1>\cdots>s_j>0$, with signed coefficients of magnitude $2^{-j}$. The depth J remainder uses $F_{k_J}(s_J,u_J)$ instead. These identities follow by iteration with no approximation.

On the cube $[0,H]^{j+1}$ replace each order indicator in the differences of successive times by a smooth periodic step, period $8T_*$, identical outside distance $h=N^{-A}$ of the jump on the relevant range and between zero and one. Convolve a periodic half-interval indicator with a smooth nonnegative kernel supported in $[-h,h]$. The sum of absolute Fourier coefficients is $O_A(\log N)$ by the $O(1/|n|)$ bound followed by the cutoff factor $O(\min(1,(T_*/(|n|h))^2))$. The integral error is $O_J(h(1+T_*)^{2J+2})$ by the volumes of the thin strips, since every empirical factor has modulus at most one. The same estimate holds with t fixed. Choose fixed A large enough to make this $O(N^{-4})$. Thus after Fourier expansion the order costs at most $C_J(\log N)^j$ and introduces only independent frequency shifts.

Multiplication by a polynomial monomial of degree d in one time variable costs at most $2(1+T_*)^d$ on interval norms by partial integration. Every product of j phase multipliers expands into a bounded number of such separated monomials of total degree at most j for fixed k and bounded $\eta$.

### Closing the field bound

Apply this with $k=1,\eta=0$, integrating in t over any subinterval of $[0,H]$ with an arbitrary frequency. For each initial term **replace t by $v_j$**, with Jacobian one. Use a box with $|v_j|\le(J+2)T_*$ and $s_i\in[0,H]$. The t interval condition is now another interval indicator of a linear form, and the first order condition is also such an indicator. Use the same smooth construction, increasing the period to $20(J+2)T_*$. The strip error is unchanged in order by integrating in $v_j$ for these two cutoffs. Fourier expansion now separates all variables, including $v_j$. This avoids a pointwise convolution estimate which would lose time powers.

For $1\le j<J$ the fluctuation term therefore costs at most
$$
 C_J (\log N)^{j+1}T_*^j M(H)^j B+O(N^{-4}).
$$
A deterministic terminal term is present only for $k_j=0$. Then $u_j=v_j$, so one multiplier is absorbed by the integrable $v_j\widehat g(v_j)$. For $2\le j<J$ the cost is at most
$$
 C_J (\log N)^{j+1}T_*^{j-1} M(H)^j+O(N^{-4}).
$$
For the deterministic first-order term retain the original convolution $\tfrac12\int_0^t (t-s)\widehat g(t-s)m_1(s)ds$. Fubini gives the sharper bound $5M(H)/(2b^2)$, since translating a test interval and intersecting with $[0,H]$ again yields an interval.

In the remainder keep t and $s_J$ fixed before integrating over them absolutely. Expand the last empirical factor as an average over particles **at** $s_J$. Each exponential of $u_J p_i(s_J)$ just shifts the frequencies in the other $J-1$ variables, even though the shifts depend on the trajectory. Ordered terms thus cost at most
$$
 C_J(\log N)^J T_*^{J+2} M(H)^{J-1}+O(N^{-4}).
$$
The two final absolute time integrations cost $T_*^2$. All estimates are uniform in H, and no independence of the evolved particles has been used.

Choose a fixed J with $T_*^{J+2}B^{J-2}$ decaying as a negative power of N. This is possible because $T_* B$ decays as a negative power up to logarithms. On $M(H)\le4(C_0+1)B$, the preceding costs, apart from the first-order convolution, sum to $o(B)$ for this fixed J. Adding the initial free term yields
$$
 M(H)\le C_0B+5M(H)/(2b^2)+o(B).
$$
Continuity excludes a first crossing of the bootstrap bound. In particular $T_*M(T_*)=o(1)$ with high probability.

### Convergence of the measures

The same expansion at any fixed $k,\eta$ and fixed t is simpler. For each initial term of positive depth, expand the initial empirical factor into its exponentials. Without integrating in t the cost is at most $C(\log N)^j(T_*M(T_*))^j+O(N^{-4})$, uniformly up to $T_*$. The remainder costs at most $C(\log N)^J T_*^{J+1}M(T_*)^{J-1}+O(N^{-4})$ by keeping the last time fixed as before. Thus the field estimates imply convergence of each Fourier test uniformly in time to its free-streaming value. The pointwise initial uniform bound on $Z_k$ gives the specified homogeneous limit. Negative times follow by simultaneous velocity reversal and the even initial distribution.

Finally the energy is conserved with nonnegative potential, and initial energy per particle is bounded with probability tending to one by the law of large numbers. Momentum second moments are thus uniformly bounded. On this tight set convergence on a countable family of Fourier tests (integer k and rational $\eta$) implies bounded-Lipschitz convergence by compactness and uniqueness of characteristic functions. Explicitly, for a fixed tolerance cover the weakly compact set of measures with this moment bound outside the tolerance ball by finitely many open Fourier-test violations. Apply the preceding estimates to these finitely many tests. This proves the claim.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
