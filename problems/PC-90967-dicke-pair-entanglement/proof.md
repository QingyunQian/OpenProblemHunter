# Strict positivity of the complementary block and all-N Dicke witness equivalence for coherent input

Set z = q in Bostan’s normalized time. The phase derivative of order two multiplies Fourier order ℓ by −ℓ². Thus the term (2q−1)∂²φ/[4(1−q)] in his Eq. (16) becomes ℓ²V(q) in Lemma 2.1. Phase averaging would lose the coherences. Retaining the ℓ = 1, 2 weights on the same diffusion paths gives the decomposition of B in Section 3 and the strict positivity argument.

[D. Bostan, arXiv:2611.41890](https://arxiv.org/pdf/2611.41890), Eqs. (11)–(12) and (16), gives the diffusion and generator used in (5) and the identity underlying Lemma 2.1. Bostan applies phase averaging for fully excited input. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9255#issuecomment-8118421357).

**Problem:** Physics Commons PC-90967 (GitHub issue #8651; original question by Stephan Hartmann [1]).
**Scope:** Complete analytic proof for **all $N \ge 2$, $0 < p < 1$, and $\tau > 0$** of strict positive definiteness of the complementary $3 \times 3$ partial-transpose block $B(\tau, p) \succ 0$ and hence **Equality (I)** of PC-90967:
$$\{\tau > 0 : R(\tau)\text{ is entangled}\} = \{\tau > 0 : \mu_N(\tau, p) < 0\}.$$
We also prove exact discrete and PDE single-observable reductions linking both $b$ and $g$ to the mean excitation $M(\tau, p)$, verify **Equality (II)** (no return / $p_*'(\tau) > 0$) numerically through $N = 1000$, and document exact large-$N$ counterexamples to several stronger intermediate conjectures for Equality (II). An analytic all-$N$ proof of Equality (II) for $N > 32$ remains open.

---

## 1. Setup, Notation, and Main Results

Consider $N \ge 2$ identical two-level emitters governed in dimensionless time $\tau = \Gamma t \ge 0$ ($\Gamma > 0$) by the ideal Dicke superradiance master equation
$$\frac{d\rho}{d\tau} = \mathcal{D}[J_-]\rho := J_- \rho J_+ - \frac{1}{2}\{J_+ J_-, \rho\}, \qquad J_- = \sum_{i=1}^N |g\rangle_i\langle e|, \quad J_+ = J_-^\dagger,$$
from the coherent product initial state $|\Psi_p\rangle = (\sqrt{1-p}\,|g\rangle + \sqrt{p}\,|e\rangle)^{\otimes N}$ with $0 < p < 1$.

The dynamics remains inside the $(N+1)$-dimensional symmetric Dicke subspace spanned by normalized Dicke states $\{|k\rangle\}_{k=0}^N$ ($k$ excitations), where
$$J_- |k\rangle = \sqrt{h_k}\,|k-1\rangle, \qquad h_k := k(N + 1 - k), \qquad h_0 = h_{N+1} = 0.$$
In this basis, each coherence order $l \in \{0, 1, \dots, N\}$ evolves independently by the $(N+1-l)$-dimensional upper-bidiagonal linear system
$$\frac{d}{d\tau}\rho_{k+l, k} = \sqrt{h_{k+1} h_{k+l+1}}\,\rho_{k+l+1, k+1} - \frac{1}{2}(h_k + h_{k+l})\,\rho_{k+l, k} \qquad (0 \le k \le N - l), \tag{1}$$
with $\rho_{N+1, N-l+1} := 0$ and initial condition
$$\rho_{k+l, k}(0) = \phi^{(l)}_k(p) := \sqrt{\binom{N}{k}\binom{N}{k+l}}\,p^{k + l/2}(1 - p)^{N - k - l/2}. \tag{2}$$
All matrix elements stay real for all $\tau \ge 0$.

By permutation symmetry, every two-emitter reduced state $R(\tau) = \operatorname{Tr}_{N-2}[\rho(\tau)]$ is identical, supported on the triplet basis $\{|gg\rangle, |S\rangle = (|ge\rangle+|eg\rangle)/\sqrt{2}, |ee\rangle\}$, and has six real entries:
$$\begin{aligned}
a &= \langle gg|R|gg\rangle = \sum_{k=0}^{N-2}\frac{\binom{N-2}{k}}{\binom{N}{k}}\rho_{k,k}, &
b &= \langle eg|R|eg\rangle = \sum_{k=1}^{N-1}\frac{\binom{N-2}{k-1}}{\binom{N}{k}}\rho_{k,k}, &
d &= \langle ee|R|ee\rangle = \sum_{k=2}^{N}\frac{\binom{N-2}{k-2}}{\binom{N}{k}}\rho_{k,k}, \\
c &= \langle gg|R|eg\rangle = \sum_{k=0}^{N-2}\frac{\binom{N-2}{k}}{\sqrt{\binom{N}{k}\binom{N}{k+1}}}\rho_{k+1,k}, &
e &= \langle eg|R|ee\rangle = \sum_{k=1}^{N-1}\frac{\binom{N-2}{k-1}}{\sqrt{\binom{N}{k}\binom{N}{k+1}}}\rho_{k+1,k}, &
g &= \langle gg|R|ee\rangle = \sum_{k=0}^{N-2}\frac{\binom{N-2}{k}}{\sqrt{\binom{N}{k}\binom{N}{k+2}}}\rho_{k+2,k}.
\end{aligned} \tag{3}$$
In the orthonormal basis $\{|A\rangle = (|eg\rangle-|ge\rangle)/\sqrt{2}\} \oplus \{|gg\rangle, |S\rangle, |ee\rangle\}$, the partial transpose $R(\tau)^\Gamma$ on the second emitter block-diagonalizes [1, Eq. (5)] as
$$R(\tau)^\Gamma = \mu_N(\tau, p)\,\oplus\, B(\tau, p), \qquad \mu_N(\tau, p) = b(\tau, p) - g(\tau, p), \qquad B(\tau, p) = \begin{pmatrix} a & \sqrt{2}\,c & b \\ \sqrt{2}\,c & b + g & \sqrt{2}\,e \\ b & \sqrt{2}\,e & d \end{pmatrix}. \tag{4}$$
By the Peres–Horodecki theorem for two qubits [2, 3], $R(\tau)$ is separable if and only if $R(\tau)^\Gamma \succeq 0$.

**Statement of Main Results.**

- **Theorem 1 (Exact 1D Feynman–Kac Diffusion Representation).** *Fix any integer $N \ge 2$ and $p \in (0, 1)$. On a filtered probability space carrying a standard Brownian motion $(W_t)_{t \ge 0}$, the Itô SDE*
  $$dQ_t = -Q_t\bigl(N(1 - Q_t) + Q_t\bigr)\,dt + \sqrt{2\,Q_t^2(1 - Q_t)}\,dW_t, \qquad Q_0 = p, \tag{5}$$
  *admits a unique strong solution that satisfies $Q_t \in (0, 1)$ for all $t \ge 0$ almost surely. Define the potential $V(q) := \frac{1 - 2q}{4(1 - q)} \le \frac{1}{4}$ and path functional $E_\tau := \exp\!\left(\int_0^\tau V(Q_s)\,ds\right) \in (0, e^{\tau/4}]$. Then for every $l \in \{0, 1, \dots, N\}$, every $k \in \{0, \dots, N - l\}$, and every $\tau \ge 0$,*
  $$\rho_{k+l, k}(\tau) = \mathbb{E}_p\!\left[ E_\tau^{l^2}\,\phi^{(l)}_k(Q_\tau) \right]. \tag{6}$$

- **Theorem 2 (All-$N$ Strict Positivity of the Complementary Partial-Transpose Block).** *For every integer $N \ge 2$, every $p \in (0, 1)$, and every $\tau > 0$, the complementary $3 \times 3$ block $B(\tau, p)$ satisfies*
  $$B(\tau, p) = \mathbb{E}_p\!\left[ v(Q_\tau, E_\tau)\,v(Q_\tau, E_\tau)^T + (E_\tau^2 - 1)^2 Q_\tau(1 - Q_\tau)\,e_2 e_2^T \right] \succ 0, \tag{7}$$
  *where $v(q, E) := \bigl(1 - q,\; \sqrt{2}\,E\sqrt{q(1-q)},\; q\bigr)^T$ and $e_2 := (0, 1, 0)^T$. In particular, $D(\tau, p) := ad - b^2 > 0$ and $\det B(\tau, p) > 0$ throughout $(0, \infty) \times (0, 1)$.*

- **Corollary 1 (Exact Witness Equivalence — Equality (I) of PC-90967).** *For every integer $N \ge 2$ and every $p \in (0, 1)$,*
  $$\{\tau > 0 : R(\tau)\text{ is entangled}\} = \{\tau > 0 : \mu_N(\tau, p) < 0\}. \tag{8}$$
  *In particular, the entanglement onset time $\tau_{\mathrm{ent}}$ coincides identically with the witness crossing time $\tau_W$ for all $N \ge 2$ and $0 < p < 1$.*

- **Theorem 3 (Exact Single-Observable Reductions).** *Let $(M_t)_{t \ge 0}$ be the pure-death continuous-time Markov chain on $\{0, 1, \dots, N\}$ with jump rates $m \to m - 1$ at rate $h_m = m(N+1-m)$, let $m_k(\tau) := \mathbb{E}_k[M_\tau]$, let $\theta_k := \frac{N-k}{N-k+1}$, and let $M(\tau, p) := \sum_{k=0}^N \binom{N}{k} p^k(1-p)^{N-k} m_k(\tau) = N\mathbb{E}_p[Q_\tau]$. Define the odds-expansion coefficients $f_k(\tau), g_k(\tau)$ by $N(N-1)b(\tau, p) = \sum_{k=1}^N \binom{N}{k} p^k(1-p)^{N-k} f_k(\tau)$ and $N(N-1)g(\tau, p) = \sum_{k=1}^{N-1} \binom{N}{k} p^k(1-p)^{N-k} g_k(\tau)$. Then for all $N \ge 2$, $1 \le k \le N$, $p \in (0, 1)$, and $\tau \ge 0$:*
  1. $f_k(\tau) = \mathbb{E}_k[M_\tau(N - M_\tau)] = -\dot m_k(\tau) - m_k(\tau)$ and $g_k(\tau) = e^\tau \theta_k\,\mathbb{E}_k[h_{M_\tau}] = -e^\tau \theta_k\,\dot m_k(\tau)$.
  2. $\dot g_k(\tau) = e^\tau \theta_k\,\dot f_k(\tau)$ and $\frac{d}{d\tau}\bigl(e^{(N-1)\tau} g_k(\tau)\bigr) = 2 e^{N\tau} \theta_k\,\mathbb{E}_k\bigl[(M_\tau - 1)h_{M_\tau}\bigr] \ge 0$ (strictly positive for $N \ge 3$, $2 \le k \le N - 1$, $\tau > 0$).
  3. In terms of the single scalar function $M(\tau, p)$ (solving $M_\tau = \mathcal{G} M$, $M(0, p) = Np$):
     $$N(N-1)\,b = -M_\tau - M, \qquad N(N-1)\,g = e^\tau(-M_\tau - p M_p), \tag{9}$$
     $$e^{-\tau} g_\tau = b_\tau + p\,b_p, \qquad e^{-\tau}(g_\tau - b_\tau) = (1 - e^{-\tau})b_\tau + p\,b_p. \tag{10}$$
  4. In the collective-spin picture ($\mu_N = (4\langle J_y^2\rangle - N)/[2N(N-1)]$), the exact Heisenberg–Lindblad generator satisfies
     $$\mathcal{D}^\dagger[J_-](J_y^2) = \{J_y^2, J_z\} + J_z^2 - J_y^2 - \frac{1}{2}J_z, \tag{11}$$
     equivalently $\partial_\tau\bigl(e^{(N-1)\tau}(g - b)\bigr) = e^{(N-1)\tau}\Bigl[(b - d) + 2(N-2)\,\mathbb{E}_p\bigl[(E_\tau^4 - 1)Q_\tau^2(1-Q_\tau)\bigr]\Bigr]$.

---

## 2. Proof of Theorem 1 (Exact 1D Feynman–Kac Diffusion Representation)

Let $a(q) := q^2(1 - q)$, $\beta(q) := -q\bigl(N(1 - q) + q\bigr)$, and define the second-order differential operator on $(0, 1)$:
$$\mathcal{G} := a(q)\,\partial_q^2 + \beta(q)\,\partial_q = q^2(1 - q)\,\partial_q^2 - q\bigl(N(1 - q) + q\bigr)\,\partial_q = q^{N+2}\frac{d}{dq}\!\left(\frac{1 - q}{q^N}\frac{d}{dq}\right). \tag{12}$$
Let $L^{(l)}$ denote the $(N+1-l)\times(N+1-l)$ matrix representing the right-hand side of (1):
$$(L^{(l)} v)_k = \sqrt{h_{k+1} h_{k+l+1}}\,v_{k+1} - \frac{1}{2}(h_k + h_{k+l})\,v_k \qquad (0 \le k \le N - l),$$
with $v_{N-l+1} := 0$.

### Lemma 2.1 (Fourier components of Bostan’s Eq. (16))
*For every integer $N \ge 2$, every $l \in \{0, 1, \dots, N\}$, every $k \in \{0, 1, \dots, N - l\}$, and every $q \in (0, 1)$,*
$$\bigl(L^{(l)} \phi^{(l)}(q)\bigr)_k = \bigl(\mathcal{G} + l^2 V(q)\bigr)\phi^{(l)}_k(q), \qquad V(q) = \frac{1 - 2q}{4(1 - q)}. \tag{13}$$

*Proof.* First compute the action of $\mathcal{G}$ on the general monomial $f_m(q) := q^m(1 - q)^{N - m}$ for any real $m \in [0, N]$:
$$\frac{f_m'(q)}{f_m(q)} = \frac{m}{q} - \frac{N - m}{1 - q} = \frac{m - Nq}{q(1 - q)},$$
$$\frac{f_m''(q)}{f_m(q)} = \frac{m(m-1)}{q^2} - \frac{2m(N - m)}{q(1 - q)} + \frac{(N - m)(N - m - 1)}{(1 - q)^2}.$$
Multiplying $f_m''/f_m$ by $a(q) = q^2(1 - q)$ and $f_m'/f_m$ by $\beta(q) = -q(N(1-q)+q)$ yields
$$\begin{aligned}
\frac{\mathcal{G} f_m(q)}{f_m(q)}
&= (1 - q)m(m - 1) - 2q m(N - m) + \frac{q^2}{1 - q}(N - m)(N - m - 1) - \frac{N(1-q) + q}{1 - q}(m - Nq).
\end{aligned}$$
Collecting over the common denominator $1 - q$:
- Coefficient of $m^2$: $(1 - q)^2 + 2q(1 - q) + q^2 = 1$.
- Coefficient of $m$: $-(1 - q)^2 - 2Nq(1 - q) - q^2(2N - 1) - N(1 - q) - q = -N(1 + q) - (1 - q)$.
- Coefficient of $m^0$: $q^2 N(N - 1) + Nq(N(1 - q) + q) = N^2 q$.

Hence
$$\frac{\mathcal{G} f_m(q)}{f_m(q)} = \frac{m^2 - [N(1 + q) + (1 - q)]m + N^2 q}{1 - q} = \frac{q}{1 - q}(N - m)^2 - m(N + 1 - m). \tag{14}$$
Now fix $k \in \{0, \dots, N - l\}$ and set $m := k + l/2$, so $\phi^{(l)}_k(q) = \sqrt{\binom{N}{k}\binom{N}{k+l}}\,f_m(q)$. Observe that
- If $k < N - l$, then
  $$\frac{\sqrt{h_{k+1} h_{k+l+1}}\,\phi^{(l)}_{k+1}(q)}{\phi^{(l)}_k(q)} = \sqrt{(k+1)(N-k)(k+l+1)(N-k-l)\frac{(N-k)(N-k-l)}{(k+1)(k+l+1)}}\,\frac{q}{1 - q} = (N - k)(N - k - l)\frac{q}{1 - q}.$$
- If $k = N - l$, then $N - k - l = 0$, so the same formula $(N - k)(N - k - l)\frac{q}{1-q} = 0$ holds with the boundary convention $\phi^{(l)}_{N-l+1} = 0$.

Therefore, for every $0 \le k \le N - l$,
$$\frac{(L^{(l)}\phi^{(l)}(q))_k}{\phi^{(l)}_k(q)} = (N - k)(N - k - l)\frac{q}{1 - q} - \frac{1}{2}\bigl[k(N + 1 - k) + (k + l)(N + 1 - k - l)\bigr].$$
Substituting $k = m - l/2$ and $k + l = m + l/2$:
$$(N - k)(N - k - l) = \left(N - m + \frac{l}{2}\right)\left(N - m - \frac{l}{2}\right) = (N - m)^2 - \frac{l^2}{4},$$
$$\frac{1}{2}\bigl[h_{m - l/2} + h_{m + l/2}\bigr] = m(N + 1 - m) - \frac{l^2}{4}.$$
Consequently,
$$\frac{(L^{(l)}\phi^{(l)}(q))_k}{\phi^{(l)}_k(q)} = \left[(N - m)^2\frac{q}{1 - q} - m(N + 1 - m)\right] + \frac{l^2}{4}\left(1 - \frac{q}{1 - q}\right) = \frac{\mathcal{G} f_m(q)}{f_m(q)} + l^2\,\frac{1 - 2q}{4(1 - q)},$$
which is (13). $\square$

### Lemma 2.2 (Global Existence, Uniqueness, and Non-Attainment of $\{0, 1\}$)
*For every $N \ge 1$ and $p \in (0, 1)$, the SDE (5) has a unique strong solution $(Q_t)_{t \ge 0}$ with $\mathbb{P}_p(Q_t \in (0, 1)\;\forall t \ge 0) = 1$.*

*Proof.* Set $\sigma(q) := \sqrt{2}\,q\sqrt{1 - q} = \sqrt{2a(q)}$. On every compact interval $K_n := [1/n, 1 - 1/n] \subset (0, 1)$ ($n \ge 3$), $\beta$ and $\sigma$ are $C^\infty$ (hence Lipschitz) with $\sigma > 0$. By standard Itô SDE theory, there is a unique strong solution up to the exit time $\zeta := \lim_{n \to \infty} \sigma_n$, where $\sigma_n := \inf\{t \ge 0 : Q_t \notin K_n\}$.

Consider the $C^\infty$ Lyapunov function $W(q) := -\ln\bigl(q(1 - q)\bigr)$ on $(0, 1)$. Note that $W(q) \ge \ln 4 > 0$ on $(0, 1)$, and $W(q) \to +\infty$ as $q \downarrow 0$ or $q \uparrow 1$. Direct differentiation gives
$$W'(q) = -\frac{1}{q} + \frac{1}{1 - q}, \qquad W''(q) = \frac{1}{q^2} + \frac{1}{(1 - q)^2},$$
so
$$\begin{aligned}
\mathcal{G} W(q)
&= q^2(1 - q)\left(\frac{1}{q^2} + \frac{1}{(1 - q)^2}\right) - q\bigl(N(1 - q) + q\bigr)\left(-\frac{1}{q} + \frac{1}{1 - q}\right) \\
&= (1 - q) + \frac{q^2}{1 - q} + \bigl(N(1 - q) + q\bigr) - \frac{q\bigl(N(1 - q) + q\bigr)}{1 - q} \\
&= (1 - q) + N(1 - q) + q - Nq = N + 1 - 2Nq \le N + 1.
\end{aligned} \tag{15}$$
Fix any $T > 0$ and $n$ large enough that $p \in K_n$. Applying Itô's formula to $W(Q_t)$ on $[0, T \wedge \sigma_n]$, where the stochastic integrand $W'(Q_t)\sigma(Q_t)$ is uniformly bounded (so its Itô integral has mean zero):
$$\mathbb{E}_p\bigl[W(Q_{T \wedge \sigma_n})\bigr] = W(p) + \mathbb{E}_p\!\left[\int_0^{T \wedge \sigma_n} (N + 1 - 2NQ_s)\,ds\right] \le W(p) + (N + 1)T.$$
On the event $\{\sigma_n \le T\}$, we have $Q_{\sigma_n} \in \{1/n, 1 - 1/n\}$, so $W(Q_{\sigma_n}) = -\ln\bigl(\frac{1}{n}(1 - \frac{1}{n})\bigr) \ge \ln n$. Since $W > 0$, Markov's inequality yields
$$\mathbb{P}_p(\sigma_n \le T) \le \frac{\mathbb{E}_p[W(Q_{T \wedge \sigma_n})]}{\ln n} \le \frac{W(p) + (N + 1)T}{\ln n} \xrightarrow{n \to \infty} 0.$$
Thus $\mathbb{P}_p(\zeta \le T) = \lim_{n \to \infty} \mathbb{P}_p(\sigma_n \le T) = 0$ for every $T > 0$, so $\mathbb{P}_p(\zeta = \infty) = 1$. $\square$

*(Remark on Feller classification: the scale density is $s'(q) = 2^{N-1} q^N / (1-q)$ and the speed density is $m'(q) = 2^{1-N} q^{-(N+2)}$, confirming independently that $q = 0$ is natural and $q = 1$ is entrance, corresponding to 2D squared-Bessel behavior near $y = 1 - q = 0$.)*

### Proof of Theorem 1
Fix $l \in \{0, 1, \dots, N\}$ and define the vector-valued function
$$F^{(l)}(t, q) := e^{t L^{(l)}} \phi^{(l)}(q) \qquad \bigl(t \ge 0,\; q \in [0, 1]\bigr).$$
Because $\rho_{k+l, k}(0) = \phi^{(l)}_k(p)$ and $L^{(l)}$ is constant in $(t, q)$, we have $\rho_{k+l, k}(\tau) = F^{(l)}_k(\tau, p)$. Moreover, the constant matrix $e^{t L^{(l)}}$ commutes with the scalar operator $\mathcal{G} + l^2 V(q)$ acting componentwise in $q$, so by Lemma 2.1:
$$\partial_t F^{(l)}(t, q) = L^{(l)} e^{t L^{(l)}} \phi^{(l)}(q) = e^{t L^{(l)}} L^{(l)} \phi^{(l)}(q) = e^{t L^{(l)}} (\mathcal{G} + l^2 V)\phi^{(l)}(q) = (\mathcal{G} + l^2 V(q)) F^{(l)}(t, q) \tag{16}$$
for all $(t, q) \in [0, \infty) \times (0, 1)$. Every component $F^{(l)}_k(t, q)$ is a finite linear combination of $q^{j+l/2}(1-q)^{N-j-l/2}$ ($0 \le j \le N - l$) with $C^\infty$ coefficients in $t$; hence $F^{(l)}_k \in C^\infty([0, \tau] \times (0, 1))$ and $C_{l, k, \tau} := \sup_{(t, q) \in [0, \tau]\times[0, 1]} |F^{(l)}_k(t, q)| < \infty$.

Fix $\tau > 0$ and $k \in \{0, \dots, N - l\}$, and set $M_t := E_t^{l^2} F^{(l)}_k(\tau - t, Q_t)$ for $t \in [0, \tau]$, where $E_t = \exp(\int_0^t V(Q_s)\,ds)$. For each $n$ with $p \in K_n$, on $[0, \tau \wedge \sigma_n]$ the process $Q_t$ stays in the compact set $K_n$, where $V$, $F^{(l)}_k$, $\partial_q F^{(l)}_k$, and $\sigma$ are smooth and bounded. By Itô's formula and (16),
$$dM_t = E_t^{l^2}\Bigl[\bigl(-\partial_t + \mathcal{G} + l^2 V(Q_t)\bigr) F^{(l)}_k(\tau - t, Q_t)\,dt + \partial_q F^{(l)}_k(\tau - t, Q_t)\,\sigma(Q_t)\,dW_t\Bigr] = E_t^{l^2}\,\partial_q F^{(l)}_k(\tau - t, Q_t)\,\sigma(Q_t)\,dW_t.$$
The stopped stochastic integral is a bounded-integrand martingale, so taking expectations gives
$$\rho_{k+l, k}(\tau) = F^{(l)}_k(\tau, p) = M_0 = \mathbb{E}_p[M_{\tau \wedge \sigma_n}].$$
Crucially, $V(q) = \frac{1-2q}{4(1-q)} = \frac{1}{4}(2 - \frac{1}{1-q}) \le \frac{1}{4}$ for all $q \in (0, 1)$, so $0 < E_t \le e^{t/4}$ for all $t \ge 0$, giving the uniform bound
$$|M_{\tau \wedge \sigma_n}| \le e^{l^2 \tau / 4}\,C_{l, k, \tau} < \infty$$
independent of $n$. Since $\sigma_n \uparrow \infty$ a.s. (Lemma 2.2), we have $\tau \wedge \sigma_n \to \tau$ a.s., and $M_{\tau \wedge \sigma_n} \to M_\tau = E_\tau^{l^2} F^{(l)}_k(0, Q_\tau) = E_\tau^{l^2}\phi^{(l)}_k(Q_\tau)$ a.s. By the Dominated Convergence Theorem,
$$\rho_{k+l, k}(\tau) = \mathbb{E}_p\!\left[E_\tau^{l^2}\,\phi^{(l)}_k(Q_\tau)\right]. \quad \square$$

*(Remark 2.3 — Odds-coordinate form: under $X_t := Q_t/(1 - Q_t) \in (0, \infty)$, Itô's formula yields $dX_t = (-NX_t + X_t^2)\,dt + \sqrt{2 X_t^2(1 + X_t)}\,dW_t$, and the $l=2$ Feynman–Kac potential simplifies to $4V(Q_t) = 1 - X_t$.)*

---

## 3. Proof of Theorem 2 and Corollary 1 ($B(\tau, p) \succ 0$ and Equality (I))

### Step 1: Pathwise Positive-Semidefinite Decomposition of $B(\tau, p)$
Substituting (6) into the reduced-state formulas (3) and summing the binomial identities over $k$:
- For $a$ ($l=0$): $\sum_{k=0}^{N-2}\binom{N-2}{k} q^k (1-q)^{N-k} = (1-q)^2 \sum_{k=0}^{N-2}\binom{N-2}{k} q^k (1-q)^{N-2-k} = (1-q)^2$.
- For $b$ ($l=0$): $\sum_{k=1}^{N-1}\binom{N-2}{k-1} q^k (1-q)^{N-k} = q(1-q)$.
- For $d$ ($l=0$): $\sum_{k=2}^{N}\binom{N-2}{k-2} q^k (1-q)^{N-k} = q^2$.
- For $c$ ($l=1$): $\sum_{k=0}^{N-2}\binom{N-2}{k} q^{k+1/2}(1-q)^{N-k-1/2} = q^{1/2}(1-q)^{3/2}$.
- For $e$ ($l=1$): $\sum_{k=1}^{N-1}\binom{N-2}{k-1} q^{k+1/2}(1-q)^{N-k-1/2} = q^{3/2}(1-q)^{1/2}$.
- For $g$ ($l=2$): $\sum_{k=0}^{N-2}\binom{N-2}{k} q^{k+1}(1-q)^{N-k-1} = q(1-q)$.

Therefore, for every $N \ge 2$, $p \in (0, 1)$, and $\tau \ge 0$:
$$\begin{aligned}
a &= \mathbb{E}_p[(1-Q_\tau)^2], & b &= \mathbb{E}_p[Q_\tau(1-Q_\tau)], & d &= \mathbb{E}_p[Q_\tau^2], \\
c &= \mathbb{E}_p[E_\tau Q_\tau^{1/2}(1-Q_\tau)^{3/2}], & e &= \mathbb{E}_p[E_\tau Q_\tau^{3/2}(1-Q_\tau)^{1/2}], & g &= \mathbb{E}_p[E_\tau^4 Q_\tau(1-Q_\tau)].
\end{aligned} \tag{17}$$
Inserting (17) into $B(\tau, p)$ from (4) gives $B(\tau, p) = \mathbb{E}_p\bigl[M(Q_\tau, E_\tau)\bigr]$, where for any $q \in (0, 1)$ and $E > 0$,
$$M(q, E) := \begin{pmatrix} (1-q)^2 & \sqrt{2}\,E q^{1/2}(1-q)^{3/2} & q(1-q) \\ \sqrt{2}\,E q^{1/2}(1-q)^{3/2} & (1 + E^4)q(1-q) & \sqrt{2}\,E q^{3/2}(1-q)^{1/2} \\ q(1-q) & \sqrt{2}\,E q^{3/2}(1-q)^{1/2} & q^2 \end{pmatrix}.$$
With $v(q, E) := \bigl(1 - q,\; \sqrt{2}\,E\sqrt{q(1-q)},\; q\bigr)^T$, direct matrix multiplication shows
$$M(q, E) - v(q, E)v(q, E)^T = \begin{pmatrix} 0 & 0 & 0 \\ 0 & (1 + E^4 - 2E^2)\,q(1-q) & 0 \\ 0 & 0 & 0 \end{pmatrix} = (E^2 - 1)^2 q(1 - q)\,e_2 e_2^T \succeq 0. \tag{18}$$
Thus $M(Q_\tau, E_\tau) \succeq 0$ pointwise on every sample path, and hence $B(\tau, p) = \mathbb{E}_p[M(Q_\tau, E_\tau)] \succeq 0$ for all $N \ge 2$, $p \in (0, 1)$, and $\tau \ge 0$.

*(Notice that $B(\tau, p) \succeq 0$ already suffices to prove Corollary 1 / Equality (I) via the Peres–Horodecki criterion! Below we also establish strict positive definiteness $B(\tau, p) \succ 0$ for all $\tau > 0$.)*

### Step 2: Strict Positive Definiteness via Elementary Lamperti–Girsanov Comparison

### Lemma 3.1 (Non-Degeneracy of $Q_\tau$ and $E_\tau$)
*For every $N \ge 2$, $p \in (0, 1)$, and $\tau > 0$, neither $Q_\tau$ nor $E_\tau$ is almost surely constant; in particular, $\mathbb{P}_p(Q_\tau = c) < 1$ for every $c \in (0, 1)$ and $\mathbb{P}_p(E_\tau = 1) < 1$.*

*Proof.* Fix $\tau > 0$ and $p \in (0, 1)$. Choose $n$ large enough that $p \in (2/n, 1 - 2/n)$, and choose a smooth bump function $h \in C_c^\infty((0, 1))$ with $h \ge 0$ everywhere and $h(q) = 1$ on $[1/n, 1 - 1/n]$. On the same probability space and driven by the same Brownian motion $(W_t)$, consider the perturbed SDE
$$d\widetilde Q_t = \bigl(\beta(\widetilde Q_t) - h(\widetilde Q_t)\sigma(\widetilde Q_t)\bigr)\,dt + \sigma(\widetilde Q_t)\,dW_t, \qquad \widetilde Q_0 = p. \tag{19}$$
Outside the compact support of $h$ in $(0, 1)$, the coefficients of (19) coincide with those of (5), so the same Lyapunov estimate (15) shows $\widetilde Q_t \in (0, 1)$ globally for all $t \ge 0$ a.s. Moreover, since $h$ is bounded, Novikov's condition $\mathbb{E}_p\bigl[\exp(\frac{1}{2}\int_0^\tau h(\widetilde Q_s)^2\,ds)\bigr] \le e^{\tau\|h\|_\infty^2/2} < \infty$ holds; by Girsanov's theorem, the law of $(\widetilde Q_s)_{0 \le s \le \tau}$ on $C([0, \tau], (0, 1))$ is **mutually absolutely continuous** with the law of $(Q_s)_{0 \le s \le \tau}$.

Now pass to the Lamperti coordinate $Z(q) := \int_{1/2}^q \frac{dr}{\sigma(r)}$, which is a strictly increasing $C^\infty$ diffeomorphism from $(0, 1)$ onto $(-\infty, z_{\max})$, where $z_{\max} := \int_{1/2}^1 \frac{dr}{\sqrt{2}\,r\sqrt{1-r}} < \infty$. On the full-measure event where both $Q_t$ and $\widetilde Q_t$ remain in $(0, 1)$ throughout $[0, \tau]$, their trajectories stay inside a path-dependent compact subinterval of $(0, 1)$, so $Z_t := Z(Q_t)$ and $\widetilde Z_t := Z(\widetilde Q_t)$ stay inside a path-dependent compact subinterval of $(-\infty, z_{\max})$. By Itô's formula, both processes have unit diffusion coefficient $1$:
$$dZ_t = \tilde\beta(Z_t)\,dt + dW_t, \qquad d\widetilde Z_t = \bigl(\tilde\beta(\widetilde Z_t) - h(\widetilde Q_t)\bigr)\,dt + dW_t,$$
where $\tilde\beta(Z(q)) = \frac{\beta(q)}{\sigma(q)} - \frac{1}{2}\sigma'(q)$ is $C^\infty$ on $(-\infty, z_{\max})$. Therefore the difference $\Delta_t := Z_t - \widetilde Z_t$ cancels the Brownian term pathwise and obeys the $C^1$ ordinary differential equation
$$\frac{d\Delta_t}{dt} = \tilde\beta(Z_t) - \tilde\beta(\widetilde Z_t) + h(\widetilde Q_t), \qquad \Delta_0 = 0.$$
Fix any path $\omega$ on the full-measure event where $Q_t, \widetilde Q_t \in (0, 1)$ for all $t \in [0, \tau]$. Because $h(\widetilde Q_0) = h(p) = 1 > 0$, we have $\Delta'_0 = 1 > 0$, so $\Delta_t > 0$ on some interval $(0, \delta]$. Let $L_\omega < \infty$ be a Lipschitz constant for $\tilde\beta$ on the compact interval containing $\{Z_t(\omega), \widetilde Z_t(\omega) : t \in [0, \tau]\}$. Since $h \ge 0$, for any $t \in (0, \tau]$ where $\Delta_t \ge 0$ we have $\Delta'_t \ge -L_\omega \Delta_t$. By Gronwall's inequality, $\Delta_t \ge \Delta_\delta e^{-L_\omega(t - \delta)} > 0$ for all $t \in [\delta, \tau]$; hence $\Delta_t > 0$, i.e. $\widetilde Q_t < Q_t$ strictly for all $t \in (0, \tau]$ a.s.

- If $\mathbb{P}_p(Q_\tau = c) = 1$ for some constant $c$, mutual absolute continuity forces $\mathbb{P}_p(\widetilde Q_\tau = c) = 1$, contradicting $\widetilde Q_\tau < Q_\tau$ a.s.
- If $\mathbb{P}_p(E_\tau = 1) = 1$, i.e. $\int_0^\tau V(Q_s)\,ds = 0$ a.s., mutual absolute continuity forces $\int_0^\tau V(\widetilde Q_s)\,ds = 0$ a.s. Yet $V(q) = \frac{1-2q}{4(1-q)}$ is strictly decreasing on $(0, 1)$ ($V'(q) = -\frac{1}{4(1-q)^2} < 0$), so $\widetilde Q_s < Q_s$ on $(0, \tau]$ implies $\int_0^\tau V(\widetilde Q_s)\,ds > \int_0^\tau V(Q_s)\,ds = 0$ a.s., a contradiction. $\square$

### Lemma 3.2 (Purely Algebraic Proof of $D(\tau, p) = ad - b^2 > 0$)
*Independently of Lemma 3.1, $Q_\tau$ cannot be almost surely constant for any $N \ge 2$, $p \in (0, 1)$, $\tau > 0$, and hence $D(\tau, p) = ad - b^2 > 0$.*

*Proof.* By (17) and Cauchy–Schwarz, $ad - b^2 = \mathbb{E}_p[(1-Q_\tau)^2]\mathbb{E}_p[Q_\tau^2] - (\mathbb{E}_p[Q_\tau(1-Q_\tau)])^2 \ge 0$, with equality if and only if $Q_\tau = c$ a.s. for some $c \in (0, 1)$. If $Q_\tau = c$ a.s., then by (6) with $l = 0$, $\rho_{k, k}(\tau) = \binom{N}{k}c^k(1-c)^{N-k}$ for all $0 \le k \le N$. Comparing the top two levels $k = N$ and $k = N - 1$ of the exact master equation (1):
- At $k = N$: $\dot\rho_{N, N} = -N\rho_{N, N} \implies c^N = \rho_{N, N}(\tau) = p^N e^{-N\tau} \implies c = p e^{-\tau}$.
- At $k = N - 1$: $\dot\rho_{N-1, N-1} = -2(N-1)\rho_{N-1, N-1} + N\rho_{N, N}$.
  - For $N = 2$: $\rho_{1, 1}(\tau) = 2p(1 - p + p\tau)e^{-2\tau}$, while $2c(1-c) = 2pe^{-\tau}(1 - pe^{-\tau})$. Their difference divided by $2pe^{-\tau}$ is $1 - e^{-\tau} - p\tau e^{-\tau} > 1 - (1 + \tau)e^{-\tau} > 0$ for all $\tau > 0$.
  - For $N \ge 3$: $\rho_{N-1, N-1}(\tau) = N p^{N-1}(1-p)e^{-2(N-1)\tau} + \frac{N}{N-2}p^N(e^{-N\tau} - e^{-2(N-1)\tau})$, while $N c^{N-1}(1-c) = N p^{N-1}e^{-(N-1)\tau}(1 - pe^{-\tau})$. Dividing $Nc^{N-1}(1-c) - \rho_{N-1, N-1}(\tau)$ by $N p^{N-1} e^{-(N-1)\tau}$ gives
    $$(1 - e^{-(N-1)\tau}) - p\,\frac{N-1}{N-2}\bigl(e^{-\tau} - e^{-(N-1)\tau}\bigr) > \frac{1}{N-2}\Bigl[(N-2) - (N-1)e^{-\tau} + e^{-(N-1)\tau}\Bigr] > 0,$$
    since $\psi(\tau) := (N-2) - (N-1)e^{-\tau} + e^{-(N-1)\tau}$ satisfies $\psi(0) = 0$ and $\psi'(\tau) = (N-1)(e^{-\tau} - e^{-(N-1)\tau}) > 0$ for all $\tau > 0$.
Thus $Q_\tau$ is never a.s. constant, and $D(\tau, p) = ad - b^2 > 0$. $\square$

### Completion of Proof of Theorem 2 and Corollary 1
Let $u = (u_1, u_2, u_3)^T \in \mathbb{R}^3$ satisfy $u^T B(\tau, p) u = 0$ at some $\tau > 0$, $p \in (0, 1)$. By (18), both nonnegative integrands must vanish a.s.:
$$(E_\tau^2 - 1)^2 Q_\tau(1 - Q_\tau)\,u_2^2 = 0 \quad\text{and}\quad \bigl(u_1(1 - Q_\tau) + \sqrt{2}\,u_2 E_\tau\sqrt{Q_\tau(1-Q_\tau)} + u_3 Q_\tau\bigr)^2 = 0 \quad\text{a.s.}$$
Since $Q_\tau \in (0, 1)$ a.s. and $\mathbb{P}_p(E_\tau = 1) < 1$ (Lemma 3.1), the first equation forces $u_2 = 0$. The second equation then reduces to $u_1(1 - Q_\tau) + u_3 Q_\tau = 0$ a.s.; since $Q_\tau$ is not a.s. constant (Lemma 3.1 or Lemma 3.2), this forces $u_1 = u_3 = 0$. Thus $B(\tau, p) \succ 0$, proving Theorem 2.

For Corollary 1, by (4) and the Peres–Horodecki criterion [2, 3], for any $\tau > 0$ and $p \in (0, 1)$:
$$R(\tau)\text{ is entangled} \iff R(\tau)^\Gamma \not\succeq 0 \iff \mu_N(\tau, p) < 0 \text{ or } B(\tau, p) \not\succeq 0 \iff \mu_N(\tau, p) < 0,$$
where the last equivalence holds by Theorem 2. $\square$

---

## 4. Proof of Theorem 3 (Exact Single-Observable Reductions) and Status of Equality (II)

### Proof of Theorem 3
Recall from [4, Section 4] that writing $N(N-1)b(\tau, p) = \sum_{k=1}^N \binom{N}{k} p^k(1-p)^{N-k} f_k(\tau)$ and $N(N-1)g(\tau, p) = \sum_{k=1}^{N-1}\binom{N}{k} p^k(1-p)^{N-k} g_k(\tau)$, the backward equations are
$$\dot f_k = -h_k f_k + h_k f_{k-1}, \qquad \dot g_k = -(h_k - 1) g_k + h_k \gamma_k g_{k-1}, \qquad \gamma_k := 1 - \frac{1}{(N-k+1)^2} = \frac{(N-k)(N-k+2)}{(N-k+1)^2},$$
with $f_0 = g_0 = 0$, $f_k(0) = g_k(0) = k(N-k)$ ($1 \le k \le N$), and $g_N(\tau) \equiv 0$.

1. **Telescoping onto the pure-death chain $(M_t)$.** Let $P_{k \to j}(\tau) = \mathbb{P}_k(M_\tau = j)$ be the transition matrix of the pure-death Markov chain on $\{0, 1, \dots, N\}$ jumping $m \to m - 1$ at rate $h_m = m(N+1-m)$. Immediately, $f_k(\tau) = \sum_{j=1}^k P_{k \to j}(\tau) j(N-j) = \mathbb{E}_k[M_\tau(N - M_\tau)]$. For $g_k$, every trajectory from $k$ to $j$ passes sequentially through $m = k, k-1, \dots, j+1$ and accrues the telescoping product
   $$\prod_{m=j+1}^k \gamma_m = \prod_{r = N-k+1}^{N-j} \frac{(r-1)(r+1)}{r^2} = \frac{N-k}{N-k+1}\cdot\frac{N-j+1}{N-j} = \theta_k\,\frac{N-j+1}{N-j},$$
   together with the uniform rate shift $e^\tau$ from $-(h_k - 1) = -h_k + 1$. Thus
   $$g_k(\tau) = e^\tau \theta_k \sum_{j=1}^k P_{k \to j}(\tau)\,\frac{N-j+1}{N-j}\,j(N-j) = e^\tau \theta_k \sum_{j=1}^k P_{k \to j}(\tau)\,h_j = e^\tau \theta_k\,\mathbb{E}_k[h_{M_\tau}]. \tag{20}$$
   Since $m_k(\tau) = \mathbb{E}_k[M_\tau]$ satisfies $\dot m_k(\tau) = -\mathbb{E}_k[h_{M_\tau}]$ and $h_j - j = j(N - j)$, we obtain
   $$f_k(\tau) = \mathbb{E}_k[h_{M_\tau} - M_\tau] = -\dot m_k(\tau) - m_k(\tau), \qquad g_k(\tau) = -e^\tau \theta_k\,\dot m_k(\tau). \tag{21}$$

   *(Remark — hypoexponential symmetry: since $h_j P_{k \to j}(\tau) = f_{S_{k \to j-1}}(\tau)$ is the density of the first-passage time $S_{k \to j-1} = \sum_{m=j}^k \operatorname{Exp}(h_m)$ and $h_{N+1-m} = h_m$, one has $f_k(\tau) = \sum_{j=1}^k \theta_j f_{S_{k \to j-1}}(\tau)$ and $e^{-\tau} g_k(\tau) = \theta_k \sum_{j=1}^k f_{S_{k \to j-1}}(\tau)$, with $f_{S_{k\to j-1}} \equiv f_{S_{(N+1-j)\to(N-k)}}$.)*

2. **Derivatives and monotonicity of $e^{(N-1)\tau}g_k$.** Differentiating (21):
   $$\dot g_k(\tau) = e^\tau \theta_k(-\ddot m_k(\tau) - \dot m_k(\tau)) = e^\tau \theta_k\,\dot f_k(\tau). \tag{22}$$
   Moreover, applying the pure-death generator $(\mathcal{Q}\phi)(j) = h_j(\phi(j-1) - \phi(j))$ to $\phi(j) = h_j$ gives $h_{j-1} - h_j + N = (2j - N - 2) + N = 2(j - 1)$, so
   $$\frac{d}{d\tau}\bigl(e^{(N-1)\tau} g_k(\tau)\bigr) = \theta_k\,\frac{d}{d\tau}\bigl(e^{N\tau}\mathbb{E}_k[h_{M_\tau}]\bigr) = 2 e^{N\tau}\theta_k\,\mathbb{E}_k\bigl[(M_\tau - 1)h_{M_\tau}\bigr] \ge 0, \tag{23}$$
   which is strictly positive for $N \ge 3$, $2 \le k \le N-1$, $\tau > 0$ (and vanishes identically at $k = 1$ and $k = N$).

3. **Continuous PDE identities.** Averaging $f_k = -\dot m_k - m_k$ against $\binom{N}{k} p^k(1-p)^{N-k}$ gives $N(N-1)b = -M_\tau - M$. For $g$, write $\theta_k = 1 - \frac{1}{N - k + 1}$ and note that with $y = (1-p)/p$,
   $$\sum_{k=0}^N \binom{N}{k}\frac{1}{N-k+1} p^k(1-p)^{N-k}(-\dot m_k(\tau)) = \frac{p^{N+1}}{1-p}\int_0^{(1-p)/p} \sum_{k=0}^N \binom{N}{k} t^{N-k}(-\dot m_k(\tau))\,dt = \frac{p^{N+1}}{1-p}\int_p^1 \frac{-M_\tau(\tau, r)}{r^{N+2}}\,dr,$$
   via the substitution $t = (1-r)/r$ ($dt = -dr/r^2$). Using $M_\tau = \mathcal{G} M = r^{N+2}\partial_r\bigl(\frac{1-r}{r^N}M_r\bigr)$ (eq. (12)) and the Fundamental Theorem of Calculus (noting $\frac{1-r}{r^N}M_r(\tau, r)\big|_{r=1} = 0$):
   $$\frac{p^{N+1}}{1-p}\int_p^1 \frac{-M_\tau(\tau, r)}{r^{N+2}}\,dr = \frac{p^{N+1}}{1-p}\left[-\frac{1-r}{r^N}M_r(\tau, r)\right]_p^1 = p\,M_p(\tau, p).$$
   Thus $N(N-1)g = e^\tau(-M_\tau - p M_p)$, proving (9). Applying $\partial_\tau + 1$ to $N(N-1)e^{-\tau} g = -M_\tau - p M_p$ yields
   $$N(N-1)e^{-\tau} g_\tau = (-M_{\tau\tau} - M_\tau) - p(M_{p\tau} + M_p) = N(N-1)(b_\tau + p\,b_p),$$
   proving both identities in (10).

4. **Heisenberg–Lindblad operator identity.** Using $\mathcal{D}^\dagger[J_-](A) = \frac{1}{2}(J_+[A, J_-] + [J_+, A]J_-)$, $[J_y, J_-] = -iJ_z$, $[J_+, J_y] = iJ_z$, $J_\pm = J_x \pm iJ_y$, $2J_y J_z J_y = \{J_y^2, J_z\} - J_z$, and $\frac{i}{2}[J_y J_z + J_z J_y, J_x] = J_z^2 - J_y^2$, direct expansion gives (11). Differentiating $g(\tau, p) = \mathbb{E}_p[E_\tau^4 Q_\tau(1-Q_\tau)]$ and $b(\tau, p) = \mathbb{E}_p[Q_\tau(1-Q_\tau)]$ at the endpoint $t = \tau$ via $\mathcal{G}(q(1-q)) = q(1-q)[-(N-1) + 2(N-2)q - 4V(q)]$ yields the equivalent Feynman–Kac form
   $$\partial_\tau\bigl(e^{(N-1)\tau}(g - b)\bigr) = e^{(N-1)\tau}\Bigl[(b - d) + 2(N - 2)\,\mathbb{E}_p\bigl[(E_\tau^4 - 1)Q_\tau^2(1 - Q_\tau)\bigr]\Bigr]. \quad \square$$

---

### Status of Equality (II) (No Return / Monotonicity of $p_*(N, \tau)$)

By [4, Sections 4–5] (fixed-time uniqueness of $p_*(N, \tau)$ for all $N \ge 2$) and Corollary 1 above, the **only remaining open piece** of PC-90967 for $N > 32$ is proving that $p_*'(\tau) > 0$ (equivalently $\partial_\tau \mu_N(\tau, p) < 0$ whenever $\mu_N(\tau, p) = 0$) for all $N > 32$ and $\tau > 0$.

1. **Large-$N$ numerical verification:** Solving the shifted backward chains $A_0, A_2$ with BDF (`rtol = 1e-12`) shows zero dips in $p_*(N, \tau)$ across $N \in \{32, 50, 64, 80, 100, 128, 160, 200, 300, 500, 1000\}$, with uniform positive crossing derivative $\min_{\tau \ge 1/N}\partial_\tau \ln(g/b)\big|_{p=p_*(\tau)} \ge 0.3776$ at $N = 1000$ (attained in the burst-to-tail transition $\tau \approx 0.614$, $N(1-p_*) \approx 8.93$).
2. **Falsified stronger intermediate conjectures (documented for future work):**
   - Monotonicity of the zero $p_{\mathrm{crit}}(\tau)$ of $\Phi_\tau := \partial_\tau\ln(g/b)$ fails at $N = 20$ (dip $\approx 6.0 \times 10^{-5}$ near $\tau \approx 0.291$, $p \approx 0.823$).
   - Star-shapedness $J(\tau, p) := \tau\Phi_\tau - \Phi > 0$ holds through $N = 50$ but fails at $N = 100$ ($J \approx -0.053$ at $\tau = 0.08$, $p = 0.98$ during the superradiant burst).
   - Sub-exponentiality $\Psi_{\tau\tau} < \Psi_\tau$ of $\Psi := e^\tau b/g$ holds through $N = 5$ but fails at $N = 10$.
   - Coefficient separation $\dot d_k \ge \lambda d_k$ fails at small $\tau$ (both in $x$ and in $y = x - 1$ for $N \ge 10$).
3. **Promising surviving structural target:** The rescaled witness $\widetilde H(\tau, p) := e^{(N-1)\tau}(g - b)$ exhibits $\widetilde H_\tau(\tau, p) > 0$ for all $\tau > 0$ when $p \le 1/2$ and a single sign change ($-$ to $+$) in $\tau$ when $p > 1/2$ across all tested sizes up to $N = 300$, with single-sign-change $x$-coefficients `+++...---` and exact PDE $\partial_\tau \widetilde H_\tau = (\mathcal{G} + N - 1)\widetilde H_\tau + 4V(p)\,\partial_\tau(e^{(N-1)\tau}g)$ driven by the strictly positive source $\partial_\tau(e^{(N-1)\tau}g) > 0$ from (23).

---

## References

1. S. Hartmann, *Coherence-Induced Entanglement in Ideal Dicke Superradiance*, arXiv:2612.40739v1 (24 December 2026), https://arxiv.org/abs/2612.40739v1
2. A. Peres, *Separability Criterion for Density Matrices*, arXiv:quant-ph/9604005 (1996), https://arxiv.org/abs/quant-ph/9604005
3. M. Horodecki, P. Horodecki, and R. Horodecki, *Separability of Mixed States: Necessary and Sufficient Conditions*, arXiv:quant-ph/9605038 (1996), https://arxiv.org/abs/quant-ph/9605038
4. X. Zhang and Z. Cui, *The onset of pair entanglement in ideal Dicke decay* (pinned proposal materials for PC-90967), https://github.com/DelicateNorman/dicke-pair-onset/tree/f1d53528e6ae74069430aa1a82288b7762e493ba
