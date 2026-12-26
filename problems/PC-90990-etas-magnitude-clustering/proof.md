# Two Separate Ranges of Negative Magnitude Clustering in Stationary Temporal ETAS

**Answer to PC-90990:** **YES.**

There exists a single fixed admissible parameter vector $(\mu, n, \epsilon, \theta, q)$ with $\mu > 0$ and $0 < n, \epsilon, \theta, q < 1$, together with three finite magnitude cutoffs $0 \le d_1 < d_2 < d_3$, such that the stationary Palm upper-fifth consecutive-event clustering observable satisfies the strict sign pattern
$$
C(d_1) < 0, \qquad C(d_2) > 0, \qquad C(d_3) < 0.
$$
Combined with the eventual positivity $C(d) > 0$ for all sufficiently large $d$ proved by the proposers (Zhang and Cui, Theorem B), the same fixed model exhibits a strict four-cut pattern $(-, +, -, +)$ and hence at least three sign changes by continuity of $C(d)$.

In fact, for **every** choice of $n, q, p \in (0, 1)$, the three-cut pattern $(-, +, -)$ arises cleanly in the two-step asymptotic regime where $\theta \downarrow 0$ is taken first at fixed $(\mu, n, \epsilon, q, d_1, d_2, d_3)$, and then $\epsilon \downarrow 0$ with $\mu(\epsilon) = e^{\alpha_*/\epsilon}$ and cutoffs $d_1 = 0$, $d_2 = \alpha_2/\epsilon$, $d_3 = \alpha_3/\epsilon$ satisfying $0 < \alpha_2 < \alpha_* < \alpha_3 < \log 2$ and $e^{-\alpha_2} + e^{-\alpha_*} < 1 + n e^{-\alpha_*}(1 - e^{-\alpha_*})$.

---

## 1. Model, Observable, and Main Theorem

### 1.1 Stationary temporal ETAS model

Fix $\mu > 0$ and $0 < n, \epsilon, \theta, q < 1$. Immigrants arrive on $\mathbb{R}$ as a stationary Poisson process of rate $\mu$ with i.i.d. marks having exponential density $f(x) = e^{-x}$ on $[0, \infty)$. Independently for each event of mark $x \ge 0$, direct children are generated as an inhomogeneous Poisson process at positive delays $t > 0$ and marks $y \ge 0$ with intensity
$$
k(x)\,g(t)\,K_x(dy),
$$
where
$$
k(x) = n\epsilon e^{(1-\epsilon)x}, \qquad
g(t) = q(1+t)^{-1-q}, \qquad
K_x(dy) = f(y)\bigl[1 + \theta h(x)v(y)\bigr]\,dy,
$$
and
$$
h(x) = 1 - 2e^{-\epsilon x} \in [-1, 1), \qquad v(y) = 1 - 2e^{-y} \in [-1, 1).
$$
Recursively applying this branching rule generates a stationary, simple, locally finite cluster point process on $\mathbb{R} \times [0, \infty)$. Writing the productivity-weighted parent mark density as
$$
f_*(x) := \frac{k(x)f(x)}{n} = \epsilon e^{-\epsilon x},
$$
we have $\int_0^\infty f(y)v(y)\,dy = 0$ and $\int_0^\infty f_*(x)h(x)\,dx = 0$, so $\int_0^\infty f_*(x) K_x(dy)\,dx = f(y)\,dy$. Consequently, every generation $j \ge 0$ from an immigrant has expected mark measure $n^j f(x)\,dx$, total stationary event intensity is $L = \mu/(1-n)$, and the marginal mark distribution is $f$.

### 1.2 Retained-event Palm observable

Fix a top fraction $p \in (0, 1)$ (in PC-90990, $p = 1/5$) and a cutoff $d \ge 0$. Retain all events with $x \ge d$; hidden events ($x < d$) remain active and continue to trigger offspring. Set
$$
r := e^{-d} \in (0, 1], \qquad c := r p(1-p), \qquad
f_d(x) := r^{-1} e^{-x}\mathbf{1}_{x \ge d}, \qquad
A_d(x) := \mathbf{1}_{x \ge d - \log p} - p.
$$
Under the stationary Palm law $P_{d,\theta}$ (expectation $E_{d,\theta}$) of retained events sampled by event count, time-shifted so that the typical retained event sits at $t = 0$ with mark $X_0$, let $X_1$ be the mark of the next retained event in time after $0$ across all families. Both $X_0$ and $X_1$ have marginal density $f_d$, and the clustering observable is
$$
C_p(d) := E_{d,\theta}\bigl[A_d(X_0) A_d(X_1)\bigr] = \Pr_{d,\theta}\{X_0 \ge d - \log p,\ X_1 \ge d - \log p\} - p^2.
$$
For $p = 1/5$, $C(d) = C_{1/5}(d) = \Pr_{d,\theta}\{X_0 \ge d + \log 5,\ X_1 \ge d + \log 5\} - 1/25$.

### 1.3 Main Theorem

**Theorem 1 (Existence of a strict $(-, +, -)$ three-cut pattern).**
*Fix any $n, q, p \in (0, 1)$. Choose any numbers $\eta_2, \eta_*, \eta_3$ satisfying*
$$
\frac{1}{2} < \eta_3 < \eta_* < \eta_2 < 1,
\qquad
\eta_2 + \eta_* < 1 + n\eta_*(1 - \eta_*).
\tag{1.1}
$$
*(The set of such triples is non-empty for every $n \in (0, 1)$, since as $\eta_* \downarrow \tfrac{1}{2}$ the upper bound $1 + n\eta_*(1-\eta_*) - \eta_*$ approaches $\tfrac{1}{2} + \tfrac{n}{4} > \tfrac{1}{2}$.) Set*
$$
\alpha_2 := -\log \eta_2, \qquad \alpha_* := -\log \eta_*, \qquad \alpha_3 := -\log \eta_3
$$
*so that $0 < \alpha_2 < \alpha_* < \alpha_3 < \log 2$, and for each $\epsilon \in (0, 1)$ define*
$$
\mu(\epsilon) := e^{\alpha_*/\epsilon}, \qquad
d_1 := 0, \qquad
d_2(\epsilon) := \frac{\alpha_2}{\epsilon}, \qquad
d_3(\epsilon) := \frac{\alpha_3}{\epsilon}.
\tag{1.2}
$$
*Write $H_{\mathrm{bg}} := -n\eta_*(1-\eta_*)$. Then:*
1. *(Right derivative at $\theta = 0$.) For every fixed $(\mu, n, \epsilon, q, d)$ with $\mu > 0$, $n, \epsilon, q \in (0, 1)$, and $d \ge 0$, the limit*
   $$
   C'_p(d) := \lim_{\theta \downarrow 0} \frac{C_p(d)}{\theta c}
   $$
   *exists and equals the $\theta = 0$ Palm expectation $E_{d,0}[A_d(X_0) H_1]$.*
2. *(Exact three-cut asymptotics as $\epsilon \downarrow 0$.) With $\mu = \mu(\epsilon)$ as in (1.2),*
   $$
   \lim_{\epsilon \downarrow 0} e^{\alpha_*/\epsilon}\,C'_p(d_1)
   = -q n(1-n)(1-p)\,\eta_*(1-\eta_*)\bigl[1 - n(1-\eta_*)\bigr] < 0,
   \tag{1.3}
   $$
   $$
   \lim_{\epsilon \downarrow 0} e^{(\alpha_* - \alpha_2)/\epsilon}\,C'_p\bigl(d_2(\epsilon)\bigr)
   = q n(1-n)(1-p)\,(\eta_2 - \eta_*)\bigl(1 - H_{\mathrm{bg}} - \eta_2 - \eta_*\bigr) > 0,
   \tag{1.4}
   $$
   $$
   \lim_{\epsilon \downarrow 0} \frac{C'_p\bigl(d_3(\epsilon)\bigr)}{\epsilon \log(1/\epsilon)}
   = \frac{1-n}{1 - n(1-\eta_3)}\,n(1-p)\,\eta_3(1 - 2\eta_3) < 0.
   \tag{1.5}
   $$
3. *(Strict finite-parameter existence.) Consequently, for every sufficiently small $\epsilon > 0$, and then (with $\epsilon$, $\mu(\epsilon)$, $d_1$, $d_2(\epsilon)$, $d_3(\epsilon)$ held fixed) for every sufficiently small $\theta \in (0, 1)$, the single admissible ETAS model $(\mu(\epsilon), n, \epsilon, \theta, q)$ satisfies*
   $$
   0 = d_1 < d_2(\epsilon) < d_3(\epsilon), \qquad
   C_p(d_1) < 0, \qquad
   C_p\bigl(d_2(\epsilon)\bigr) > 0, \qquad
   C_p\bigl(d_3(\epsilon)\bigr) < 0.
   \tag{1.6}
   $$

**Explicit rational specialization for PC-90990 ($p = 1/5$).**
Take
$$
n = \frac{4}{5}, \qquad q = \frac{1}{2}, \qquad p = \frac{1}{5}, \qquad
\eta_2 = \frac{3}{5}, \qquad \eta_* = \frac{11}{20}, \qquad \eta_3 = \frac{21}{40}.
$$
Then $\frac{1}{2} < \frac{21}{40} < \frac{11}{20} < \frac{3}{5} < 1$, $H_{\mathrm{bg}} = -\frac{99}{500}$, and $\eta_2 + \eta_* = \frac{23}{20} < \frac{599}{500} = 1 - H_{\mathrm{bg}}$. With $\mu(\epsilon) = (20/11)^{1/\epsilon}$, $d_1 = 0$, $d_2(\epsilon) = \epsilon^{-1}\log(5/3)$, and $d_3(\epsilon) = \epsilon^{-1}\log(40/21)$, equations (1.3)–(1.5) evaluate to exact rational constants:
$$
L_1 = -\frac{792}{78125} < 0, \qquad
L_2 = +\frac{12}{78125} > 0, \qquad
L_3 = -\frac{21}{3875} < 0.
\tag{1.7}
$$
*(Alternatively, the proposers' own $n = q = 1/2$ also satisfies (1.1) with $\eta_2 = 11/20$, $\eta_* = 13/25$, $\eta_3 = 51/100$, giving $H_{\mathrm{bg}} = -78/625$ and strictly signed rational limits.)*

**Remark (Four-cut $(-, +, -, +)$ pattern).** For any fixed admissible model $(\mu(\epsilon), n, \epsilon, \theta, q)$ satisfying (1.6), Theorem B of Zhang and Cui gives $\lim_{d\to\infty} C_p(d)/(\theta c e^{-\epsilon d}) = n(p^\epsilon - p)/(1 - n\theta b) > 0$, where $b = 2\epsilon/[(1+\epsilon)(1+2\epsilon)]$. Thus there also exists $d_4 > d_3(\epsilon)$ with $C_p(d_4) > 0$, producing four strict alternating signs $(-, +, -, +)$.

### 1.4 Physical mechanism

Why do three finite scales separate into $(-, +, -)$ when $\theta \downarrow 0$ and $\mu = e^{\alpha_*/\epsilon}$?

- At $\theta = 0$, the ancestor-correlation term $T_1 = O(\theta)$ vanishes, leaving purely the **replacement competition** between $X_0$'s own descendants (parent score $H_u$) and the pre-existing old future's next retained event (parent score $H_o$).
- Because $\mu = e^{\alpha_*/\epsilon}$ is exponentially large, the stationary background events with marks $x \le \alpha_*/\epsilon$ occur in huge numbers and concentrate by the law of large numbers onto a deterministic birth intensity $\Lambda_{\mathrm{bg}} \approx \lambda_* \mu$ with **strictly negative** mean parent score $H_{\mathrm{bg}} = -n\eta_*(1-\eta_*) < 0$ (since the rare ultra-giant events $x > \alpha_*/\epsilon$ carrying the positive tail of $h$ do not occur on $O(1)$ time windows).
- **At $d_1 = 0$ ($\mu r_1 \gg 1$):** Waiting time $T \sim (\lambda_* \mu)^{-1} \ll 1$ suppresses multi-generation cascades. Direct children of $X_0$ saturate at $x_{\mathrm{sat}} \approx \alpha_*/\epsilon$. Averaging $h(x) - H_{\mathrm{bg}}$ over $[0, \alpha_*/\epsilon]$ leaves a net negative score because the immigrant fraction $1 - n(1-\eta_*) > 0$ dilutes $|H_{\mathrm{bg}}|$ below the direct-child negative average $-\eta_*$: $C'(d_1) < 0$.
- **At $d_2 = \alpha_2/\epsilon$ ($0 < \alpha_2 < \alpha_*$, still $\mu r_2 \gg 1$):** Waiting time $T \sim (\lambda_* \mu r_2)^{-1} \ll 1$ still suppresses hidden grandchildren, and saturation still cuts off at $x_{\mathrm{sat}} \approx \alpha_*/\epsilon$. However, raising the cutoff to $d_2$ eliminates the strongly negative parents $x \in [0, \alpha_2/\epsilon]$ from $X_0$'s own marks while the background score remains frozen at $H_{\mathrm{bg}} < 0$. Because $h(x)$ on $[\alpha_2/\epsilon, \alpha_*/\epsilon]$ is closer to $0$ than $H_{\mathrm{bg}}$ is, replacing a background event (score $H_{\mathrm{bg}}$) by $X_0$'s direct child (score $h(x) > H_{\mathrm{bg}}$) yields a **strictly positive** net signal: $C'(d_2) > 0$.
- **At $d_3 = \alpha_3/\epsilon$ ($\alpha_* < \alpha_3 < \log 2$, now $\mu r_3 \ll 1$):** The background retained-event rate drops to $L r_3 \ll 1$, so $T \to \infty$ and hidden cascades turn on at full strength in **both** $X_0$'s subtree and the singleton background. A remarkable exact cancellation occurs: the negative hidden-parent score from $X_0$'s own multi-generation descendants cancels identically against the negative background singleton score $E[H_b] \to -n\eta_3(1-\eta_3)$, leaving purely $X_0$'s direct-child score $h(d_3) = 1 - 2\eta_3$. Since $\alpha_3 < \log 2$, $1 - 2\eta_3 < 0$, pulling the signal back to **strictly negative**: $C'(d_3) < 0$.
- **At $d_4 \to \infty$:** Once $d_4 > (\log 2)/\epsilon$, $h(d_4) > 0$, restoring $C(d_4) > 0$.

---

## 2. Palm Representation and the $\theta \downarrow 0$ Right Derivative

### 2.1 Retained Palm construction and Rao–Blackwell identity

Recall the standard Campbell–Mecke cluster Palm construction (Zhang and Cui, Sections 3–4). Sampling a typical retained event at cutoff $d$ by event count under $P_{d,\theta}$ and shifting it to time $0$ produces:
1. Selected mark $X_0 \sim f_d$, and generation depth $J \sim \mathrm{Geom}(1-n)$ with $P(J = j) = (1-n)n^j$ ($j \ge 0$), independent of $X_0$.
2. Backward delays $D_1, \dots, D_J \stackrel{\mathrm{iid}}{\sim} g$, independent of $(J, X_0)$ and all marks, placing ancestor $i$ ($1 \le i \le J$) at time $-S_i := -(D_1 + \dots + D_i)$.
3. Backward ancestor marks $(X_{-1}, \dots, X_{-J})$ generated sequentially from $X_0$ by the Markov transition kernel
   $$
   P(X_{-i} \in dx \mid X_{-(i-1)} = y) = f_*(x)\bigl[1 + \theta h(x)v(y)\bigr]\,dx \qquad (1 \le i \le J).
   \tag{2.1}
   $$
4. Conditionally independent ordinary ETAS descendant trees attached to $X_0$ (at time $0$) and to each path ancestor $X_{-i}$ (at time $-S_i$, representing all offspring in addition to the singled-out path child), superposed with an independent copy of the stationary ETAS process (all other immigrant clusters).

Let $T_1 > 0$ be the time of the first retained event ($x \ge d$) strictly after time $0$ across all families, and let $H_1$ be the score $h(x_{\mathrm{par}})$ of its direct parent (with $H_1 := 0$ if it is an immigrant). Reveal births chronologically, revealing for each birth its parent and whether its mark satisfies $x \ge d$ before revealing the exact mark conditional on passing. At the first passing birth after $0$, conditional on its identity (hence on $H_1$) and on passing, its mark density is
$$
\frac{f(y)\bigl[1 + \theta H_1 v(y)\bigr]}{\int_d^\infty f(u)\bigl[1 + \theta H_1 v(u)\bigr]\,du}\,\mathbf{1}_{y \ge d}
= f_d(y)\,\frac{1 + \theta H_1 v(y)}{1 + \theta(1-r)H_1},
$$
because $\int_d^\infty f_d(u)v(u)\,du = 1 - r$. Since $\int_d^\infty f_d(y)A_d(y)\,dy = 0$ and
$$
\int_d^\infty f_d(y) A_d(y) v(y)\,dy
= \int_0^\infty e^{-u}(\mathbf{1}_{u \ge -\log p} - p)(1 - 2r e^{-u})\,du
= -2r\left(\frac{p^2}{2} - \frac{p}{2}\right) = r p(1-p) = c,
$$
we obtain $E_{d,\theta}[A_d(X_1) \mid \text{past up to } T_1,\, H_1,\, \text{pass}] = \theta c\,W_\theta(H_1)$, where
$$
W_\theta(H) := \frac{H}{1 + \theta(1-r)H}.
$$
Taking expectation over the retained Palm law yields the exact identity
$$
\frac{C_p(d)}{\theta c} = E_{d,\theta}\bigl[A_d(X_0)\,W_\theta(H_1)\bigr].
\tag{2.2}
$$

### 2.2 Lemma 1 (Continuity at $\theta = 0$ and exact $\theta = 0$ race formula)

**Lemma 1.** *Fix any $\mu > 0$, $n, \epsilon, q, p \in (0, 1)$, and $d \ge 0$. Then*
$$
C'_p(d) := \lim_{\theta \downarrow 0} \frac{C_p(d)}{\theta c} = E_{d,0}\bigl[A_d(X_0)\,H_1\bigr].
\tag{2.3}
$$
*Moreover, under the uncut $\theta = 0$ Palm law $E^0_0$ (which generates $(J, D_1\dots D_J, X_{-1}\dots X_{-J})$ with $X_{-i} \stackrel{\mathrm{iid}}{\sim} f_*$, their ordinary side trees, and the independent stationary background, all completely independent of $X_0$), let $(T, H_o)$ be the time and parent score of the first retained event after time $0$ without $X_0$'s descendants, and for $x \ge d$ let $(U, H_u)$ be the time and parent score of the first retained descendant of a mark $x$ placed at time $0$ (with $U = \infty$, $H_u = 0$ if none). Then*
$$
C'_p(d) = E^0_0\!\left[\int_d^\infty f_d(x)\,A_d(x)\,E_{x,0}\bigl[\mathbf{1}_{U < T}(H_u - H_o)\bigr]\,dx\right].
\tag{2.4}
$$

*Proof.* Restrict to $\theta \in [0, 1/2]$. Since $|H_1| \le 1$, $|A_d(X_0)| \le 1$, and $|W_\theta(H) - H| = \frac{\theta(1-r)H^2}{1+\theta(1-r)H} \le \frac{\theta}{1-\theta} \le 2\theta$, equation (2.2) gives
$$
\left|\frac{C_p(d)}{\theta c} - E_{d,\theta}\bigl[A_d(X_0) H_1\bigr]\right| \le 2\theta.
\tag{2.5}
$$
To prove $\lim_{\theta \downarrow 0} E_{d,\theta}[A_d(X_0) H_1] = E_{d,0}[A_d(X_0) H_1]$, fix any tolerance $\delta > 0$. We choose finite truncation constants $(j_0, M, B_0, m, b_0, N_0)$ independently of $\theta \in [0, 1/2]$ as follows:

1. Choose $j_0 \ge 1$ so that $P_{d,\theta}(J > j_0) = n^{j_0+1} < \delta$.
2. Choose $M > 0$ so that the probability that no passing background immigrant arrives in $(0, M]$ is $e^{-\mu r M} < \delta$.
3. Choose $B_0 > 0$ so that the expected number of background events landing in $[0, M]$ descended from immigrants born before $-B_0$, namely
   $$
   \mu M \sum_{j=1}^\infty n^j P(D_1 + \dots + D_j > B_0)
   $$
   (exact for all $\theta$ since each generation $j$ has expected mark measure $n^j f$), is $< \delta$.
4. Choose $m \ge 1$ so that the expected number of background events of generation $> m$ landing in $[0, M]$, namely $L M n^{m+1}$, is $< \delta$.
5. Choose $b_0 \ge d$ so that $P_{d,\theta}(X_0 > b_0 \text{ or } \exists\,1 \le i \le \min(J, j_0): X_{-i} > b_0) < \delta$. This holds uniformly in $\theta \in [0, 1/2]$ because $X_0 \sim f_d$ has $P(X_0 > b_0) = e^{-(b_0-d)}$ and each transition density (2.1) is bounded by $\tfrac{3}{2} f_*(x) \le 2 f_*(x)$, giving total bound $e^{-(b_0-d)} + 2 j_0 e^{-\epsilon b_0} < \delta$.
6. Increase $m$ if needed so that, on $\mathcal{G}_0 := \{J \le j_0,\, X_0 \le b_0,\, X_{-1} \le b_0, \dots, X_{-J} \le b_0\}$, the expected number of events beyond generation $m$ in the ordinary trees attached to $X_0$ and $X_{-1}, \dots, X_{-J}$ is $< \delta$. Since $K_x(dy) \le 2 f(y)\,dy$ for all $x$ and all $\theta \in [0, 1/2]$, this expectation is at most $(1 + j_0)\cdot 2 k(b_0) n^m/(1-n)$, uniform in $\theta \in [0, 1/2]$.

Let $\mathcal{T}$ denote the finite-horizon, finite-depth configuration consisting of $X_0$, $J$, $(D_1, \dots, D_J)$, $(X_{-1}, \dots, X_{-J})$, all background immigrants in $[-B_0, M]$ together with their descendant trees up to generation $m$, and the ordinary descendant trees of $X_0, X_{-1}, \dots, X_{-J}$ up to generation $m$. Let $N_{\mathrm{vis}}$ be the total number of events in $\mathcal{T}$. On $\mathcal{G}_0$, the expected total number of events in all background clusters rooted in $[-B_0, M]$ is $\mu(B_0+M)/(1-n)$, and the expected total number of events in the trees of $X_0, X_{-1}, \dots, X_{-J}$ is at most $(1+j_0)\cdot 2 k(b_0)/(1-n)$. Hence by Markov's inequality we can choose $N_0$ independently of $\theta \in [0, 1/2]$ so that $P_{d,\theta}(\mathcal{G}_0 \cap \{N_{\mathrm{vis}} > N_0\}) < \delta$.

Let $\mathcal{A}_{\mathcal{T}} := \mathcal{G}_0 \cap \{N_{\mathrm{vis}} \le N_0\} \cap \{\text{a passing background immigrant lands in } (0, M]\}$ (which is $\mathcal{T}$-measurable), and let $\mathcal{B}_{\mathrm{out}}$ be the event that no omitted background event from before $-B_0$ or generation $> m$ lands in $[0, M]$ and no event beyond generation $m$ occurs in the trees of $X_0, X_{-1}, \dots, X_{-J}$. By items 1–6, $P_{d,\theta}((\mathcal{A}_{\mathcal{T}} \cap \mathcal{B}_{\mathrm{out}})^c) < 7\delta$ for every $\theta \in [0, 1/2]$. On $\mathcal{A}_{\mathcal{T}} \cap \mathcal{B}_{\mathrm{out}}$, the first retained event after time $0$ lies in $(0, M]$ and belongs to $\mathcal{T}$, so $A_d(X_0) H_1 = \Psi(\mathcal{T})$ for a deterministic $\mathcal{T}$-measurable functional $|\Psi(\mathcal{T})| \le 1$.

Finally, because $\int_0^\infty K_x(dy) = 1 = \int_0^\infty f(y)\,dy$ for every $x$, the total Poisson offspring intensity $k(x)$ of every node is independent of $\theta$. The exact Radon–Nikodym derivative of the law of $\mathcal{T}$ under $P_{d,\theta}$ with respect to $P_{d,0}$ is therefore simply the product of mark-kernel factors
$$
\frac{dP_{d,\theta}\big|_{\mathcal{T}}}{dP_{d,0}\big|_{\mathcal{T}}}
= \prod_{i=1}^J \bigl[1 + \theta h(X_{-i}) v(X_{-(i-1)})\bigr]
  \prod_{(u \to w) \in \mathcal{E}(\mathcal{T})} \bigl[1 + \theta h(X_u) v(X_w)\bigr].
$$
On $\mathcal{A}_{\mathcal{T}}$ there are at most $N_0 + j_0$ factors, each in $[1-\theta, 1+\theta]$, so
$$
\left|\frac{dP_{d,\theta}\big|_{\mathcal{T}}}{dP_{d,0}\big|_{\mathcal{T}}} - 1\right|
\le \max\bigl((1+\theta)^{N_0+j_0} - 1,\ 1 - (1-\theta)^{N_0+j_0}\bigr) =: \rho_{N_0,j_0}(\theta) \longrightarrow 0
\qquad (\theta \downarrow 0).
$$
Consequently,
$$
\bigl|E_{d,\theta}[A_d(X_0) H_1] - E_{d,0}[A_d(X_0) H_1]\bigr|
\le 2 P_{d,\theta}\bigl((\mathcal{A}_{\mathcal{T}}\cap\mathcal{B}_{\mathrm{out}})^c\bigr)
  + 2 P_{d,0}\bigl((\mathcal{A}_{\mathcal{T}}\cap\mathcal{B}_{\mathrm{out}})^c\bigr)
  + \rho_{N_0,j_0}(\theta)
\le 28\delta + \rho_{N_0,j_0}(\theta).
$$
Letting $\theta \downarrow 0$ and then $\delta \downarrow 0$ proves (2.3) via (2.5).

For (2.4), observe that at $\theta = 0$ all non-path marks are i.i.d. $f$ and all ancestor marks are i.i.d. $f_*$, independent of $X_0 \sim f_d$. Since the delay density $g$ is continuous, $P(U = T < \infty) = 0$, so $H_1 = H_o + \mathbf{1}_{U < T}(H_u - H_o)$ almost surely. Because $X_0$ is independent of $(T, H_o)$ and $E_{d,0}[A_d(X_0)] = 0$, we have $E_{d,0}[A_d(X_0) H_o] = 0$, yielding (2.4). $\square$

---

## 3. Pruned Stationary Background Concentration at $\mu = e^{\alpha_*/\epsilon}$

From this point through Section 5 we work exclusively at $\theta = 0$, fix $n, q, p \in (0, 1)$ and $\alpha_* > 0$, write $\eta_* := e^{-\alpha_*}$, and set $\mu = \mu(\epsilon) = e^{\alpha_*/\epsilon}$. Define
$$
\lambda_* := \frac{1}{1 - n(1 - \eta_*)}, \qquad H_{\mathrm{bg}} := -n\eta_*(1 - \eta_*).
\tag{3.1}
$$
For the independent stationary background process at $\theta = 0$, let $\{(t_i, x_i)\}$ enumerate its events, and define the birth intensity and signed birth intensity at time $t \ge 0$ due to background events born before time $0$ plus background immigrants:
$$
\Lambda_{\mathrm{bg}}(t) := \mu + \sum_{t_i < 0} k(x_i) g(t - t_i), \qquad
B_{\mathrm{bg}}(t) := \sum_{t_i < 0} k(x_i) h(x_i) g(t - t_i).
$$

**Lemma 2 (Background concentration).** *As $\epsilon \downarrow 0$ with $\mu = e^{\alpha_*/\epsilon}$,*
$$
\frac{\Lambda_{\mathrm{bg}}(0)}{\mu} \xrightarrow{\ P\ } \lambda_*, \qquad
\frac{B_{\mathrm{bg}}(0)}{\mu} \xrightarrow{\ P\ } \lambda_* H_{\mathrm{bg}}, \qquad
\frac{B_{\mathrm{bg}}(0)}{\Lambda_{\mathrm{bg}}(0)} \xrightarrow{\ P\ } H_{\mathrm{bg}}.
\tag{3.2}
$$

*Proof.* Set the pruning threshold
$$
x_{\mathrm{cut}} := \frac{\alpha_*}{\epsilon} + \frac{1}{2}\log\frac{1}{\epsilon},
\tag{3.3}
$$
and split every stationary background immigrant cluster at the first crossing of mark $x_{\mathrm{cut}}$:
- **Pruned process $\mathcal{P}_{\mathrm{pruned}}$:** Keep every immigrant and recursively expand only children of events whose mark satisfies $x \le x_{\mathrm{cut}}$ (events with $x > x_{\mathrm{cut}}$ remain as leaves of $\mathcal{P}_{\mathrm{pruned}}$ with zero pruned offspring).
- **Excess trees $\mathcal{P}_{\mathrm{excess}}$:** For every leaf of $\mathcal{P}_{\mathrm{pruned}}$ whose mark satisfies $x > x_{\mathrm{cut}}$, attach its full unpruned ETAS descendant tree.

Their union is identically the original stationary background, so $\Lambda_{\mathrm{bg}}(0) = \Lambda_{\mathrm{pruned}}(0) + \Lambda_{\mathrm{excess}}(0)$ and $B_{\mathrm{bg}}(0) = B_{\mathrm{pruned}}(0) + B_{\mathrm{excess}}(0)$.

**Part 1: Concentration of $\mathcal{P}_{\mathrm{pruned}}$.**
Write $k_c(x) := k(x)\mathbf{1}_{x \le x_{\mathrm{cut}}}$. Every event in $\mathcal{P}_{\mathrm{pruned}}$ has independent mark density $f(x) = e^{-x}$ on $[0, \infty)$ (because marks are revealed independently of parentage at $\theta = 0$). The mean number of pruned children per event is
$$
n_c := \int_0^{x_{\mathrm{cut}}} f(x) k(x)\,dx = n\bigl(1 - e^{-\epsilon x_{\mathrm{cut}}}\bigr) = n(1 - \eta_*) + O\bigl(\epsilon \log(1/\epsilon)\bigr),
$$
since $e^{-\epsilon x_{\mathrm{cut}}} = \eta_* e^{-\frac{1}{2}\epsilon\log(1/\epsilon)} = \eta_* + O(\epsilon\log(1/\epsilon))$. Thus the stationary event intensity of $\mathcal{P}_{\mathrm{pruned}}$ is $\tilde{L}_c := \mu/(1 - n_c)$, and Campbell's theorem gives
$$
E\bigl[\Lambda_{\mathrm{pruned}}(0)\bigr] = \mu + \tilde{L}_c n_c \int_0^\infty g(u)\,du = \tilde{L}_c = \mu\bigl(\lambda_* + O(\epsilon\log(1/\epsilon))\bigr),
$$
$$
E\bigl[B_{\mathrm{pruned}}(0)\bigr] = \tilde{L}_c \int_0^{x_{\mathrm{cut}}} f(x) k(x) h(x)\,dx
= \tilde{L}_c \bigl(-n e^{-\epsilon x_{\mathrm{cut}}}(1 - e^{-\epsilon x_{\mathrm{cut}}})\bigr)
= \mu\bigl(\lambda_* H_{\mathrm{bg}} + O(\epsilon\log(1/\epsilon))\bigr).
$$

To bound the variance, consider a single pruned cluster rooted at an immigrant of mark $X_0 \sim f$ at time $-s < 0$, with relative birth times $\tau_i \ge 0$ and marks $X_i$. Its contribution to $\Lambda_{\mathrm{pruned}}(0)$ is $Y(s) := \sum_{i:\,\tau_i < s} k_c(X_i) g(s - \tau_i)$, and its contribution to $B_{\mathrm{pruned}}(0)$ satisfies $|Y_B(s)| \le Y(s)$. Since immigrants arrive as an independent Poisson process of rate $\mu$ on $(-\infty, 0)$, Campbell's variance formula yields
$$
\mathrm{Var}\bigl(\Lambda_{\mathrm{pruned}}(0)\bigr) = \mu \int_0^\infty E\bigl[Y(s)^2\bigr]\,ds,
\qquad
\mathrm{Var}\bigl(B_{\mathrm{pruned}}(0)\bigr) \le \mu \int_0^\infty E\bigl[Y(s)^2\bigr]\,ds.
$$
Using $g \le q$ and $\int_0^\infty g = 1$, for every pair $i, j$ in the cluster we have $\int_{\max(\tau_i, \tau_j)}^\infty g(s - \tau_i) g(s - \tau_j)\,ds \le q$, whence
$$
\int_0^\infty Y(s)^2\,ds \le q\,W_{\mathrm{tot}}^2, \qquad W_{\mathrm{tot}} := \sum_{i \in \mathrm{cluster}} k_c(X_i).
$$
Decomposing $W_{\mathrm{tot}} = k_c(X_0) + \sum_{r=1}^{M_0} W_{\mathrm{tot}}^{(r)}$ where $M_0 \mid X_0 \sim \mathrm{Poisson}(k_c(X_0))$ and $W_{\mathrm{tot}}^{(r)}$ are i.i.d. copies of $W_{\mathrm{tot}}$:
- $E[W_{\mathrm{tot}}] = n_c + n_c E[W_{\mathrm{tot}}] \implies E[W_{\mathrm{tot}}] = \frac{n_c}{1-n_c}$.
- $E[W_{\mathrm{tot}} \mid X_0] = \frac{k_c(X_0)}{1-n_c}$ and $\mathrm{Var}(W_{\mathrm{tot}} \mid X_0) = k_c(X_0) E[W_{\mathrm{tot}}^2]$ (compound Poisson variance). Taking expectation over $X_0$ gives
  $$
  E[W_{\mathrm{tot}}^2] = \frac{E[k_c(X_0)^2]}{(1-n_c)^2} + n_c E[W_{\mathrm{tot}}^2]
  \implies E[W_{\mathrm{tot}}^2] = \frac{E[k_c(X_0)^2]}{(1-n_c)^3}.
  $$
Now bound $k_c(x) \le K_c := k(x_{\mathrm{cut}})$:
$$
K_c = n\epsilon \exp\!\left((1-\epsilon)\Bigl(\frac{\alpha_*}{\epsilon} + \frac{1}{2}\log\frac{1}{\epsilon}\Bigr)\right)
= n e^{-\alpha_*} \epsilon^{\frac{1+\epsilon}{2}} \mu \le n \eta_* \epsilon^{1/2}\,\mu.
$$
Hence $E[k_c(X_0)^2] \le K_c E[k_c(X_0)] = K_c n_c \le n K_c$, and therefore
$$
\mathrm{Var}\!\left(\frac{\Lambda_{\mathrm{pruned}}(0)}{\mu}\right)
\le \frac{q E[W_{\mathrm{tot}}^2]}{\mu}
\le \frac{q n}{(1-n)^3}\,\frac{K_c}{\mu}
\le \frac{q n^2 \eta_*}{(1-n)^3}\,\epsilon^{1/2} \longrightarrow 0.
$$
The identical bound holds for $\mathrm{Var}(B_{\mathrm{pruned}}(0)/\mu)$. Chebyshev's inequality thus gives $\Lambda_{\mathrm{pruned}}(0)/\mu \xrightarrow{P} \lambda_*$ and $B_{\mathrm{pruned}}(0)/\mu \xrightarrow{P} \lambda_* H_{\mathrm{bg}}$.

**Part 2: Vanishing of $\mathcal{P}_{\mathrm{excess}}$.**
The roots of $\mathcal{P}_{\mathrm{excess}}$ form a stationary marked point process of intensity $\tilde{L}_c e^{-x}\,dx$ on $x > x_{\mathrm{cut}}$. Set $M := \epsilon^{-1/4}$.
- The expected number of excess roots born in $[-M, 0]$ is
  $$
  M\,\tilde{L}_c e^{-x_{\mathrm{cut}}}
  = \epsilon^{-1/4}\cdot \frac{e^{\alpha_*/\epsilon}}{1 - n_c}\cdot e^{-\alpha_*/\epsilon}\epsilon^{1/2}
  = \frac{\epsilon^{1/4}}{1 - n_c} \le \frac{\epsilon^{1/4}}{1 - n} \longrightarrow 0.
  $$
  Thus with probability $1 - O(\epsilon^{1/4})$ no excess root occurs in $[-M, 0]$.
- Each excess root born at time $-u < -M$ with mark $x > x_{\mathrm{cut}}$ generates an unpruned ETAS descendant tree whose generation-$j$ children ($j \ge 1$) arrive at time $0$ at expected rate $k(x) n^{j-1} g^{*j}(u)$. Integrating over $u \in (M, \infty)$ and $x \in (x_{\mathrm{cut}}, \infty)$ gives the exact expected birth rate at time $0$ from excess roots born before $-M$:
  $$
  E\bigl[\Lambda_{\mathrm{excess},\,<-M}(0)\bigr]
  = \tilde{L}_c \int_{x_{\mathrm{cut}}}^\infty e^{-x} k(x)\,dx \sum_{j=1}^\infty n^{j-1} \int_M^\infty g^{*j}(u)\,du
  = \tilde{L}_c\,n e^{-\epsilon x_{\mathrm{cut}}} \sum_{j=1}^\infty n^{j-1} P(D_1 + \dots + D_j > M).
  $$
  Since $\tilde{L}_c n e^{-\epsilon x_{\mathrm{cut}}} \le \frac{n}{1-n}\mu$ and $\sum_{j=1}^\infty n^{j-1} P(D_1 + \dots + D_j > \epsilon^{-1/4}) \to 0$ by dominated convergence, $E[\Lambda_{\mathrm{excess},\,<-M}(0)]/\mu \to 0$.

Since $|B_{\mathrm{excess},\,<-M}(0)| \le \Lambda_{\mathrm{excess},\,<-M}(0)$, Markov's inequality implies $\Lambda_{\mathrm{excess}}(0)/\mu \xrightarrow{P} 0$ and $B_{\mathrm{excess}}(0)/\mu \xrightarrow{P} 0$. Combining Parts 1 and 2 gives (3.2). $\square$

---

## 4. Exact Asymptotics at Low and Intermediate Cuts ($d_1 = 0$ and $d_2 = \alpha_2/\epsilon$)

**Proposition 1.** *Fix $n, q, p \in (0, 1)$, $\alpha_* > 0$, and any $\alpha \in [0, \alpha_*)$. Write $\eta := e^{-\alpha}$, $\eta_* := e^{-\alpha_*}$, $\mu(\epsilon) = e^{\alpha_*/\epsilon}$, and $d(\epsilon) := \alpha/\epsilon$. Then*
$$
\lim_{\epsilon \downarrow 0} e^{(\alpha_* - \alpha)/\epsilon}\,C'_p\bigl(d(\epsilon)\bigr)
= q n(1-n)(1-p)\,(\eta - \eta_*)\bigl(1 - H_{\mathrm{bg}} - \eta - \eta_*\bigr).
\tag{4.1}
$$
*In particular, taking $\alpha = 0$ ($\eta = 1$) gives (1.3), and taking $\alpha = \alpha_2$ ($\eta = \eta_2$) under (1.1) gives (1.4).*

*Proof.* Set $r := e^{-d(\epsilon)} = e^{-\alpha/\epsilon}$, so $\mu r = e^{(\alpha_* - \alpha)/\epsilon} \to \infty$. Under $E^0_0$, define the scaled ancestor marks $y_i := \epsilon X_{-i} \stackrel{\mathrm{iid}}{\sim} \mathrm{Exp}(1)$ ($1 \le i \le J$) and set $Y_{\max} := \max_{1 \le i \le J} y_i$ (with $Y_{\max} := 0$ when $J = 0$). Note that
$$
P^0_0(Y_{\max} < y) = \sum_{j=0}^\infty (1-n)n^j (1 - e^{-y})^j = \frac{1-n}{1 - n(1 - e^{-y})},
\tag{4.2}
$$
so $Y_{\max}$ has an atom $1-n$ at $0$ and a bounded density $\frac{n(1-n)e^{-y}}{[1-n(1-e^{-y})]^2} \le \frac{n}{1-n}$ on $(0, \infty)$. In particular, $P^0_0(Y_{\max} < \alpha_*) = (1-n)\lambda_*$.

### Step 1: Universal deterministic bound and domination by $T_{\mathrm{imm}}$

For any $t > 0$ and $s \in [-1, 1]$, define
$$
\Phi_\epsilon(t, s) := (\mu r) \int_d^\infty f_d(x)\,A_d(x)\,E_{x,0}\bigl[\mathbf{1}_{U < t}(H_u - s)\bigr]\,dx.
\tag{4.3}
$$
For any $x \ge d$, the expected number of retained descendants of $x$ arriving before time $t$ across all generations $j \ge 1$ is
$$
\sum_{j=1}^\infty r k(x) n^{j-1} G^{*j}(t) \le \frac{r k(x)}{1-n} G(t),
$$
where $G(t) = \int_0^t g(u)\,du = 1 - (1+t)^{-q} \le q t$ and we used $G^{*j}(t) \le G(t)$. Therefore $P_{x,0}(U < t) \le \frac{r k(x)}{1-n} G(t)$. Integrating against $f_d(x)\,dx = r^{-1} e^{-x}\,dx$ and noting that $r^{-1} e^{-x} \cdot r k(x) = n\epsilon e^{-\epsilon x}$ is integrable on $[d, \infty)$ with integral $n\eta$, we obtain
$$
\int_d^\infty f_d(x)\,P_{x,0}(U < t)\,dx
\le \int_d^\infty r^{-1} e^{-x}\,\frac{r k(x)}{1-n} G(t)\,dx
= \frac{n\eta}{1-n}\,G(t) \le \frac{n}{1-n}\,G(t).
\tag{4.4}
$$
Since $|A_d(x)| \le 1$ and $|H_u - s| \le 2$, equation (4.4) gives the exact uniform bound
$$
\bigl|\Phi_\epsilon(t, s)\bigr| \le \frac{2n}{1-n}\,(\mu r)\,G(t) \le \frac{2nq}{1-n}\,(\mu r\,t),
\tag{4.5}
$$
and similarly, for any $s_1, s_2 \in [-1, 1]$,
$$
\bigl|\Phi_\epsilon(t, s_1) - \Phi_\epsilon(t, s_2)\bigr| \le \frac{n}{1-n}\,|s_1 - s_2|\,(\mu r)\,G(t).
\tag{4.6}
$$
Now let $T_{\mathrm{imm}} \sim \mathrm{Exp}(\mu r)$ be the first passing background immigrant after time $0$. Since new passing immigrants are part of the old future, we have $T \le T_{\mathrm{imm}}$ pointwise, and $T_{\mathrm{imm}}$ is independent of the entire past $\mathcal{F}_0$ and of all ancestors. Writing $W_{\mathrm{imm}} := \mu r\,T_{\mathrm{imm}} \sim \mathrm{Exp}(1)$, equation (4.5) yields the uniform $L^2$-domination
$$
\bigl|\Phi_\epsilon(T, H_o)\bigr| \le \frac{2nq}{1-n}\,W_{\mathrm{imm}}.
\tag{4.7}
$$

### Step 2: Negligibility of $\{Y_{\max} \ge \alpha_* - \delta\}$

Fix any $\delta \in \bigl(0, \tfrac{1}{2}(\alpha_* - \alpha)\bigr)$.
- On $\{|Y_{\max} - \alpha_*| \le \delta\}$, independence of $W_{\mathrm{imm}}$ from $Y_{\max}$ and (4.7) give
  $$
  E^0_0\bigl[\mathbf{1}_{|Y_{\max} - \alpha_*| \le \delta}\,|\Phi_\epsilon(T, H_o)|\bigr]
  \le \frac{2nq}{1-n}\,P^0_0(|Y_{\max} - \alpha_*| \le \delta)
  \le \frac{4 n^2 q}{(1-n)^2}\,\delta.
  \tag{4.8}
  $$
- On $\{Y_{\max} > \alpha_* + \delta\}$, let $j_* \in \{1, \dots, J\}$ achieve $Y_{\max}$ at age $S_{j_*}$. Set $s_\epsilon := \exp\bigl(\frac{\delta}{2(1+q)\epsilon}\bigr)$.
  - For $\{S_{j_*} > s_\epsilon\}$: $P(S_{j_*} > s_\epsilon \mid J) \le J\,P(D_1 > s_\epsilon/J) \le J^{1+q} s_\epsilon^{-q}$. Since $E[J^{1+q}] < \infty$, $P(S_{j_*} > s_\epsilon) \to 0$, so by independence from $W_{\mathrm{imm}}$ its contribution to $E^0_0[|\Phi_\epsilon(T, H_o)|]$ vanishes as $\epsilon \downarrow 0$.
  - For $\{Y_{\max} > \alpha_* + \delta,\ S_{j_*} \le s_\epsilon\}$: since $x \mapsto e^{(1-\epsilon)x}$ is increasing, ancestor $j_*$ alone emits direct passing children on $t \in [0, 1]$ at rate at least
    $$
    r k\bigl((\alpha_* + \delta)/\epsilon\bigr)\,g(s_\epsilon + 1)
    = n\epsilon e^{-\alpha_* - \delta} e^{(\alpha_* - \alpha + \delta)/\epsilon} \cdot q(2 + s_\epsilon)^{-1-q}
    \ge c_0 \epsilon\,e^{\frac{\delta}{2\epsilon}}\,(\mu r)
    $$
    for a constant $c_0 > 0$ independent of $\epsilon$. Hence $P(T > t \mid \text{ancestors}) \le \exp(-c_0 \epsilon e^{\frac{\delta}{2\epsilon}} \mu r t)$ for $t \in [0, 1]$, so $\mu r\,T \xrightarrow{P} 0$ on $\{Y_{\max} > \alpha_* + \delta,\ S_{j_*} \le s_\epsilon\}$. By (4.7) and dominated convergence, the contribution of $\{Y_{\max} > \alpha_* + \delta\}$ tends to $0$ as $\epsilon \downarrow 0$.

### Step 3: Law of $(T, H_o)$ on $\{Y_{\max} < \alpha_* - \delta\}$

Let $\Lambda_{\mathrm{old}}(t) := \Lambda_{\mathrm{bg}}(t) + \Lambda_{\mathrm{anc}}(t)$ and $B_{\mathrm{old}}(t) := B_{\mathrm{bg}}(t) + B_{\mathrm{anc}}(t)$ denote the total and signed birth intensities at time $t \ge 0$ from all pre-zero sources (background plus path ancestors and their ordinary side trees) and new immigrants.

On $\{Y_{\max} < \alpha_* - \delta\}$, every path ancestor $i \in \{1, \dots, J\}$ has productivity $k(y_i/\epsilon) \le n\epsilon e^{(\alpha_* - \delta)/\epsilon} = n\epsilon e^{-\delta/\epsilon}\,\mu$. Its ordinary side tree has expected total descendant productivity at most $k(y_i/\epsilon)/(1-n)$, and since $g \le q$, the expected contribution of ancestor $i$ and its entire side tree to $\Lambda_{\mathrm{anc}}(0)$ is at most $\frac{q}{1-n} k(y_i/\epsilon) \le \frac{qn\epsilon}{1-n} e^{-\delta/\epsilon}\,\mu$. Summing over $i = 1, \dots, J$ gives
$$
E^0_0\left[\mathbf{1}_{Y_{\max} < \alpha_* - \delta}\,\frac{\Lambda_{\mathrm{anc}}(0)}{\mu}\right]
\le E[J]\,\frac{qn\epsilon}{1-n}\,e^{-\delta/\epsilon} \longrightarrow 0.
$$
Since $|B_{\mathrm{anc}}(0)| \le \Lambda_{\mathrm{anc}}(0)$, Lemma 2 implies that on $\{Y_{\max} < \alpha_* - \delta\}$,
$$
\frac{\Lambda_{\mathrm{old}}(0)}{\mu} \xrightarrow{\ P\ } \lambda_*, \qquad
\frac{B_{\mathrm{old}}(0)}{\mu} \xrightarrow{\ P\ } \lambda_* H_{\mathrm{bg}}, \qquad
\frac{B_{\mathrm{old}}(0)}{\Lambda_{\mathrm{old}}(0)} \xrightarrow{\ P\ } H_{\mathrm{bg}}.
\tag{4.9}
$$
Define the good past event $\mathcal{E}_{\mathrm{good}} := \{Y_{\max} < \alpha_* - \delta\} \cap \bigl\{\frac{1}{2}\lambda_* \mu \le \Lambda_{\mathrm{old}}(0) \le 2\lambda_* \mu\bigr\}$; by (4.9), $P^0_0(\{Y_{\max} < \alpha_* - \delta\} \setminus \mathcal{E}_{\mathrm{good}}) \to 0$, so by (4.7) its complement inside $\{Y_{\max} < \alpha_* - \delta\}$ contributes $o(1)$.

Next, given the pre-zero past $\mathcal{F}_0$, let $(T', H'_o)$ be the time and parent score of the first passing birth after time $0$ coming from pre-zero sources or new immigrants (ignoring children of failed births born in $(0, T')$). Because every birth at $\theta = 0$ passes independently with probability $r$, passing births (intensity $r\Lambda_{\mathrm{old}}(t)$) and failed births (intensity $(1-r)\Lambda_{\mathrm{old}}(t)$) from pre-zero sources and new immigrants are conditionally independent Poisson processes given $\mathcal{F}_0$.
- Since $g(u+t)/g(u) = (1 + \frac{t}{1+u})^{-1-q} \in [(1+t)^{-1-q}, 1]$ for all $u \ge 0$ and $t \ge 0$, we have the exact pointwise inequalities
  $$
  (1+t)^{-1-q}\Lambda_{\mathrm{old}}(0) \le \Lambda_{\mathrm{old}}(t) \le \Lambda_{\mathrm{old}}(0),
  \qquad
  \bigl|B_{\mathrm{old}}(t) - B_{\mathrm{old}}(0)\bigr| \le \bigl(1 - (1+t)^{-1-q}\bigr)\Lambda_{\mathrm{old}}(0).
  \tag{4.10}
  $$
  In particular,
  $$
  \left|\frac{B_{\mathrm{old}}(t)}{\Lambda_{\mathrm{old}}(t)} - \frac{B_{\mathrm{old}}(0)}{\Lambda_{\mathrm{old}}(0)}\right|
  \le 2\bigl((1+t)^{1+q} - 1\bigr).
  \tag{4.11}
  $$
- Conditioned on $\mathcal{F}_0$ and $T' = t$, the failed births from pre-zero sources and new immigrants on $(0, t)$ have expected count $(1-r)\int_0^t \Lambda_{\mathrm{old}}(s)\,ds \le (1-r)t\Lambda_{\mathrm{old}}(0)$, and each failed birth has mark density $f(y)\mathbf{1}_{y < d}/(1-r)$ and expected number of passing descendants before time $t$ (across all generations $j \ge 1$) at most
  $$
  \frac{r G(t)}{1-n}\int_0^d \frac{f(y)}{1-r}\,k(y)\,dy \le \frac{r n G(t)}{(1-n)(1-r)}.
  $$
  Hence $P\bigl((T, H_o) \ne (T', H'_o) \mid \mathcal{F}_0,\, T' = t\bigr) \le \frac{n}{1-n}\,(r\Lambda_{\mathrm{old}}(0) t)\,G(t)$. Whenever $(T, H_o) \ne (T', H'_o)$ we necessarily have $T < T'$, so by (4.5) and $G(T') \le q T'$, on $\mathcal{E}_{\mathrm{good}}$:
  $$
  E\Bigl[\mathbf{1}_{(T, H_o) \ne (T', H'_o)}\,\bigl|\Phi_\epsilon(T, H_o) - \Phi_\epsilon(T', H'_o)\bigr| \Bigm| \mathcal{F}_0\Bigr]
  \le \frac{4 n q}{1-n} E\left[\frac{n q}{1-n}\,(2\lambda_* \mu r T')(\mu r T')\,T' \Bigm| \mathcal{F}_0\right]
  \le \frac{C_{n,q,\lambda_*}}{\mu r}\,E\bigl[(\mu r T')^3 \mid \mathcal{F}_0\bigr].
  $$
  Because $T' \le T_{\mathrm{imm}}$ pointwise and $E[W_{\mathrm{imm}}^3] = 6$, this error is $O((\mu r)^{-1}) = O(e^{-(\alpha_* - \alpha)/\epsilon}) \to 0$ uniformly on $\mathcal{E}_{\mathrm{good}}$.
- By Poisson thinning, conditional on $(\mathcal{F}_0, T' = t)$, $H'_o$ is independent of $X_0$'s subtree and has conditional mean $E[H'_o \mid \mathcal{F}_0, T' = t] = B_{\mathrm{old}}(t)/\Lambda_{\mathrm{old}}(t)$. Thus $E[\Phi_\epsilon(T', H'_o) \mid \mathcal{F}_0, T' = t] = \Phi_\epsilon\bigl(t,\, B_{\mathrm{old}}(t)/\Lambda_{\mathrm{old}}(t)\bigr)$. By (4.6), (4.9), (4.11), and (4.7), replacing $B_{\mathrm{old}}(T')/\Lambda_{\mathrm{old}}(T')$ by $H_{\mathrm{bg}}$ on $\mathcal{E}_{\mathrm{good}}$ changes the expectation by $o(1)$.
- Finally, by (4.9) and (4.10), for any fixed $w > 0$ we have $P(\mu r T' > w \mid \mathcal{F}_0) = \exp\bigl(-r\int_0^{w/(\mu r)} \Lambda_{\mathrm{old}}(s)\,ds\bigr) \xrightarrow{P} e^{-\lambda_* w}$ on $\mathcal{E}_{\mathrm{good}}$. Thus, conditional on $Y_{\max} < \alpha_* - \delta$, $W' := \mu r T' \xrightarrow{d} \mathrm{Exp}(\lambda_*)$.

### Step 4: Deterministic limit of $\Phi_\epsilon\bigl(w/(\mu r),\, H_{\mathrm{bg}}\bigr)$

Fix any $w > 0$ and set $t_\epsilon := w/(\mu r) = w e^{-(\alpha_* - \alpha)/\epsilon} \to 0$. Then $(\mu r) G(t_\epsilon) \to q w$. We evaluate $\Phi_\epsilon(t_\epsilon, H_{\mathrm{bg}})$:

1. **Generation $\ge 2$ descendants of $X_0$:** For any $x \ge d$, the expected number of generation $\ge 2$ passing descendants of $x$ by time $t_\epsilon$ is
   $$
   \sum_{j=2}^\infty r k(x) n^{j-1} G^{*j}(t_\epsilon) \le \frac{n}{1-n}\,r k(x)\,G(t_\epsilon)^2,
   $$
   because $D_1 + \dots + D_j \le t_\epsilon$ implies $D_1 \le t_\epsilon$ and $D_2 \le t_\epsilon$, so $G^{*j}(t_\epsilon) \le G(t_\epsilon)^2$. Integrating against $f_d(x)\,dx = r^{-1} e^{-x}\,dx$ shows that generation $\ge 2$ descendants contribute at most $O\bigl((\mu r) G(t_\epsilon)^2\bigr) = O\bigl(w^2 e^{-(\alpha_* - \alpha)/\epsilon}\bigr) \to 0$ to $\Phi_\epsilon(t_\epsilon, H_{\mathrm{bg}})$.
2. **Direct children of $X_0$:** Every passing direct child of $x$ has parent score $H_u = h(x)$, and the probability of having at least one passing direct child by time $t_\epsilon$ is exactly $1 - \exp\bigl(-r k(x) G(t_\epsilon)\bigr)$. Define the saturation threshold $x_{\mathrm{sat}}$ by $r k(x_{\mathrm{sat}}) G(t_\epsilon) = 1$, i.e.,
   $$
   x_{\mathrm{sat}} = \frac{1}{1-\epsilon}\log\!\left(\frac{1}{n\epsilon\,r G(t_\epsilon)}\right)
   = \frac{\alpha_*}{\epsilon} + \alpha_* + \log\frac{1}{n\epsilon q w} + o(1),
   \tag{4.12}
   $$
   so $\epsilon x_{\mathrm{sat}} \to \alpha_*$ and $(\mu r)\,r^{-1} e^{-x_{\mathrm{sat}}} = e^{\alpha_*/\epsilon} e^{-x_{\mathrm{sat}}} = O(\epsilon w) \to 0$.
   - *Tail $x > x_{\mathrm{sat}}$:* Bounded in magnitude by $2(\mu r)\int_{x_{\mathrm{sat}}}^\infty r^{-1} e^{-x}\,dx = 2(\mu r) r^{-1} e^{-x_{\mathrm{sat}}} = O(\epsilon w) \to 0$.
   - *Linearization error on $[d, x_{\mathrm{sat}}]$:* Using $0 \le \lambda - (1 - e^{-\lambda}) \le \frac{1}{2}\lambda^2$, the error from replacing $1 - e^{-r k(x) G(t_\epsilon)}$ by $r k(x) G(t_\epsilon)$ is bounded in magnitude by
     $$
     (\mu r) \int_d^{x_{\mathrm{sat}}} r^{-1} e^{-x} \bigl(r k(x) G(t_\epsilon)\bigr)^2\,dx
     = (\mu r) r^{-1} \bigl(n\epsilon r G(t_\epsilon)\bigr)^2 \frac{e^{(1-2\epsilon)x_{\mathrm{sat}}} - e^{(1-2\epsilon)d}}{1 - 2\epsilon}
     \le \frac{(\mu r) r^{-1} e^{-x_{\mathrm{sat}}}}{1 - 2\epsilon} = O(\epsilon w) \to 0,
     $$
     using $\bigl(n\epsilon r G(t_\epsilon) e^{(1-\epsilon)x_{\mathrm{sat}}}\bigr)^2 = 1$.
   - *Initial segment $[d, d - \log p)$:* Here $r^{-1} e^{-x} \cdot r k(x) = n\epsilon e^{-\epsilon x} \le n\epsilon$, so integrating over length $-\log p$ costs at most $O(\epsilon w) \to 0$.
   - *Main integral on $[d - \log p, x_{\mathrm{sat}}]$:* Here $A_d(x) = 1 - p$. Substituting $u = \epsilon x$ gives
     $$
     (\mu r) G(t_\epsilon)\,n(1-p) \int_{\alpha - \epsilon\log p}^{\epsilon x_{\mathrm{sat}}} e^{-u}\bigl(1 - 2e^{-u} - H_{\mathrm{bg}}\bigr)\,du
     \longrightarrow q w\,n(1-p) \int_\alpha^{\alpha_*} e^{-u}\bigl(1 - 2e^{-u} - H_{\mathrm{bg}}\bigr)\,du.
     $$
     Evaluating the elementary integral:
     $$
     \int_\alpha^{\alpha_*} e^{-u}\bigl(1 - 2e^{-u} - H_{\mathrm{bg}}\bigr)\,du
     = (\eta - \eta_*)(1 - H_{\mathrm{bg}}) - (\eta^2 - \eta_*^2)
     = (\eta - \eta_*)\bigl(1 - H_{\mathrm{bg}} - \eta - \eta_*\bigr).
     $$

Therefore $\Phi_\epsilon\bigl(W'/(\mu r),\, H_{\mathrm{bg}}\bigr) \xrightarrow{d} q W_\infty\,n(1-p)(\eta - \eta_*)(1 - H_{\mathrm{bg}} - \eta - \eta_*)$ with $W_\infty \sim \mathrm{Exp}(\lambda_*)$ on $\{Y_{\max} < \alpha_* - \delta\}$. By the $L^2$-domination (4.7) and $E[W_\infty] = 1/\lambda_*$,
$$
\lim_{\epsilon \downarrow 0} E^0_0\bigl[\mathbf{1}_{Y_{\max} < \alpha_* - \delta}\,\Phi_\epsilon(T, H_o)\bigr]
= P^0_0(Y_{\max} < \alpha_* - \delta) \cdot \frac{1}{\lambda_*}\,q n(1-p)(\eta - \eta_*)(1 - H_{\mathrm{bg}} - \eta - \eta_*).
$$
Finally, combining with Step 2 and letting $\delta \downarrow 0$ (using $P^0_0(Y_{\max} < \alpha_*) = (1-n)\lambda_*$, so $\lambda_*$ cancels identically with $1/\lambda_*$) yields (4.1). $\square$

---

## 5. Exact Asymptotics at the High-Intermediate Cut ($d_3 = \alpha_3/\epsilon$)

Now fix $\alpha_3 \in (\alpha_*, \log 2)$, write $\eta_3 := e^{-\alpha_3} \in (\frac{1}{2}, \eta_*)$, $d_3 := \alpha_3/\epsilon$, $r_3 := e^{-d_3} = e^{-\alpha_3/\epsilon}$, and $\mu = e^{\alpha_*/\epsilon}$. Notice that $\mu r_3 = e^{-(\alpha_3 - \alpha_*)/\epsilon} \to 0$ exponentially fast.

### 5.1 Lemma 3 (Compound-Poisson first-passage bounds for $X_0$'s subtree)

For any root mark $x \ge 0$ at $\theta = 0$, prune every branch of its descendant tree upon its **first** event with mark $\ge d_3$. Let $Z_x$ be the number of such first-passage retained descendants, and let $H_1^{(x)}, \dots, H_{Z_x}^{(x)}$ be their direct-parent scores. Note that $\{Z_x \ge 1\} = \{U < \infty\}$, and when $Z_x = 1$, $H_u = H_1^{(x)}$. Set
$$
N(x) := E_{x,0}[Z_x], \qquad M(x) := E_{x,0}\!\left[\sum_{i=1}^{Z_x} H_i^{(x)}\right], \qquad \Delta(x) := N(x) - P_{x,0}(Z_x \ge 1).
$$

**Lemma 3.** *For every $x \ge 0$,*
$$
N(x) = \frac{r_3 k(x)}{1 - n(1 - \eta_3)}, \qquad
M(x) = r_3 k(x)\left[h(x) - \frac{n\eta_3(1 - \eta_3)}{1 - n(1 - \eta_3)}\right],
\tag{5.1}
$$
*and there exists a constant $C_1 = C_1(n, \eta_3) > 0$ independent of $\epsilon$ and $x$ such that*
$$
0 \le \Delta(x) \le \frac{1}{2} N(x)^2 + C_1 \epsilon\,N(x),
\qquad
\Bigl|E_{x,0}\bigl[\mathbf{1}_{U < \infty} H_u\bigr] - M(x)\Bigr| \le 2 N(x)^2 + 4 C_1 \epsilon\,N(x).
\tag{5.2}
$$

*Proof.* Conditioning on the direct children of $x$ (Poisson cloud of intensity $k(x)f(y)\,dy$: those with $y \ge d_3$ pass immediately with parent score $h(x)$, while those with $y < d_3$ recursively generate independent copies of $Z_y$) gives the exact linear equations
$$
N(x) = r_3 k(x) + k(x)\int_0^{d_3} f(y) N(y)\,dy,
\qquad
M(x) = r_3 k(x) h(x) + k(x)\int_0^{d_3} f(y) M(y)\,dy.
$$
Multiplying each equation by $f(x)$, integrating over $[0, d_3]$, and using
$$
\int_0^{d_3} f(x) k(x)\,dx = n(1 - \eta_3), \qquad
\int_0^{d_3} f(x) k(x) h(x)\,dx = -n\eta_3(1 - \eta_3),
$$
yields $\int_0^{d_3} f(y)N(y)\,dy = \frac{n(1-\eta_3)}{1-n(1-\eta_3)} r_3$ and $\int_0^{d_3} f(y)M(y)\,dy = \frac{-n\eta_3(1-\eta_3)}{1-n(1-\eta_3)} r_3$, which proves (5.1).

Observe the crucial uniform bound on hidden marks $y < d_3$:
$$
N(y) = \frac{n\epsilon e^{(1-\epsilon)y - \alpha_3/\epsilon}}{1 - n(1-\eta_3)}
< \frac{n\epsilon e^{-\alpha_3}}{1 - n(1-\eta_3)} = \frac{n\eta_3}{1 - n(1-\eta_3)}\,\epsilon =: c_1 \epsilon
\qquad (0 \le y < d_3).
\tag{5.3}
$$
Now $Z_x$ is compound Poisson: $P(Z_x = 0) = \exp\bigl(-Q(x)\bigr)$ where $Q(x) := r_3 k(x) + k(x)\int_0^{d_3} f(y) P_{y,0}(Z_y \ge 1)\,dy \le N(x)$. Using $0 \le Q - (1 - e^{-Q}) \le \frac{1}{2} Q^2 \le \frac{1}{2} N(x)^2$ and $N(x) - Q(x) = k(x)\int_0^{d_3} f(y)\Delta(y)\,dy$, we obtain
$$
\Delta(x) = \bigl(N(x) - Q(x)\bigr) + \bigl(Q(x) - (1 - e^{-Q(x)})\bigr)
\le \frac{1}{2} N(x)^2 + k(x)\int_0^{d_3} f(y)\Delta(y)\,dy.
\tag{5.4}
$$
Multiplying (5.4) by $f(x)$ and integrating over $[0, d_3]$ gives, by (5.3),
$$
\bigl[1 - n(1-\eta_3)\bigr] \int_0^{d_3} f(y)\Delta(y)\,dy
\le \frac{1}{2}\int_0^{d_3} f(y) N(y)^2\,dy
\le \frac{c_1 \epsilon}{2} \int_0^{d_3} f(y) N(y)\,dy
= \frac{c_1 \epsilon\,n(1-\eta_3)}{2[1-n(1-\eta_3)]}\,r_3.
$$
Substituting this back into (5.4) yields the first inequality in (5.2). For the second inequality, note that $\mathbf{1}_{Z_x \ge 1} H_u = \sum_{i=1}^{Z_x} H_i^{(x)}$ whenever $Z_x \in \{0, 1\}$, while for $Z_x \ge 2$ their difference is at most $1 + Z_x \le 2 Z_x$, and pointwise $Z \mathbf{1}_{Z \ge 2} \le 2(Z - \mathbf{1}_{Z \ge 1})$ for every integer $Z \ge 0$. Hence $\bigl|E_{x,0}[\mathbf{1}_{U < \infty} H_u] - M(x)\bigr| \le 2 E_{x,0}[Z_x \mathbf{1}_{Z_x \ge 2}] \le 4\Delta(x)$, completing the proof. $\square$

### 5.2 Lemma 4 (Background first retained event at $d_3 = \alpha_3/\epsilon$)

Let $(T_b, H_b)$ be the time and parent score of the first retained event ($\ge d_3$) after time $0$ in the independent stationary background at $\theta = 0$.

**Lemma 4.** *As $\epsilon \downarrow 0$ with $\mu = e^{\alpha_*/\epsilon}$ and $d_3 = \alpha_3/\epsilon$ ($\alpha_3 > \alpha_*$),*
$$
P\bigl(T_b \le e^{\frac{\alpha_3 - \alpha_*}{2\epsilon}}\bigr) \longrightarrow 0,
\qquad
E[H_b] \longrightarrow -n\eta_3(1 - \eta_3).
\tag{5.5}
$$

*Proof.* Set $M_\epsilon := e^{\frac{\alpha_3 - \alpha_*}{2\epsilon}}$. The expected number of retained background events in $(0, M_\epsilon]$ is $L r_3 M_\epsilon = \frac{1}{1-n} e^{-\frac{\alpha_3 - \alpha_*}{2\epsilon}} \to 0$, so Markov's inequality immediately gives the first limit in (5.5).

For $E[H_b]$, partition the stationary background immigrant clusters into two independent stationary cluster processes according to whether a cluster's total retained count $N_{\mathrm{ret}}$ satisfies $N_{\mathrm{ret}} = 1$ (singleton clusters) or $N_{\mathrm{ret}} \ge 2$ (multi-event clusters).

**Step 1: Singleton process.** By independent Poisson thinning and random displacement of each singleton's sole retained event from its immigrant birth time, the retained events of singleton clusters form a stationary marked Poisson process of rate $\rho_1 := \mu P(N_{\mathrm{ret}} = 1)$. Let $(T_{\mathrm{sing}}, H_{\mathrm{sing}})$ be its first arrival after time $0$; then $T_{\mathrm{sing}} \sim \mathrm{Exp}(\rho_1)$ is independent of all multi-event clusters and of $H_{\mathrm{sing}}$. By the Campbell–Mecke size-biasing identity,
$$
\rho_1 = L r_3\,P_{d_3,0}(N_{\mathrm{ret}} = 1),
\qquad
E[H_{\mathrm{sing}}] = \frac{E_{d_3,0}[H_0 \mathbf{1}_{N_{\mathrm{ret}} = 1}]}{P_{d_3,0}(N_{\mathrm{ret}} = 1)}.
$$
Under $P_{d_3,0}$, let $A_{\mathrm{anc}} := \{X_{-i} < d_3 \text{ for all } 1 \le i \le J\}$. Clearly $\{N_{\mathrm{ret}} = 1\} \subseteq A_{\mathrm{anc}}$ (any retained ancestor forces $N_{\mathrm{ret}} \ge 2$), and by (4.2), $P_{d_3,0}(A_{\mathrm{anc}}) = \frac{1-n}{1 - n(1-\eta_3)}$. On $A_{\mathrm{anc}}$, a second retained event can occur only if either:
- $X_0$ has a retained descendant: probability $\le \int_{d_3}^\infty f_{d_3}(x)\min(1, N(x))\,dx = O(\epsilon\log(1/\epsilon))$ (splitting at $u_{\mathrm{sat}}$ where $N(d_3 + u_{\mathrm{sat}}) = 1$); or
- some ancestor $X_{-i} < d_3$ has a retained descendant in its ordinary side tree: by (5.3) and Markov's inequality, probability $\le E[J]\,\frac{n\epsilon\eta_3}{1-n} = O(\epsilon)$.

Therefore $P_{d_3,0}(A_{\mathrm{anc}} \setminus \{N_{\mathrm{ret}} = 1\}) = O(\epsilon\log(1/\epsilon))$, so $\rho_1 = L r_3\bigl[\frac{1-n}{1-n(1-\eta_3)} + O(\epsilon\log(1/\epsilon))\bigr]$. Moreover,
$$
E_{d_3,0}[H_0 \mathbf{1}_{A_{\mathrm{anc}}}]
= \sum_{j=1}^\infty (1-n)n^j (1-\eta_3)^{j-1} \int_0^{d_3} f_*(x) h(x)\,dx
= \frac{1-n}{1-n(1-\eta_3)}\bigl(-n\eta_3(1-\eta_3)\bigr),
$$
whence $E[H_{\mathrm{sing}}] = -n\eta_3(1-\eta_3) + O(\epsilon\log(1/\epsilon))$.

**Step 2: Negligibility of multi-event clusters before $T_{\mathrm{sing}}$.**
Fix any large $K > 0$ and set $t_0 := K/(L r_3) = K(1-n)e^{(\alpha_3-\alpha_*)/\epsilon}$. For sufficiently small $\epsilon$, $\rho_1 t_0 \ge \frac{1-n}{2} K$, so $P(T_{\mathrm{sing}} > t_0) \le e^{-\frac{1-n}{2} K}$. We show that the probability $p_{\mathrm{multi}}(t_0)$ that any multi-event cluster places a retained event in $(0, t_0]$ tends to $0$ as $\epsilon \downarrow 0$ for fixed $K$.

Set $x_+ := d_3 + \frac{1}{2}\log\frac{1}{\epsilon}$. Any retained event $e$ in $(0, t_0]$ belonging to a multi-event cluster falls into at least one of two cases:
- **Case (i):** $e$ has $N_{\mathrm{ret}} \ge 2$ AND all its ancestors (as well as $e$ itself) have marks $< x_+$. Let $B_1$ denote this event under $P_{d_3,0}$. The expected number of Case-(i) events in $(0, t_0]$ is $L r_3 t_0\,P_{d_3,0}(B_1) = K\,P_{d_3,0}(B_1)$. Under $P_{d_3,0}$, $B_1 \cap A_{\mathrm{anc}} \subseteq A_{\mathrm{anc}} \setminus \{N_{\mathrm{ret}} = 1\}$ has probability $O(\epsilon\log(1/\epsilon))$, while on $B_1 \cap A_{\mathrm{anc}}^c$ at least one ancestor lies in $[d_3, x_+)$, which has probability at most $E[J]\int_{d_3}^{x_+} f_*(x)\,dx \le E[J]\cdot \frac{1}{2}\epsilon\log(1/\epsilon)$. Thus the expected number of Case-(i) events in $(0, t_0]$ is $O(K \epsilon\log(1/\epsilon)) \to 0$.
- **Case (ii):** $e$ belongs to the descendant tree (including self) of some background event $w$ with mark $X_w \ge x_+$. Split by the birth time $t_w$ of $w$:
  1. $t_w \in [-t_0, t_0]$: the expected number of all background events with mark $\ge x_+$ in $[-t_0, t_0]$ is $2 L t_0 e^{-x_+} = 2 L r_3 t_0 \epsilon^{1/2} = 2 K \epsilon^{1/2} \to 0$.
  2. $t_w = -u < -t_0$: we bound the density $g^{*j}(s)$ for every $j \ge 1$ and $s > 0$. Since $g(t) = q(1+t)^{-1-q}$ is decreasing and $d_1 + \dots + d_j = s$ implies $\max_i d_i \ge s/j$, symmetry gives
     $$
     g^{*j}(s) \le \sum_{i=1}^j \int_{v \le s - s/j} g^{*(j-1)}(v)\,g(s-v)\,dv
     \le j\,g(s/j) \le q\,j^{2+q}\,s^{-1-q}.
     \tag{5.6}
     $$
     Integrating (5.6) over $[u, u + t_0]$ yields $P(u < D_1 + \dots + D_j \le u + t_0) \le q t_0 j^{2+q} u^{-1-q}$. Hence an event $w$ at $(-u, x)$ has expected retained descendants in $(0, t_0]$ at most
     $$
     r_3 k(x) \sum_{j=1}^\infty n^{j-1} P(u < D_1 + \dots + D_j \le u + t_0) \le M(x)\,u^{-1-q},
     $$
     where $M(x) := C_{n,q}\,r_3 k(x) t_0$ and $C_{n,q} := q\sum_{j=1}^\infty n^{j-1} j^{2+q} < \infty$. Integrating $\min(1, M(x) u^{-1-q})$ over $u \in (t_0, \infty)$ using $\int_0^\infty \min(1, M u^{-1-q})\,du = \frac{1+q}{q} M^{\frac{1}{1+q}}$, and then over $x \in [x_+, \infty)$ against $L e^{-x}\,dx$:
     $$
     \begin{aligned}
     \int_{x_+}^\infty L e^{-x}\,\frac{1+q}{q}\,M(x)^{\frac{1}{1+q}}\,dx
     &= \frac{(1+q)^2}{q(q+\epsilon)}\,L\,(C_{n,q} n\epsilon r_3 t_0)^{\frac{1}{1+q}}\,\exp\!\left(-\frac{q+\epsilon}{1+q}\,x_+\right)\\
     &= \frac{(1+q)^2}{q(q+\epsilon)}\,(C_{n,q} n)^{\frac{1}{1+q}}\,K\,t_0^{-\frac{q}{1+q}}\,\eta_3^{\frac{1}{1+q}}\,\epsilon^{\frac{2+q+\epsilon}{2(1+q)}} \longrightarrow 0,
     \end{aligned}
     $$
     since $L r_3 t_0 = K$, $e^{-x_+} = r_3 \epsilon^{1/2}$, and $t_0 \to \infty$.

Therefore $P\bigl((T_b, H_b) \ne (T_{\mathrm{sing}}, H_{\mathrm{sing}})\bigr) \le e^{-\frac{1-n}{2} K} + p_{\mathrm{multi}}(t_0)$. Letting $\epsilon \downarrow 0$ and then $K \to \infty$ gives $P((T_b, H_b) \ne (T_{\mathrm{sing}}, H_{\mathrm{sing}})) \to 0$. Since $|H_b|, |H_{\mathrm{sing}}| \le 1$, it follows that $E[H_b] - E[H_{\mathrm{sing}}] \to 0$, proving (5.5). $\square$

### 5.3 Proposition 2 (Exact limit at $d_3 = \alpha_3/\epsilon$)

**Proposition 2.** *Fix $n, q, p \in (0, 1)$ and $0 < \alpha_* < \alpha_3 < \log 2$. With $\eta_3 = e^{-\alpha_3}$, $\mu(\epsilon) = e^{\alpha_*/\epsilon}$, and $d_3(\epsilon) = \alpha_3/\epsilon$,*
$$
\lim_{\epsilon \downarrow 0} \frac{C'_p\bigl(d_3(\epsilon)\bigr)}{\epsilon \log(1/\epsilon)}
= \frac{1 - n}{1 - n(1 - \eta_3)}\,n(1 - p)\,\eta_3(1 - 2\eta_3) < 0.
\tag{5.7}
$$

*Proof.* Write $\ell := \epsilon \log(1/\epsilon)$ and define the saturation shift $u_{\mathrm{sat}} := \frac{1}{1-\epsilon}\log\frac{1 - n(1-\eta_3)}{n\epsilon\eta_3} = \log(1/\epsilon) + O(1)$, so that $N(d_3 + u_{\mathrm{sat}}) = 1$. For every $t \in [0, \infty]$ and $s \in [-1, 1]$, since $P_{x,0}(U < t) \le \min(1, N(x))$:
$$
\int_{d_3}^\infty f_{d_3}(x)\,P_{x,0}(U < t)\,dx
\le \int_{d_3}^{d_3 + u_{\mathrm{sat}}} f_{d_3}(x) N(x)\,dx + \int_{d_3 + u_{\mathrm{sat}}}^\infty f_{d_3}(x)\,dx
\le \frac{n\eta_3}{1 - n(1-\eta_3)}\,\epsilon u_{\mathrm{sat}} + e^{-u_{\mathrm{sat}}}
\le C_2\,\ell
\tag{5.8}
$$
for a constant $C_2 = C_2(n, \eta_3)$ independent of $\epsilon$, $t$, and $s$. Thus the inner integral in (2.4), divided by $\ell$, is deterministically bounded by $2 C_2$.

Fix any small $\delta \in (0, \alpha_3 - \alpha_*)$ and partition the sample space of $E^0_0$ by $Y_{\max} = \max_{1 \le i \le J} \epsilon X_{-i}$:

1. **Strip $\{|Y_{\max} - \alpha_3| \le \delta\}$:** By (5.8) and (4.2), its contribution to $C'_p(d_3)/\ell$ is bounded in magnitude by $2 C_2 P^0_0(|Y_{\max} - \alpha_3| \le \delta) \le \frac{4 C_2 n}{1-n}\delta$.
2. **Upper region $\{Y_{\max} > \alpha_3 + \delta\}$:** Let $j_*$ achieve $Y_{\max}$ at age $S_{j_*}$ and set $s_\epsilon := \exp\bigl(\frac{\delta}{2(1+q)\epsilon}\bigr)$. As in Proposition 1, $P(S_{j_*} > s_\epsilon) \to 0$. On $\{Y_{\max} > \alpha_3 + \delta,\, S_{j_*} \le s_\epsilon\}$, ancestor $j_*$'s direct passing children on $[0, 1]$ have rate at least $r_3 k((\alpha_3 + \delta)/\epsilon) g(s_\epsilon + 1) \ge c_0 \epsilon e^{\frac{\delta}{2\epsilon}}$, so $P(T > e^{-\frac{\delta}{4\epsilon}} \mid \text{ancestors}) \le \exp(-c_0 \epsilon e^{\frac{\delta}{4\epsilon}}) \to 0$. Whenever $T \le e^{-\frac{\delta}{4\epsilon}}$, equation (4.4) gives $\int_{d_3}^\infty f_{d_3}(x) P_{x,0}(U < T)\,dx \le \frac{n q}{1-n} e^{-\frac{\delta}{4\epsilon}} \ll \ell$. By (5.8) and dominated convergence, the contribution of $\{Y_{\max} > \alpha_3 + \delta\}$ to $C'_p(d_3)/\ell$ vanishes as $\epsilon \downarrow 0$.
3. **Lower region $\{Y_{\max} < \alpha_3 - \delta\}$:** Every path ancestor $i \in \{1, \dots, J\}$ has $r_3 k(y_i/\epsilon) \le n\epsilon e^{-\delta/\epsilon}$, so the expected number of retained events produced on $(0, \infty)$ by all ancestors' side trees combined is at most $E[J]\frac{n\epsilon}{1-n} e^{-\delta/\epsilon} \to 0$. Hence, outside an event of probability $o(1)$, $(T, H_o)$ coincides identically with the independent background pair $(T_b, H_b)$.

   Set $M_\epsilon := e^{\frac{\alpha_3 - \alpha_*}{2\epsilon}} \to \infty$. By Lemma 4, $P(T_b \le M_\epsilon) \to 0$. On $\{T_b > M_\epsilon\}$, replacing $\mathbf{1}_{U < T_b}$ by $\mathbf{1}_{U < \infty}$ incurs an error bounded in magnitude by $2 P_{x,0}(M_\epsilon \le U < \infty)$. For $x \in [d_3, d_3 + u_{\mathrm{sat}}]$,
   $$
   P_{x,0}(M_\epsilon \le U < \infty) \le r_3 k(x) \sum_{j=1}^\infty n^{j-1} P(D_1 + \dots + D_j > M_\epsilon)
   = r_3 k(x)\,\rho(M_\epsilon),
   $$
   where $\rho(M_\epsilon) \to 0$ as $\epsilon \downarrow 0$; integrating over $[d_3, d_3 + u_{\mathrm{sat}}]$ gives $O(\rho(M_\epsilon)\ell) = o(\ell)$, while the tail $x > d_3 + u_{\mathrm{sat}}$ costs $O(e^{-u_{\mathrm{sat}}}) = O(\epsilon) = o(\ell)$.

   Once $\mathbf{1}_{U < T_b}$ is replaced by $\mathbf{1}_{U < \infty}$ on $\{T_b > M_\epsilon\}$, the random variable $(U, H_u)$ is independent of $(T_b, H_b)$. Using $P(T_b > M_\epsilon) \to 1$ and $E[H_b \mathbf{1}_{T_b > M_\epsilon}] = E[H_b] + O(P(T_b \le M_\epsilon)) \to -n\eta_3(1-\eta_3)$ (Lemma 4), the contribution of $\{Y_{\max} < \alpha_3 - \delta\}$ to $C'_p(d_3)/\ell$ equals
   $$
   \frac{P^0_0(Y_{\max} < \alpha_3 - \delta)}{\ell} \int_{d_3}^{d_3 + u_{\mathrm{sat}}} f_{d_3}(x) A_{d_3}(x)\Bigl(E_{x,0}[\mathbf{1}_{U < \infty} H_u] - E[H_b]\,P_{x,0}(U < \infty)\Bigr)\,dx + o(1).
   $$
   Now apply Lemma 3: by (5.2), replacing $E_{x,0}[\mathbf{1}_{U < \infty} H_u]$ by $M(x)$ and $P_{x,0}(U < \infty)$ by $N(x)$ introduces errors bounded by $O(N(x)^2 + \epsilon N(x))$. Integrating over $[d_3, d_3 + u_{\mathrm{sat}}]$:
   - $\int_{d_3}^{d_3 + u_{\mathrm{sat}}} f_{d_3}(x) N(x)^2\,dx = O\bigl(e^{-u_{\mathrm{sat}}}\bigr) = O(\epsilon) = o(\ell)$,
   - $\int_{d_3}^{d_3 + u_{\mathrm{sat}}} f_{d_3}(x) \epsilon N(x)\,dx = O(\epsilon \ell) = o(\ell)$.

   Finally, substitute $E[H_b] = -n\eta_3(1-\eta_3) + o(1)$ into the **exact cancellation identity** from (5.1):
   $$
   M(x) - \bigl(-n\eta_3(1-\eta_3)\bigr) N(x)
   = r_3 k(x)\left[h(x) - \frac{n\eta_3(1-\eta_3)}{1 - n(1-\eta_3)} + \frac{n\eta_3(1-\eta_3)}{1 - n(1-\eta_3)}\right]
   = r_3 k(x)\,h(x).
   \tag{5.9}
   $$
   On $[d_3, d_3 + u_{\mathrm{sat}}]$, we have $f_{d_3}(x) r_3 k(x) = n\epsilon \eta_3 e^{-\epsilon(x-d_3)} = n\epsilon\eta_3(1 + O(\ell))$ and $h(x) = 1 - 2\eta_3 e^{-\epsilon(x-d_3)} = (1 - 2\eta_3) + O(\ell)$ uniformly. The initial interval $[d_3, d_3 - \log p)$ has bounded length and contributes $O(\epsilon) = o(\ell)$, while $[d_3 - \log p, d_3 + u_{\mathrm{sat}}]$ has $A_{d_3}(x) = 1 - p$ and length $\log(1/\epsilon) + O(1)$. Hence
   $$
   \frac{1}{\ell}\int_{d_3}^{d_3 + u_{\mathrm{sat}}} f_{d_3}(x) A_{d_3}(x)\,r_3 k(x) h(x)\,dx
   \longrightarrow n(1-p)\,\eta_3(1 - 2\eta_3).
   $$

Combining items 1–3 and letting $\epsilon \downarrow 0$, then $\delta \downarrow 0$ (with $P^0_0(Y_{\max} < \alpha_3) = \frac{1-n}{1 - n(1-\eta_3)}$), yields (5.7). Since $\alpha_3 < \log 2$ implies $\eta_3 > \frac{1}{2}$, we have $1 - 2\eta_3 < 0$, so the limit is strictly negative. $\square$

---

## 6. Proof of Theorem 1

Fix $n, q, p \in (0, 1)$ and any triple $(\eta_2, \eta_*, \eta_3)$ satisfying (1.1). Part 1 of Theorem 1 is Lemma 1. Part 2 follows immediately from Proposition 1 (applied to $\alpha = 0$ and $\alpha = \alpha_2$) and Proposition 2 (applied to $\alpha_3$), noting that:
- $1 - n(1-\eta_*) > 0$, $\eta_* \in (0, 1)$, so the right-hand side of (1.3) is strictly negative;
- $\eta_2 > \eta_*$ and $1 - H_{\mathrm{bg}} - \eta_2 - \eta_* = 1 + n\eta_*(1-\eta_*) - \eta_2 - \eta_* > 0$ by (1.1), so the right-hand side of (1.4) is strictly positive;
- $\eta_3 > \frac{1}{2}$, so $1 - 2\eta_3 < 0$ and the right-hand side of (1.5) is strictly negative.

For Part 3, by (1.3)–(1.5) there exists $\epsilon_0 \in (0, 1)$ such that for every $\epsilon \in (0, \epsilon_0]$, with $\mu = \mu(\epsilon) = e^{\alpha_*/\epsilon}$,
$$
C'_p(d_1) < 0, \qquad C'_p\bigl(d_2(\epsilon)\bigr) > 0, \qquad C'_p\bigl(d_3(\epsilon)\bigr) < 0.
$$
Fix any such $\epsilon \in (0, \epsilon_0]$, which fixes $\mu = \mu(\epsilon) > 0$ and the three finite cutoffs $0 = d_1 < d_2(\epsilon) < d_3(\epsilon)$. By Part 1 (Lemma 1), $\lim_{\theta \downarrow 0} C_p(d_k)/(\theta c_k) = C'_p(d_k)$ for each $k \in \{1, 2, 3\}$, where $c_k = e^{-d_k} p(1-p) > 0$. Since $\theta c_k > 0$ for all $\theta \in (0, 1)$, there exists $\theta_0 = \theta_0(\epsilon) \in (0, 1)$ such that for every $\theta \in (0, \theta_0]$,
$$
C_p(d_1) < 0, \qquad C_p\bigl(d_2(\epsilon)\bigr) > 0, \qquad C_p\bigl(d_3(\epsilon)\bigr) < 0.
$$
In particular, taking $p = 1/5$ resolves PC-90990 in the affirmative. $\square$

---

## 7. Sources

1. OpenRSI Physics Commons problem PC-90990 (Issue #8903), *Can two separate ranges of earthquake magnitude cutoffs give negative clustering?*, posed by X. Zhang and Z. Cui (26 December 2026), https://github.com/OpenRSI-Foundation/physics-commons/issues/8903.
2. X. Zhang and Z. Cui, *When the next large earthquake is less likely: A threshold test for magnitude-dependent ETAS* (pinned repository `DelicateNorman/quake-ranks`, commit `b78aa072ea80df5c4104776f1cd75bc50edfd899`), https://github.com/DelicateNorman/quake-ranks/tree/b78aa072ea80df5c4104776f1cd75bc50edfd899.
3. I. Spassiani and G. Sebastiani, *Magnitude-dependent epidemic-type aftershock sequences model for earthquakes*, Phys. Rev. E **93**, 042134 (2016), https://doi.org/10.1103/PhysRevE.93.042134 (preprint https://arxiv.org/abs/1504.05868v1).
