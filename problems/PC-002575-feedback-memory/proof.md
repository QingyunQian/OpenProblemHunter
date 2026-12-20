# A causal master equation with a certified memory size for measurement feedback

Qingyun Qian and Huai-Ming Yu

## Answer to PC-2575(a)

We solve the closed-loop alternative for bounded system couplings to a centered bosonic Gaussian bath with a mean-square Hölder field, initially independent of the system. The detector acts on the system through a separate measurement channel. This includes colored quantum noise of arbitrary strength within the stated regularity class. The output is a completely positive instrument on a finite augmented state. We derive a trace-norm error bound for the **joint measurement record and final state**, uniform over the feedback policy. The memory dimension is polynomial in inverse accuracy at fixed duration and fixed bath parameters. A second error bound covers a finite time step for continuous homodyne feedback. We give tests involving a continuous counting controller and a feedback echo.

[The question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2575) asks for either (a) or (b). We make no efficiency claim in the number of interacting spins, for unbounded time, for general non-Gaussian reservoirs or for feedback with direct access to the hidden bath. The controller can be strong relative to the system level spacings. It must define a well-posed causal instrument with a fixed policy as a function of the record. Measurement kicks can be arbitrarily strong. Bounds for discretizing a continuous controller use additional regularity stated below.

### Prior work and increment

The [feedback review](https://arxiv.org/abs/1407.8536), [coarse-grained equation](https://arxiv.org/abs/1908.01095) and [universal Lindblad equation](https://arxiv.org/abs/2004.01469) give context for the question. In particular [Nurdin](https://arxiv.org/abs/2606.31321) already derives projected stochastic equations with feedback. [Smirne et al.](https://arxiv.org/abs/2209.00293) establish Gaussian multi-time equivalence, and [low-rank kernel compression and coupling dilution](https://arxiv.org/abs/2610.29372) already uses a time-dependent finite-mode realization. See also [bosonic bath truncation](https://arxiv.org/abs/1504.01531), [correlation error bounds](https://arxiv.org/abs/2411.08741), [coupled Lindblad pseudomodes](https://arxiv.org/abs/2506.10308) and [finite-encoding tests](https://arxiv.org/abs/2612.14303).

Our construction uses a dyadic basis ordered by the time scale of **new** bath directions. We charge each excitation its scale index plus one. A joint factorial-moment estimate controls all the different boundaries of this weighted occupation set simultaneously, even with a record-dependent control. This gives a polynomial classical memory bound for fixed time without needing a small-rank exponential fit. We separately exhibit a trace-preserving discretization and quantify its extra instrument error.

## 1. Physical inputs, state and controller

Set $\hbar=1$. Take a finite-dimensional plant with Hamiltonian $H_S(t,y_{<t})$ and interaction in the free bath picture
$$
 V(t)=\sum_{a=1}^p A_a\otimes B_a(t),\qquad A_a=A_a^\dagger,\quad \|A_a\|\le b_a.
$$
Fixed finite-dimensional ancillary systems and arbitrary passive references are allowed. The controller uses **only** the record already obtained. Allow any sequence of adaptive local instruments and controls, including bounded predictable Hamiltonians and well-posed independent Markov probe measurements in continuous time. Interventions act trivially on the colored memory. Unobserved channels of the plant are allowed. Compare the same policy for a given history in both models, including any estimation algorithm run by the controller. An estimator may be part of the classical state. If the policy itself is changed, a separate control mismatch must be included.

Use the ordered covariance $C_{ab}(t,s)=\langle B_a(t)B_b(s)\rangle$, with its imaginary part. Its positive Gram representation is $C_{ab}(t,s)=\langle f_a(t), f_b(s)\rangle$ (linear in the second slot). Suppose on $[0,T]$
$$
 \sup_t\|f_a(t)\|\le M_a,\qquad
 \|f_a(t)-f_a(s)\|\le K_a |t-s|^\alpha,\qquad 0<\alpha\le1 .
$$
Both conditions can be checked from the covariance by polarization. This regularity is on the **vectors**. For a correlation cusp proportional to $|t-s|$ one generally uses $\alpha=1/2$. Independent ideal white probe fields enter the Markov part, separately.

Realize the bath as a vacuum on symmetric Fock space with $B_a(t)=a^\dagger(f_a(t))+a(f_a(t))$. Indeed the ordered two-point functions agree and Wick's rule gives all ordered products, including products on the two sides of a density matrix. Expanding between finitely many interventions gives equality of all branch outputs. One can justify the vacuum expansion from the bound $2\sum b_a M_a\sqrt{j+1}$ on the next interaction after $j$ insertions and the ordered simplex volume $T^j/j!$. The squared forward/backward series is absolutely summable. Local instruments can be dilated to local isometries controlled by the already stored results, preserving this bound. Equivalently the construction is an isometry between the cyclic spaces of field words by equality of their Gram matrices. It intertwines the fields and commutes with separate probe operations. This argument also applies to thermal quasifree noise represented by its ordered covariance. Finite system and memory cutoffs with bounded Markov probes give the usual continuous instrument, and the uniform comparison below gives the vacuum memory limit. No substitution of a future record into a deterministic bath generator is needed.

Choose the nested spans $V_r$ of the vectors at dyadic nodes $jT/2^r$, $0\le j\le 2^r$. Let $D_0=V_0$, $D_r=V_r\ominus V_{r-1}$ for $r\ge1$. Use an orthonormal basis of their direct sum, obtainable by processing the Gram matrix in this order and dropping dependent vectors. Write $d_r=\dim D_r$ and $N_r$ for the number operator of its modes. Then
$$
 d_0\le2p,\quad d_r\le p2^{r-1}\ (r\ge1),\quad
 \sum_a b_a\|\Pi_{D_r}f_a(t)\|\le G_r,
$$
where $G_0=\sum b_a M_a$ and $G_r=\sum b_a K_a (T2^{-r})^\alpha$ for $r\ge1$. The nearest older node is within $T2^{-r}$. These bounds also work with smaller known scale-wise envelopes.

For a budget $L\ge0$ keep the downward-closed occupation set
$$
 Q=\sum_{r\ge0} w_r N_r\le L,\quad w_r=r+1,\qquad P_L={\bf1}_{Q\le L}.
$$
Use the joint Hamiltonian $H_L=H_S\otimes I+P_L V(t)P_L$ on the retained space. Plant Lindblad and measurement operators extend by identity. In particular, a fully monitored diffusive channel with operator $J$ has the **linear** record-indexed equation under reference Wiener measure
$$
 d\sigma_y=\left(-i[H_L(t,y_{<t}),\sigma_y]+\sum_j{\cal D}[J_j]\sigma_y\right)dt+
 (J\sigma_y+\sigma_y J^\dagger)dY .
$$
Here $J$ occurs in the sum, $\mathcal D[J]\sigma=J\sigma J^\dagger-\{J^\dagger J,\sigma\}/2$. Use one innovation source under the reference measure per observed real quadrature of an independent channel. The physical law is weighted by the trace. For counting, use the jump map $J\sigma J^\dagger$ at a detection and remove this gain term from the between-count generator for the observed channel. All maps at fixed histories are CP before normalization, including tracing out the memory. Normalized filtering is nonlinear by Bayes' rule. The averaged channel is CPTP. The memory is carried from one measurement to the next. Hence the plant's colored contribution $-i\,\mathrm{tr}_{\rm mem}[P_L V P_L,\sigma_y]$ follows the entire conditional evolution under the applied pulses.

## 2. Uniform error for the entire record

Use the trace norm with **no** factor of one half. On a classical record and quantum output it is the integral of block trace norms against any common dominating measure. For each $0<s<2\alpha\log 2$ define finite constants
$$
 B_s=\exp\left(\sum_{r\ge0}(e^{s w_r}-1)(T G_r)^2\right),\qquad
 D_s=\sum_{r\ge0}e^{s w_r/2}G_r .
$$
The sums have geometric tails with the envelopes above. The output error, uniformly over initial plant-reference states and permitted policies, is bounded by
$$
 \boxed{\epsilon_L=\min\{2,\ 2T D_s\sqrt{(L+1)B_s}\, e^{-s L/2}\}.} \tag{1}
$$
It covers intermediate stopping decisions by retaining a flag and discarding any later data. The controller may use exact discontinuous decisions on stored results. Formula (1) itself has no drive bandwidth or weak-coupling requirement.

### Joint factorial moments

For the cut dynamics average over all record blocks, keeping their physical weights. Write $F_j=\prod_r (N_r)_{\underline{j_r}}$ for a finite multi-index and falling factorials, and $m_j=\langle F_j\rangle$. Local trace-preserving steps leave each such average unchanged at the step, even if a different local operation is selected on each record. The same cancellation holds for the drift of local continuous-probe and control terms. A creation in shell $r$ has commutator
$$
 [F_j,P_L a^\dagger(f_r)P_L]=j_r P_L a^\dagger(f_r) F_{j-e_r}P_L .
$$
The projection commutes with the factorials. Cauchy–Schwarz on the full state, including the record, bounds the absolute expectation of the right-hand product with plant factor $A_a$ by
$j_r b_a\|f_r\|\sqrt{m_j m_{j-e_r}}$. Indeed move the annihilator onto the bra before splitting $F_{j-e_r}$ into square roots. In a normalized direction $u$ in that shell,
$a^\dagger(u) F_{j-e_r} a(u)\le F_j$ because summing over an orthonormal shell basis gives exactly $F_j$. Consequently
$$
 \dot m_j\le 2\sum_{r:j_r>0} j_r G_r\sqrt{m_j m_{j-e_r}},
 \qquad
 \sqrt{m_j(t)}\le\prod_r (t G_r)^{j_r}.
$$
For the last inequality use induction on $|j|$ and the product derivative, starting in vacuum. One may differentiate $\sqrt{m_j+\delta}$ then send $\delta$ to zero. Expanding $\prod_r(1+(e^{sw_r}-1))^{N_r}$ in falling factorials now gives $\langle e^{sQ}\rangle\le B_s$.

### Loss through the boundary

Compare the embedded cut state with any larger cutoff using variation of constants. After a source insertion all subsequent evolution, including adaptive operations and keeping their results, contracts trace norm on Hermitian inputs. This follows by treating the classical history as a register and using the positive and negative parts of the input. Only a creation can leave the smaller set. In shell $r$ its source has input support $Q>L-w_r$ and operator norm at most $G_r\sqrt{L+1}$ on the cut. For positive joint state $\rho$ of unit trace, $\|A\rho\|_1\le\sqrt{\mathrm{tr}(A^\dagger A\rho)}$. Hence the two sides of the commutator together contribute at most
$$
 2\sqrt{L+1}\sum_r G_r\sqrt{\Pr(Q>L-w_r)}
 \le 2\sqrt{(L+1)B_s}\,e^{-sL/2}D_s .
$$
This bound includes omitted shells with $w_r>L$. Integration proves (1) and the Cauchy property as the larger cutoff tends to infinity. For continuous measurements the same variation-of-constants bound follows by applying the future physical instrument to the adapted source at each time and integrating the record norms. Equivalently use the linear reference-measure propagator, condition on the past, and use contraction after integrating over future records. No inverse probability of an individual history enters the estimate.

For a record event of true probability $p_*>0$, the subnormalized state error is at most $\epsilon_L$. The normalized event-state error is at most $2\epsilon_L/p_*$ whenever the approximate probability is positive. More generally the mean normalized posterior trace error under the true law is at most $2\epsilon_L$, by adding and subtracting the approximate conditional state times the true weight, with an arbitrary state assigned to null approximate events. The total variation distance of record laws is at most $\epsilon_L/2$. Rare postselection has no uniform relative guarantee.

## 3. Size and actual finite-step implementation

For any $0<z<1/2$, counting occupation vectors gives
$$
 \dim P_L\le z^{-L}\prod_{r\ge0}(1-z^{r+1})^{-d_r}.
$$
The product converges since $\sum d_r z^{r+1}<\infty$. At fixed bath parameters and duration, (1) reaches error $\epsilon$ with
$L=(2/s)[\log(1/\epsilon)+O(\log\log(1/\epsilon))]$.
Thus for **any** $\delta>0$ the memory dimension is $O_\delta(\epsilon^{-1/\alpha-\delta})$ by choosing $s$ near $2\alpha\log2$ and $z$ near $1/2$ from below. In contrast, independently allowing up to $L$ particles in every retained mode would give an unnecessarily large product. Only levels through $L-1$ are needed. Forming the dyadic Gram matrix and projecting a new vector by its inner products use polynomially many covariance queries and real-arithmetic operations. The occupation basis can be generated from the vacuum by adding admissible single excitations.

These are fixed-horizon arithmetic costs with a covariance oracle, a fixed number of bath couplings and an efficiently updated controller. They exclude the cost of discovering a bath model, bit conditioning of nearly dependent input vectors and exponential growth of the plant Hilbert space with spin count. For a computed approximation $\tilde f$ in a common feature space, the same finite-space commutator estimate adds at most
$4\sqrt{L+1}\int_0^T\sum_a b_a\|\Pi_{\rm kept}(f_a-\tilde f_a)\|dt$
for an error in the retained one-particle vectors, using the same occupation set. There is no general claim of a well-conditioned inversion of noisy covariance measurements.

### A CP scheme for a continuously acquired record

We give an explicit homodyne time bound to avoid hiding a continuous simulation in the memory cost. On the cut space write
$$
 A(t)=-iH_L(t,Y_{<t})-\tfrac12\sum_j J_j^\dagger J_j,\quad
 \|A(t)\|\le a,\quad \sum_j\|J_j\|^2\le l^2.
$$
Use fixed bounded $J_j$ here. Unobserved channels can be refined by independent fictitious homodyne records and integrated out. Under the reference law the unnormalized pure-state equation is $d\psi=A\psi\,dt+\sum J_j\psi\,dY_j$. Purifications handle mixed inputs. Its conditional mean-square norm is conserved by $A+A^\dagger+\sum J_j^\dagger J_j=0$. Assume the policy evaluated at a step start $t_i$ gives $A_i$ with $\|A_i\|\le a$ and, conditionally on all past records,
$$
 (\mathbb E_i\|A(t_i+u)-A_i\|^2)^{1/2}\le b u^\eta,\qquad 0<\eta\le1/2 .
$$
This includes bounded Lipschitz feedback on the current raw continuous readout and ordinary Hölder time dependence. For the former use the conditional Wiener increment variance and for the latter include the bound $2\sqrt{L+1}\sum b_a K_a u^\alpha$ for the memory part. Align scheduled jumps with step boundaries. The controller at the grid must be evaluable from stored grid data, or an additional controller approximation bound is needed. The uniform memory bound (1) also covers other causal policies without this time regularity.

On a step of length $h=T/N$ use
$$
 K_i=\left(I+hA_i+\sum_j J_j\Delta Y_j\right)
 (I+h^2 A_i^\dagger A_i)^{-1/2} .
$$
The factor on the right makes $\mathbb E_i K_i^\dagger K_i=I$ exactly under independent reference increments of variance $h$. Use $K_i\rho K_i^\dagger$ with the Gaussian reference density and sum over any unobserved increments. Between grid points give the approximate record independent reference Brownian bridges conditional on increments. This defines a CP full-path comparison. The algorithm itself only needs increments. No normalization uses future data.

Here are explicit strong-error constants. Set
$$
 \begin{aligned}
 v&=ah+l\sqrt h,\qquad
 m=h(av+b h^\eta),\qquad r=a^2h^2,\\
 d&=m+l\sqrt h\,v+r,\qquad
 c=(1+ah)(m+r)+l\sqrt h\,d .
 \end{aligned}
$$
The additional joint record-state trace error is bounded by
$$
 \boxed{\epsilon_h\le\min\{2,\ 2(\sqrt N\,d+2Nc)\}.} \tag{2}
$$
For a unit input conditional on the past let $U$ denote the exact one-step linear propagator for the same record. The RMS variation of the exact vector during the step is at most $v$ by the drift triangle inequality and Itô isometry. Subtracting the unnormalized Euler step gives drift error at most $m$ in RMS by splitting $A(t)\psi(t)-A_i\psi_i$ at $A(t)\psi_i$. The martingale part has RMS at most $l\sqrt h\,v$ and conditional mean zero. Correcting the Euler step to $K_i$ costs at most $r$ in RMS since the Euler step equals $K_i(I+h^2 A_i^\dagger A_i)^{1/2}$. Hence $U-K_i$ on a unit input has RMS at most $d$ and conditional mean norm at most $m+r$. Against a $K_i$ step on any second unit vector its mean inner product has modulus at most $c$, splitting $K_i$ into the constant and increment parts.

For the global error vector subtract approximate from exact, propagate the previous error by $K_i$, and add $(U-K_i)$ on the exact previous vector. If the maximum RMS error through step $N$ is $e$, mean-square conservation and the preceding cross bound give $e^2\le Nd^2+2Nc e$. Thus $e\le\sqrt N d+2Nc$. The trace distance of two unnormalized vector projectors is bounded by their vector difference times the sum of their norms. Integrate and use Cauchy–Schwarz, then discard hidden records to obtain (2). This is $O(h^\eta)$ with polynomial dependence on $a,l,b$ at fixed $T$. In particular the norm and regularity constants of the cut linear interaction grow at most as $\sqrt{L+1}$. The memory and time error bounds add.

To sample physical trajectories without rare likelihood weights, write $K_i=B_0+\sum_{j=1}^q \xi_j B_j$ with independent standard normal coordinates. At normalized state $\rho$ put $p_j=\mathrm{tr}(B_j\rho B_j^\dagger)$ so $\sum_{j=0}^q p_j=1$. A proposal with density $p_0+\sum_{j\ge1}p_j\xi_j^2$ relative to the standard Gaussian is a mixture. Its selected biased component can be sampled as a random sign times a chi variate with three degrees of freedom. Cauchy–Schwarz bounds the physical density by $q+1$ times that proposal. This gives rejection sampling with expected $q+1$ proposals. To maintain the state conditioned only on **observed** data, integrate hidden coordinates analytically in the state update. Their independent quadratic terms become a Kraus sum. One can sample them in the proposal and discard them after acceptance. For a bounded statistic in $[-1,1]$, $\lceil2\log(2/\beta)/u^2\rceil$ independent physical trajectories suffice for additive sampling error $u$ with failure probability at most $\beta$ by Hoeffding. A normalized posterior statistic also incurs the conditioning error described above. This avoids enumerating an exponentially branching record tree.

## 4. A smaller bound when damped modes are available

For a vacuum damped realization, consider modes of number-preserving free Hamiltonian with independent loss jumps $\sqrt{\gamma_j}a_j$ and drive $\sum_j(a_j^\dagger B_j+B_j^\dagger a_j)$, $\sum_j\|B_j\|^2\le G^2$. Let $\gamma=\min\gamma_j$ and keep total number through $L$. The same proof now has an extra moment drift at most $-j\gamma m_j$ for the falling factorial of total number of order $j$. Indeed a loss changes $(N)_{\underline j}$ by $-j(N-1)_{\underline{j-1}}$ with rate at least $\gamma N$. Bounding the creation term by Cauchy–Schwarz over modes gives
$$
 \frac{d}{dt}\sqrt{m_j}\le-\frac{j\gamma}{2}\sqrt{m_j}+jG\sqrt{m_{j-1}}.
$$
It follows that $\sqrt{m_j(t)}\le v(t)^j$, where $v(t)=2G(1-e^{-\gamma t/2})/\gamma$ or $Gt$ at zero loss. Only the boundary $N=L$ leaks and its probability is at most $m_L/L!$. The norm of the raising operator on that sector is at most $G\sqrt{L+1}$ by the row norm of the creation operators. Loss and the number-conserving Hamiltonian produce no outgoing discrepancy. Thus a second complete-record bound is
$$
 2G\sqrt{\frac{L+1}{L!}}\int_0^T v(t)^L\,dt .\tag{3}
$$
Cap this at two. The cost for a fixed number of damped modes is especially small. Equation (3) is a different implementation of the memory, without the scale weights of (1).

## 5. Independent checks

### Counting feedback at nonperturbative coupling

[verify.py](verify.py) uses a qubit, a passive qubit reference initially Bell-paired with it, and a vacuum mode. Set $T=3.5$, $G=0.72$, $\omega=0.89$, $\gamma=1.6$. The colored interaction is $G Z(a+a^\dagger)$ with mode Hamiltonian $\omega a^\dagger a$. A separate counted transition is $\sqrt{0.90}\,|1\rangle\langle0|$, with $Z|0\rangle=|0\rangle$. Drive with $Z/2+1.85X$ after an even number of clicks and $Z/2-1.25Y$ after an odd number. The parity update is instantaneous after each count. Propagate two subnormalized blocks with the no-count loss on their own diagonal and the counted gain from the opposite block. This is continuous-time feedback with no binned decisions. A sparse matrix exponential gives the two final parity and qubit-reference blocks. Their summed trace norm error is a coarse-graining of the full-record error.

| Number cutoff | Error vs cutoff 20 | Bound (3), capped | Odd probability |
|---:|---:|---:|---:|
| 0 | 0.275245 | 2 | 0.51363697 |
| 2 | 0.011717 | 2 | 0.50763478 |
| 4 | 2.8720e-4 | 0.51161 | 0.50783987 |
| 8 | 4.1936e-8 | 0.0060293 | 0.50782373 |
| 12 | 2.0207e-12 | 2.6751e-5 | 0.50782373 |
| 16 | 1.1e-15 | 6.217e-8 | 0.50782373 |

The bound for cutoff 20 is $8.90\times10^{-11}$ or smaller by (3) with the supplied parameters. The displayed error against cutoff 20 is a numerical comparison, subject to floating-point effects. The analytical estimates concern model truncation. At cutoff 20 feedback gives final $\langle Z\rangle=-0.291138$, versus $-0.221783$ if one keeps the even Hamiltonian throughout. As a separate test, replace the colored coupling by the long-time commuting dephasing dissipator $2G^2\Re[1/(\gamma/2+i\omega)]\mathcal D[Z]$ while retaining feedback. This choice matches the asymptotic coherence exponent with drive and detector off. It gives $-0.193276$ and a joint parity-state trace norm discrepancy 0.363869. Matching that one exponent does not capture the feedback response. The program also recovers the exact undriven, unmonitored coherence factor 0.0147716569 and checks one-step homodyne completeness by Gaussian quadrature.

### Weighted modes against an exact feedback echo

[weighted.py](weighted.py) directly implements the dyadic approach, independently of the damped-mode matrix exponential. Use $C(t,s)=g^2 e^{-\beta|t-s|+i\omega(s-t)}$ with $g=0.65,\ \beta=0.8,\ \omega=0.89,\ T=1.25$ and coupling $Z$. Start in $|+\rangle$. At $T/2$ perform the two-outcome weak measurement with Kraus operators $\sqrt{(I\pm0.36 Z)/2}$. Only for the minus outcome flip by $X$ immediately afterwards, undoing the flip at readout. The two histories then have toggling signs $(+,+)$ or $(+,-)$ on the two halves. Their probabilities are both $1/2$.

The exact off-diagonal coherence multiplier for a sign path $y$ is $\exp[-2\|\int y(t)f(t)\,dt\|^2]$. The two conditional vacuum displacements are opposite, and the scalar ordering phase is identical because it is quadratic in the sign. For $h=T/2$, $a=\beta+i\omega$, put
$$
 J=h/a+(e^{-ah}-1)/a^2,\qquad K=(1-e^{-ah})^2/a^2.
$$
The two multipliers are $\exp[-4g^2\Re(2J\pm K)]$ from the two same-half integrals and one cross integral. They are 0.4074275938 and 0.8169025057. For the real exponential part of the Gram kernel the new midpoint component on an interval of width $w$ is the midpoint vector minus $r/(1+r^2)$ times the sum of endpoint vectors, divided by $\sqrt{\tanh(\beta w/2)}$, with $r=e^{-\beta w/2}$. Taking inner products verifies normalization and orthogonality to all older nodes and to other innovations on that level. Restore $g e^{i\omega t}$ on the feature vector. The computed representation checks covariance at dyadic nodes against off-grid times.

| Weighted cap | Memory dimension | Plain overlap | Echo overlap | Joint record and state error |
|---:|---:|---:|---:|---:|
| 2 | 7 | 0.40237185 | 0.86180083 | 0.023302 |
| 4 | 32 | 0.40692131 | 0.81857926 | 0.0010183 |
| 6 | 147 | 0.40741656 | 0.81679699 | 5.4365e-5 |
| 8 | 698 | 0.40742818 | 0.81688930 | 6.4375e-6 |
| 10 | 3361 | 0.40742768 | 0.81690192 | 3.1457e-7 |

The last column is $\sqrt{1-0.36^2}/2$ times the sum of the two absolute overlap errors. These are actual comparisons to the continuous formula using 1,024 midpoint intervals, so they include time error. The two-branch test uses unitary midpoint exponentials between interventions. The homodyne rule (2) is a separate option for a diffusive probe. Neither numerical table is needed to infer the uniform bounds.

[Full counting and quadrature output](check_output.txt) · [Weighted output](weighted.txt) · [Reproduction](README.md)
