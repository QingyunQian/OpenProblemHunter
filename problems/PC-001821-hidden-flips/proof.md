# What a Leggett–Garg experiment can exclude about an apparatus

Qingyun Qian · PC-1821

## Answer

This is a **partial / conditional result**. Under the definite-value assumption in the question alone, **no** single-system temporal protocol with an unrestricted causal apparatus can force closure—a known obstruction (see e.g. [Montina (2012)](https://arxiv.org/abs/1108.5138), *Phys. Rev. Lett.* **108**, 160501, which exhibits a four-state classical stochastic model with time-correlated noise and invasive updating of one bit reproducing any unitary qubit Leggett–Garg violation). Under additional, independently justified physical assumptions—specifically the meter law (1) and same-run flip caps $d_\lambda$—one obtains a **conditional yes** via an exact shared-baseline necessary-and-sufficient interval test (2)–(3). However, no existing experiment supplies those same-run apparatus constraints, so the open problem of establishing and auditing them physically remains open. The new contribution here is the shared-baseline interval characterization (2)–(3) across multiple measurement strengths and the sharp strength-dependent minority-flip threshold $u_{\min}(\lambda)$ peaking at $(\sqrt{13}-3)/16$ at $\lambda=2/\sqrt{13}$ (where observable disturbance is quadratic in strength while required same-run disturbance is linear).

## 1. The unrestricted obstruction

Fix the preparations, controls, readouts, recorded apparatus variables and omissions of a temporal experiment. Use the usual free settings and arrow of time, so a probability for a prefix is independent of later choices. All information accessible to future stages may be retained by the apparatus in this unrestricted model.

Every such finite causal tree has a definite-value realization. At a history $h$ draw in advance, for each currently available intervention, its possible next record from the corresponding conditional law. Any coupling suffices. Use the record for the actual setting, update the memory and continue. This realizes the tree by the product rule, including adaptive controls. Just before each choice define $Q$ to equal the result drawn for a designated sharp readout. Include this readout as an additional branch even at an otherwise unmeasured time. Its value therefore exists before the setting, and if chosen it is reported faithfully. For a repeatable readout hold that value through an immediate repetition. This construction needs no future choice. Randomized controls, negative outcomes and calibration data are all part of the same tree. If settings range continuously one can instead draw a uniform seed and use a conditional sampler, evaluating the designated sharp branch in advance. For finite experiments the memory may be taken finite by storing a pre-sampled tree.

This obstruction permits disturbance of future trajectories, even when current $Q$ is unchanged. It requires no assumption that an intervention on a supposedly empty path is causally inert. Imposing that as a physical constraint, a spatial causal restriction, bounds on internal memory, or a fixed meter law beyond observed input-output statistics changes the allowed class. A protocol cannot impose such a restriction on the unrestricted model merely by adding another temporal control. This statement does not apply to spacelike Bell tests.

## 2. A sharp test for independent disturbance budgets

Prepare a definite initial sign $X=x$ recorded at $t_1$ (randomized preparation suffices). At $t_2$, independently randomize omission or a binary measurement with strength $\lambda\in(0,1]$. Include a sharp setting. At $t_3$ use the same sharp sign readout on every trial. Retain every outcome. Below all moments are conditional on the preparation $x$.

In a candidate model let $Q$ be the definite sign just before the middle choice, $Y_0$ the sign the last measurement would reveal under omission, and $Y_\lambda$ the actual last sign after insertion. Latent randomness for the omission trajectory can be included in the pre-intervention state. Impose the following physically substantive meter condition for readout $R$:

$$
\Pr(R=r\mid Q,Y_0,x,\lambda)=(1+\lambda rQ)/2 . \tag{1}
$$

For example this follows if the readout uses only the current bit and a fresh independent random seed, while subsequent backaction may depend on its outcome. Calibration on a few preparations alone does not prove that independence. At $\lambda=1$ the sharp readout is faithful. Write

$$
m=\mathbb E Q,\quad n=\mathbb E Y_0,\quad
n_\lambda=\mathbb E Y_\lambda,\quad b_\lambda=\mathbb E RY_\lambda .
$$

These are observed from the sharp, omission and inserted arms. Require $\mathbb E R=\lambda m$ at every strength. Define the hidden flip budget
$D_\lambda=\Pr(Y_\lambda\ne Y_0\mid x)$.
A bound on this quantity must refer to the **same run** in the two potential branches. A difference of ensemble means only lower bounds it.

**Theorem.** Given upper bounds $d_\lambda$ per preparation and strength, the data admit a calibrated causal definite-value realization satisfying all of them if and only if there exists a single real $z$ per preparation such that

$$
-1+|m+n|\le z\le 1-|m-n|,\qquad
|n_\lambda-n|\le2d_\lambda,\qquad
|b_\lambda-\lambda z|\le2d_\lambda
\tag{2}
$$

for all strengths. Thus only intersection of intervals is needed. With $I=[-1+|m+n|,1-|m-n|]$, the single-strength minimum, with other budgets left free, is

$$
D_{\min}=\tfrac12\max\left\{|n_\lambda-n|,\ \operatorname{dist}(b_\lambda,\lambda I)\right\}. \tag{3}
$$

The formulas assume normalized nonnegative observed binary tables. They hold for arbitrary post-readout disturbance mechanisms consistent with (1).

**Proof.** The possible joint laws for $(Q,Y_0)$ have precisely the indicated range for $z=\mathbb E QY_0$, by positivity of the four binary probabilities. Under (1), $(R,Y_0)$ has means $\lambda m,n$ and product moment $\lambda z$. The measured pair $(R,Y_\lambda)$ has the same first marginal. The minimum probability of changing its second coordinate while holding $R$ fixed is the total variation between the two tables. In each $R$ row move exactly the surplus cell mass to the deficit cell. This gives

$$
\frac14\sum_{r=\pm1}|n_\lambda-n+r(b_\lambda-\lambda z)|
=\tfrac12\max\{|n_\lambda-n|,|b_\lambda-\lambda z|\}.
$$

Generate $(Q,Y_0)$ first, then $R$ from (1), then apply that row coupling to $Y_0$. These kernels can be specified for every strength with the same pre-choice pair, so the lower bound is attained simultaneously for any fixed $z$. No disturbance of the middle bit at the instant it is read is needed. This proves (2) and (3).

**Direct physical interface.** If the two directional flip probabilities are $p_+,p_-$, the visible disturbance $v=|n_\lambda-n|/2=|p_+-p_-|$ while $D_\lambda=v+2\min(p_+,p_-)$. Thus a physical bound $\min(p_+,p_-)\le u$ implies the exact test (2) with $d_\lambda=v+2u$. In particular a verified one-way mechanism has $u=0$. Another possible input is an independent bound on the probability that any disturbance can reach the final readout, assuming identical downstream randomness off that event. Such guarantees are assumptions about physical influence. Small signaling in controls cannot simply be substituted for them.

## 3. An optimized violation and its cheapest classical explanation

Use a qubit, a fair initial sign and preparations of the two eigenstates of the first direction. Take three coplanar unit Bloch directions $a,b,c$ at successive angles of $60$ degrees, equivalently a fixed sign with a rotation between each pair of times. The middle instrument has effects $(I+r\lambda b\cdot\sigma)/2$ with their positive square roots as Kraus operators. Use a final sharp measurement along $c$. Write $s=\sqrt{1-\lambda^2}$.

Conditional on $X=x$ the measured quantities are

$$
m=x/2,\qquad n=-x/2,\qquad
n_\lambda=x(1-3s)/4,\qquad b_\lambda=\lambda/2.
$$

Indeed the unselective instrument preserves the Bloch component parallel to $b$ and multiplies transverse components by $s$. The signed sum of the two output density matrices is $\lambda\{b\cdot\sigma,\rho\}/2$, as seen in the $b$ basis. This gives the last identity by taking its trace against $c\cdot\sigma$.

The calibrated correlations $\mathbb E XR/\lambda$, $\mathbb E RY_\lambda/\lambda$ and $\mathbb E XY_0$ are $1/2,1/2,-1/2$, so the Leggett–Garg expression is $3/2$. In particular the sharp arm needs no division. But the measured conditional signaling only gives
$v=3(1-s)/8$. The feasible interval is $[-1,0]$ for either preparation. The **same** $z=0$ minimizes all budgets, so exactly

$$
D_{\min}(\lambda)=\max\{\lambda/4,3(1-s)/8\}.
$$

Thus an apparatus can reproduce the entire strength sweep, including both preparations, with hidden disturbance tending to zero. For small $\lambda$ the observable $v$ is $3\lambda^2/16+O(\lambda^4)$ while the required flip rate is $\lambda/4$. A bound $o(\lambda)$ on the latter would exclude this model class. Small visible disturbance alone does not. Even the sharp arm alone, for which $v=3/8$, admits a one-way realization.

A control that caps the hidden **minority** direction can be optimized. The necessary minority rate is

$$
u_{\min}=\frac12\left[\lambda/4-3(1-\sqrt{1-\lambda^2})/8\right]_+.
$$

It is positive for $0<\lambda<12/13$, maximized at $\lambda=2/\sqrt{13}$, and equals $(\sqrt{13}-3)/16$ there. This follows by maximizing $2\lambda+3\sqrt{1-\lambda^2}$ on the quarter circle. An independently justified upper bound strictly below this number at that setting suffices for rejection. The threshold is sharp for the specified data and meter law. It is a target for an independent apparatus audit, not a claim that an existing experiment has provided such an audit.

## 4. Finite trials and robustness

For each arm and preparation use independent trials. For $K$ estimated means of bounded signs with respective counts $N_i$, intersect each mean with its empirical interval of radius $\sqrt{2\log(2K/\alpha)/N_i}$ and $[-1,1]$. The union bound with Hoeffding gives simultaneous coverage at least $1-\alpha$. Test whether **any** values in the intervals, binary table positivity, the meter mean constraints and (2) are jointly feasible. For fixed flip caps this is linear feasibility after splitting absolute values. For minority caps take the union over signs of $n_\lambda-n$ to express $v$ linearly. If there are independent uncertainty intervals for the caps use their upper ends and include their failure probabilities. The positive population gap above survives sufficiently small intervals by compactness. A repeated apparatus with memory across trials needs a separate concentration argument unless it is reset.

If (1) is only accurate within conditional total variation $\varepsilon$, coupling the actual readout to the ideal one changes the associated $(R,Y_0)$ table by at most $\varepsilon$. A necessary test is then to enlarge the bounds in (2) from $d_\lambda$ to $d_\lambda+\varepsilon$ and allow $|\mathbb E R-\lambda m|\le 2\varepsilon$. This conservative extension is not asserted sufficient.

## Context

Controls and their assumptions matter, as in [Montina](https://arxiv.org/abs/1108.5138) (*Phys. Rev. Lett.* **108**, 160501, 2012—constructing a four-state classical stochastic model with time-correlated noise and invasive updating of one bit that reproduces qubit Leggett–Garg violations), [Wilde and Mizel](https://arxiv.org/abs/1001.1777), [Maroney and Timpson](https://arxiv.org/abs/1412.6139) and [Schmid's reformulation](https://arxiv.org/abs/2209.11783). Section 1's unrestricted causal-memory obstruction is known in this broader macrorealist-simulation tradition; the new contribution here is the exact shared-baseline interval test (2)–(3) under meter law (1) and the sharp strength-dependent minority-flip cancellation threshold $u_{\min}(\lambda)$. A [high-order weak-measurement proposal](https://arxiv.org/abs/2401.05246) concerns another protocol. The three-time formula is not a calculation of its high-order statistics. Applying a no-go argument to such a proposal requires specifying whether it allows an unrestricted causal apparatus. Because no existing experiment independently establishes meter law (1) and the same-run flip caps, positive closure remains strictly conditional and no physical implementation is claimed here.
