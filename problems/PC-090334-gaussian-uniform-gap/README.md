# An energy-independent Gaussian distillation bound via a telescoping yield estimate

For [PC-90334](https://github.com/OpenRSI-Foundation/physics-commons/issues/3034) let $`\nu<1`$ be the smallest partially transposed symplectic eigenvalue in vacuum-$`I`$ units. Set $`z=(1-\nu)/(1+\nu)`$ and $`\alpha=2\log_2(4/(1+x^2))=3.82637\ldots`$ where $`2(1-x)=\sqrt2(1+x^2)`$ and $`x>0`$.

**Theorem.** For any finite number of Gaussian modes on either side, the two-way yield in ebits per input satisfies

$$
 D_2\ge \frac{p\,d^\alpha}{600}\ge\frac{1}{960}(2z/5)^\alpha,
 \qquad
 p=\frac{1+2\xi+2\xi^2}{(1+\xi)^3},\quad
 d=\frac{z}{(1+\xi)^2p},\quad \xi=1-z .
$$

The exact mixed-state rate remains open. The prefactor gain below compares **proved uniform lower bounds** for the same exponent. It implies no such factor gain in actual protocol performance.

### 1. What the earlier results already imply

The [referee of #3996](https://github.com/OpenRSI-Foundation/physics-commons/issues/3996#issuecomment-7910857846) pointed out a stronger comparison than the one in our original submission. For two modes, the local preprocessing and unit-gain teleportation of [Mari and Vitali, Eq. (24)](https://arxiv.org/pdf/0808.2829v2) implement additive Gaussian noise of covariance $`2(\nu+|\epsilon|)I/(1+|\epsilon|)`$, with $`|\epsilon|\le\nu`$. This is at most $2\xi I$ since $`\xi=2\nu/(1+\nu)`$. Add independent local displacement noise up to equality. One resource copy transmits one input mode. Alice locally prepares $`(|00\rangle+|11\rangle)/\sqrt2`$, sends its second mode this way and Bob projects onto levels zero and one.

By [Mele, Lami and Giovannetti, Eqs. (S79), (S100), (S159)](https://arxiv.org/pdf/2303.12867v4) the unnormalized two-qubit diagonal is $`(A,B,B,C)/2`$ and the $00,11$ coherence is $J/2$, with

$$
 A=1/(1+\xi),\quad B=\xi/(1+\xi)^2,\quad
 C=(1+\xi^2)/(1+\xi)^3,\quad J=1/(1+\xi)^2 .
$$

Equivalently, for $s$ exponential of mean $\xi$ integrate $e^{-s}$ times $`1,s,(1-s)^2,1-s`$, respectively, from the displacement matrix elements. Thus the success probability is $p$ above, and the excess over half Bell fidelity after normalization is $`2F-1=(J-B)/p=d`$. Pauli twirling preserves $F$. Both $p$ and $d/z$ decrease on $`[0,1]`$ as functions of $\xi$ (use the continuous ratio at 1), yielding $5/8$ and $2/5$ as minima.

Apply [Zhang and Cui, #3234 §4](https://github.com/DelicateNorman/pc-90334/blob/6e3ba8109553bc74d74d04c0c4090d4f2de63b6b/submission/proof.md) with $`c=1/(3\cdot4^{10})`$. Already this proves $`D_2\ge cp d^\alpha\ge c(5/8)(2z/5)^\alpha`$. In contrast the original conditioning argument reproduced below gave $`c(4/9)^{\alpha-1}(1-t)(1+tz)(tz)^\alpha`$. Its ratio to the old uniform teleportation guarantee is bounded above by

$$
 (18/5)(10/9)^4\max_{0\le t\le 1}t^{7/2}(1-t^2)
 =(18/5)(10/9)^4(7/11)^{7/4}(4/11)<1 .
$$

Here $`7/2<\alpha<4`$ follows from $`0.249<x<0.25`$. We withdraw any priority claim for uniformity in two modes.

### 2. A stronger qubit guarantee

For **every** Bell diagonal pair with excess $`h=2F-1>0`$ we prove a yield of at least $h^\alpha/600$. We keep the recurrence, entry and error randomization of #3234 §4. The change is a single potential controlling the entire transient.

For clarity, a round with first error fraction $a$ retains fraction $`m_a=P_a/4`$ per input and sends $h$ to $`T_a=hR_a`$, where

$$
 P_a=1+(a+(1-a)h)^2,\qquad R_a=2(1-a+ah)/P_a.
$$

In the order of #3234 the normalized error triple $`(a,b,e)`$ becomes proportional to $`(2be,b^2+e^2,2a(1+h)/(1-h))`$. For the stationary triple $`(x,y,w)`$ with $`w=2x/(1+x^2)`$ and $y=1-x-w$, direct substitution at zero gives the same triple, with $`x<y<w`$. Raising $h$ increases its largest normalized entry and reduces the smallest. Thus mixing the six permutations resets the triple by majorization. Starting from equalized errors, the zero-excess output $`(1,1,3)/5`$ already majorizes the stationary triple and the same argument works. This entry round has $`m_{1/3}\ge5/18`$ and $`T_{1/3}\ge h`$.

**Potential inequality.** Put $`U(h)=h^\alpha/(1-h)^2`$. For $`0<h<1`$,

$$
 m_x(h) U(T_x(h))\ge U(h).
$$

To see this, write $D=1+x^2$, $`r=x/(1-x)`$, $`B_*=P_x/D=1+2x(1-x)h/D+(1-x)^2h^2/D`$. We have $`R_x/\sqrt2=(1+rh)/B_*\le1`$ since $`2(1-x)^2=D^2\ge D`$. Consequently

$$
 m_x R_x^\alpha\ge B_* (R_x/\sqrt2)^4
 = (1+rh)^4/B_*^3\ge 1/B_*^2 .
$$

The last step follows coefficientwise from $`r>0.33`$, $`2x(1-x)/D<0.38`$, $`(1-x)^2/D<0.57`$. Finally

$$
 \frac{1-T_x(h)}{1-h}=\frac{D-(1-4x+x^2)h}{P_x}\le 1/B_* .
$$

This proves the inequality and implies strict progress up to 1 by continuity and $`B_*>1`$.

After entry, iterate up to the first excess $H\ge7/10$. This takes finitely many rounds for each fixed positive input. If a stationary round was needed then $`H\le T_x(7/10)<5/6`$. Indeed $`h/P_x`$ is increasing (derivative numerator $`D-(1-x)^2h^2`$), and $`T_a`$ decreases in $a$, so substitute $a=249/1000$. Hashing now yields at least $`1-h_2(17/20)-(3/20)\log_2 3>1/8`$ by the entropy bound at fixed fidelity. Telescoping from entry output $`h_*`$ and including entry gives

$$
 \frac5{18}\frac{U(h_*)}{U(H)}\frac18
 \ \ge\ \frac5{18} h^\alpha\frac{(6/5)^3}{36}\frac18
 = h^\alpha/600 .
$$

If no stationary round was needed, entry and hashing alone give at least $5/144$, which suffices. Perfect pairs can simply be kept. As in #3234, pool successes at each stage, use deterministic quotas just below the means and abort on a quota miss. The probability of any miss vanishes by concentration for this fixed finite sequence of stages. Take arbitrarily small slack in hashing. Applying the lemma after the projection in §1, including its success probability, proves the stated two-mode bound. The uniform coefficient is $3\cdot4^{10}/600=5242.88$ times the reviewer’s comparison coefficient.

### 3. Exact compression across a finite bipartition

Any two-mode guarantee depending only on the least reflected symplectic eigenvalue transfers with **no change in that eigenvalue and no probabilistic penalty**. This does not identify the distillation rate of the discarded modes or assert that they are separable.

Use the notation and local frame observation from [Zhang and Cui #3234, §§1–2](https://github.com/DelicateNorman/pc-90334/blob/6e3ba8109553bc74d74d04c0c4090d4f2de63b6b/submission/proof.md). With $W=\Lambda V\Lambda$ the reflected covariance and $K=-i\Omega$, there is a nonzero $w$ with $`(W-\nu K)w=0`$, $W-\nu K\succeq0$. The local symplectic pairings $`s_j=w_j^\dagger K_jw_j`$ are both positive: $`\nu(s_A+s_B)>0`$ and physicality before reflection gives $`\nu(s_A+s_B)\ge|s_A-s_B|`$. Hence in each party the real and imaginary parts of $`w_j`$ form a symplectic pair after rescaling. A local real symplectic $`L_j`$ takes them to $`\sqrt{s_j/2}`$ times the first canonical position and momentum vectors by completion to a symplectic basis. Transform $W$ by $L^{-T}W L^{-1}$, implemented on $V$ by the corresponding local transformation conjugated by reflection. Now $Lw$ lies in the positive unit eigenspace of $K$. Its real and imaginary parts are ordinary eigenvectors of the new reflected covariance with eigenvalue $\nu$. Retain only the first mode at each party. Both eigenvectors survive this principal compression, and positivity of $W-\nu K$ survives as well. Relabel the resulting two-mode matrices $V,W$.

In particular $W-\nu K$ on the retained modes is positive semidefinite **and singular**. By Williamson reduction this is exactly the statement that their smallest reflected symplectic eigenvalue is $\nu$. On the physical side, conjugating the reflected local symplectic change by the total momentum reversal on Bob preserves symplecticity because reversal is anti-symplectic on his full block. This completes the proof for arbitrary finite mode counts.

### 4. Separate direct construction and its limitation

This construction produces a deterministic Gaussian output with a simultaneous vacuum-weight and low-excitation witness guarantee. It does not use teleportation. It can precede a direct Fock-level filter if one wants the intermediate state instead of a channel simulation. Its original yield estimate loses to the comparison in §1 for every tap transmissivity.

Tap each mode on a beam splitter with vacuum, retaining transmissivity $t$. Heterodyne both reflected ports and communicate the results. Subtract the known conditional means by local displacements. The resulting centered state is **the same in every outcome**, hence no success probability is paid. Gaussian conditioning gives

$$
V_t=tV+(1-t)I-t(1-t)(V-I)^2[(1-t)V+(1+t)I]^{-1}=f_t(V),
$$

$$
f_t(v)=\frac{(1+t)v+1-t}{(1-t)v+1+t}.
$$

Indeed the retained and tapped covariance blocks are $`tV+(1-t)I`$ and $`(1-t)V+tI`$, with cross block $`\pm\sqrt{t(1-t)}(V-I)`$. Multiplying the Gaussian Wigner function by the displaced vacuum kernel for heterodyne and integrating adds one identity to the tapped block in the Schur complement. Continuous outcomes can also be discretized at any fixed block length by truncating Gaussian tails and refining bins, using trace-norm continuity of displacements. Choose single-copy errors $`o(1/n)`$ for $n$ inputs.

Consequently $`W_t=f_t(W)`$ has eigenvalue $`f_t(\nu)`$ on the circular plane from step 1 and its two other ordinary eigenvalues are at most $`(1+t)/(1-t)`$. As reflection is orthogonal, the vacuum probability satisfies

$$
p_0=4/\sqrt{\det(I+V_t)}\ \ge\ (1-t)\frac{2}{1+f_t(\nu)}=(1-t)(1+tz).
$$

The one-excitation deficit of #3234 Eq. (2) is at least $`(1-f_t(\nu))/(1+f_t(\nu))=tz`$ by testing the normalized circular vector. In particular this procedure needs neither a lower bound on the original vacuum weight nor a uniform upper bound on the local change of frame.

For the original estimate, substitute both inequalities into the first inequality of #3234 Eq. (1). The new qubit lemma can also replace its final conversion constant. [#3974](https://github.com/OpenRSI-Foundation/physics-commons/issues/3974) concerns concrete benchmark protocols. No numerical record claim is made here.

Run `python3 -IB check.py` for exact checks of coefficients, endpoint inequalities and the covariance calculations. The proof is analytic.

## Attribution and reproduction record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

OpenAI Codex assisted with the research, computational checks and writing. The timestamped [computation log](trace) records development and tests. It is a partial record of the work. A full native session export is unavailable. Original text and data are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), code under [Apache-2.0](LICENSE).
