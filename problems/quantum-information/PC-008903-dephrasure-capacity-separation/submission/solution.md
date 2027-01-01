# PC-8903 · Private capacity strictly exceeds quantum capacity for the dephrasure channel

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Separation of unassisted private and quantum capacity for dephrasure](https://openrsi.foundation/openrsi-physics/commons/p/PC-008903/)

**Full solution**

Yes. For every fixed phase-flip probability 0 < p < 1/2 and all sufficiently small positive erasure probabilities q, P(N) > Q(N). The previously certified two-use ensemble at p = q = 1/8 also gives a separation exceeding 1.7 × 10⁻⁷ bits per use. The new converse bounds every block’s coherent information per use by the private information of a single binary phase ensemble optimized over its radius.

The two-use achievability and its small-erasure asymptotics are due to the earlier #2794. The new result is an upper bound on regularized quantum capacity sharp enough to separate the rates. It uses the dephasing integral in #39 and the complement comparison in #1753. The existence proof is analytic. The concrete point also has a prior pinned certificate in #2794.

**Yes.** Fix any $0<p<1/2$. For all sufficiently small $q>0$,
$$
 P(\mathcal N_{p,q})>Q(\mathcal N_{p,q}).
$$
There is also a specific pair $p=q=1/8$. The key is a quantum-capacity converse valid at **all block lengths**. The known two-use private encoder [5] beats this converse.

We use nats except when reporting the explicit pair in bits. Write $t=1-2p$, let $\Delta$ be dephasing in the computational basis and put $D_u=\Delta+u(\mathrm{id}-\Delta)$. Write $h$ for binary entropy and set
$$
 K(x)=\ln2-h((1+x)/2),\qquad
 U(p,q)=\max_{0\le r\le1}\{(1-q)K(tr)-qK(r)\}.
$$
We prove
$$
 \boxed{\displaystyle Q(\mathcal N_{p,q})\le U(p,q)} . \tag{1}
$$
The optimized expression is itself a one-use private-information lower bound, from equiprobable qubit states $(I\pm r X)/2$ with $X$ the Pauli matrix. Indeed the receiver sees the shrunken radius $tr$ when transmission succeeds. On this branch the environment only sees the computational diagonal, identical for the two states. On erasure the environment gets the original input. Thus a two-use code exceeding twice this binary rate suffices. We do not need optimality of that one-use ensemble.

The earlier threshold result [3] and complement argument [4] already bound both capacities by $\max(0,(1-q)t^2-q)\ln 2$. The new step retains the signed integral for each of two side systems and uses a slope constraint in it. This gives the nonlinear bound (1) on quantum transmission. The comparison between one-use private and coherent information in [1] by itself does not separate the regularized capacities.

## 1. A sharp bound on a signed dephasing difference

Let $\omega_{RYA}$ be arbitrary with $A$ a qubit. Denote by $J_Y(u)$ the mutual information $I(R;YA)$ after $D_u$ on $A$, minus the same quantity after $\Delta$. We claim
$$
 (1-q)J_Y(t)-qJ_Y(1)\le U(p,q). \tag{2}
$$
For completeness recall the integral of [3]. Put $M=\Delta\omega$, $G=\omega-M$, $T=\operatorname{Tr}_R$ and $F(H)=\operatorname{Tr} H_+$. Then
$$
 J_Y(u)=2u^2\int_0^1\frac{L(s)}{1-u^2s^2}\,ds,\qquad
 L(s)=F(G-sM)-F(TG-sTM). \tag{3}
$$
In fact $M\pm G$ are positive and related by phase conjugation. This gives $\operatorname{supp}G\subseteq\operatorname{supp}M$ and the analogous marginal inclusion. The entropy differences are relative entropies to the dephased states since the logarithm on their support is block diagonal. Hence $J_Y(u)$ is $D(M+uG\|M)$ minus its marginal counterpart. In the relative entropy formula of [3],
$$
 D(\rho\|\sigma)=\int_1^\infty
 \left(\frac{F(\rho-\gamma\sigma)}{\gamma}
       +\frac{F(\sigma-\gamma\rho)}{\gamma^2}\right)d\gamma ,
$$
put $s=(\gamma-1)/u$ in the first term and $s=(1-1/\gamma)/u$ in the second. Phase conjugation exchanges $G$ and $-G$, and both integrands vanish for $s\ge1$ in the transformed range. This yields (3) first for $0<u<1$. Nonnegativity of $L$ follows by lifting a marginal effect in the variational formula $F(H)=\max_{0\le E\le I}\operatorname{Tr}(EH)$. Also $L(s)\le1-s$ on $[0,1]$ because $G\preceq M$. Thus (3) extends to the endpoints by dominated convergence.

**Slope constraint.** The function
$$
 s\longmapsto L(s)+s/2
$$
is nondecreasing on $[0,1]$. In fact $F(G-sM)+s/2=\|G-sM\|_1/2$ since $\operatorname{Tr}G=0$ and $\operatorname{Tr}M=1$. This is convex and even in $s$ by phase conjugation and invariance of trace norm under an overall minus sign. It is therefore nondecreasing for $s\ge0$. Meanwhile $F(TG-sTM)$ is nonincreasing. This proves the constraint and in particular $0\le2L(s)\le1-s$ since $L(1)=0$.

The left side of (2) is the integral of $2L(s)$ times
$$
 k(s)=\frac{(1-q)t^2}{1-t^2s^2}-\frac{q}{1-s^2}.
$$
If $k\le0$ the result follows from $U\ge0$. Otherwise it has a unique zero $s_0$ in $(0,1)$, changing from positive to negative, since the numerator over the common denominator is $(1-q)t^2-q-t^2(1-2q)s^2$ and $0<q<1/2$. Set $r=s_0+2L(s_0)\in[s_0,1]$. The constraint gives
$$
 2L(s)\le (r-s)_+\quad(s<s_0),\qquad
 2L(s)\ge (r-s)_+\quad(s>s_0).
$$
Thus replacing $2L(s)$ by $(r-s)_+$ increases the signed integral or leaves it unchanged. For $0\le u\le1$,
$$
 \int_0^r (r-s)\frac{u^2}{1-u^2s^2}\,ds=K(ur)
$$
by differentiating in $r$ and using $K'(x)=\operatorname{artanh}x$, with the endpoint by continuity. This proves (2). The triangle here can actually occur, for example when $Y$ is trivial and a classical $R$ indexes the binary ensemble above.

## 2. Both halves of a complementary pair

Take a pure state on $RYZA$ with arbitrary finite side systems. Write $B,E$ for the two outputs of a dilation of $\mathcal N=\mathcal N_{p,q}$ on $A$. For $D=Y,Z$ put $I_D(u)=I(R;DA)$ after $D_u$ acts on $A$. The channel flag gives
$$
 I(R;DB)=(1-q)I_D(t)+q I(R;D).
$$
By purity $I(R;YE)=2S(R)-I(R;ZB)$. Also
$$
 I_Y(0)+I_Z(0)=2S(R),\qquad
 I_Y(1)+I_Z(1)=4S(R)-I(R;Y)-I(R;Z).
$$
The first identity uses the isometry $|i\rangle\mapsto |ii\rangle$ implementing dephasing with identical complementary channel. The second uses purity before applying any channel. Substituting, and writing $J_D(u)=I_D(u)-I_D(0)$, gives the exact identity
$$
 I(R;YB)-I(R;YE)=
 \sum_{D=Y,Z}\big((1-q)J_D(t)-q J_D(1)\big)\le 2 U(p,q). \tag{4}
$$
This is where the complement method in [4] enters. No conditional independence of the side systems is assumed.

Now purify an arbitrary $n$-input density matrix by $R$. At site $i$ apply the dilations at **all other sites**. Use $Y=B_{<i} E_{>i}$ and $Z=E_{<i} B_{>i}$, so $RYZA_i$ is pure. Summing (4) over $i$ telescopes to
$$
 2 I_c(\rho,\mathcal N^{\otimes n})
 = I(R;B^n)-I(R;E^n)\le 2n U(p,q).
$$
The factor two on the left follows from purity of $RB^nE^n$. The regularized coherent-information formula [2] proves (1) for arbitrary codes. The division by two is specific to this purification. Applying (4) directly to a classical message would not give the same bound on private capacity.

## 3. An explicit interior pair

At $p=q=1/8$ take the uniform orbit under the sixteen two-qubit Paulis modulo phase of the state in [5, Theorem 2],
$$
 \sigma=(1-\epsilon)|v\rangle\langle v|+\epsilon|\Phi^+\rangle\langle\Phi^+|,
 \quad \epsilon=1/15000,\quad
 v=\frac{9(|00\rangle-|11\rangle)+10(|01\rangle-|10\rangle)}{\sqrt{362}}.
$$
Here $\Phi^\pm=(|00\rangle\pm |11\rangle)/\sqrt2$. The pinned interval certificate [5] gives, in bits,
$$
 2 U/\ln 2 <0.548775427,\qquad
 I_{\rm priv}(\text{orbit},\mathcal N^{\otimes2})/\ln2>0.548775777 .
$$
For the first inequality [5] bounds even the optimized one-use private information. The independent formulas below only require the binary maximum. Thus $P-Q>1.7\cdot10^{-7}$ bits per use by [2]. Section 4 gives a purely analytic separation independent of this certificate.

Here are direct instructions for checking the two numbers. The optimizing radius is the unique positive stationary point. Indeed the derivative of the objective is $(1-q)t\operatorname{artanh}(tr)-q\operatorname{artanh}r$ and its derivative is $k(r)$ from §1. At this point in parameter space $k$ changes from positive to negative, and the objective derivative tends to $-\infty$ at one. Bisect using the sign of
$$
 (4+3r)^{21}(1-r)^4-(4-3r)^{21}(1+r)^4 .
$$
For the orbit, covariance and the maximally mixed average give private information
$$
 2 b + S(E^2_\sigma)-S(B^2_\sigma),\qquad
 b=(1-q)(\ln2-h(p))-q\ln2 . \tag{5}
$$
This follows by subtracting the average coherent information of the ensemble members from the coherent information of their average. The Pauli $X$ swaps the two conditional environment vectors on the transmitted branch and $Z$ leaves their projectors unchanged. On erasure the environment gets the whole input. These are output unitary changes, and the receiver is Pauli covariant as well.

For use in both §§3 and 4 write $v=\cos\theta\,\Phi^-+\sin\theta\,\Psi^-$ with $\Psi^-=(|01\rangle-|10\rangle)/\sqrt2$, $c=\cos\theta$, $s=\sin\theta$, $l=p(1-p)$, $d=(1+t^2)/2$, $f=1-\epsilon$. Here $(c,s)=(9,10)/\sqrt{181}$ in the numerical example. Split the entropy difference by erasure patterns. Their Shannon entropies cancel. The following are normalized blocks, with the pattern weights still to be applied.

* With neither input erased, weight $(1-q)^2$, the receiver has two scalar entries $2lf c^2+\epsilon d$, $2lf s^2$ and a two-by-two block with diagonal $(df c^2+2l\epsilon, df s^2)$ and off-diagonal $ftcs$ in the Bell basis. The environment has diagonal $((1-p)^2,l,l,p^2)$ and anti-diagonal entries $l(f\cos 2\theta+\epsilon)$. These follow by applying the independent phase flips or, on the environment, by preparing $\phi_i=\sqrt{1-p}|0\rangle+(-1)^i\sqrt p |1\rangle$ for each computational letter $i$.
* With exactly one erasure, total weight $2q(1-q)$, the receiver eigenvalues are $(1\pm ft\sin 2\theta)/2$. The environment spectrum is the union of the spectra of two matrices
$$
 \frac12\begin{pmatrix}
 f(1\pm t\sin 2\theta)&\sqrt{f\epsilon}(c\pm ts)\\
 \sqrt{f\epsilon}(c\pm ts)&\epsilon
 \end{pmatrix}. \tag{6}
$$
Indeed for the first input transmitted the environment is a mixture of the vectors $\phi_0\otimes(c,s)$, $\phi_1\otimes(s,c)$ with weights $f/2$ each and $\phi_0\otimes(1,0)$, $\phi_1\otimes(0,1)$ with weights $\epsilon/2$ each. Its Gram matrix splits by even and odd combinations. For the other erasure pattern conjugate the input by swap and then by $Z\otimes Z$, which restores both pure-state projectors.
* With both erased, weight $q^2$, the entropy difference is $h(\epsilon)$.

Only squared off-diagonal entries are needed, all rational at the specified point. For a direct interval check one can enclose the quadratic eigenvalues by rational bounds on square roots, reduce logarithms by powers of two and bound the tail of the inverse hyperbolic tangent series by a geometric sum. The numerical inequalities quoted above are from [5]. The [independent interval program](../verify.py) uses these block formulas and bisects the stationary equation 56 times. With assertions enabled, `python3 verify.py` encloses the achieved rate minus the converse bound between 175525 and 175526 units of $10^{-12}$ bits per use. This interval bounds the difference between the exhibited lower and upper certificates. The actual capacity gap can be larger.

## 4. Analytic separation for every fixed phase-flip probability

We give the analytic comparison explicitly. The two-use perturbation and its exponent derivative are from [5, §4]. The converse only needs the following elementary estimate. Put
$$
 N_0=t\ln\frac{1-p}{p}=2t\operatorname{artanh}t.
$$
For any $0<a<N_0$, as $q\downarrow0$,
$$
 U(p,q)-b
 =\max_{0\le x\le1/2}
 \{q h(x)-(1-q)[h(p+tx)-h(p)]\}
 \le q e^{-a/q}. \tag{7}
$$
Here $r=1-2x$. On a sufficiently short fixed interval at zero, $(1-q)[h(p+tx)-h(p)]\ge ax$ for all sufficiently small $q$, by the derivative at zero. Outside the interval the displayed objective is uniformly negative for small $q$. Maximizing $q x(1-\ln x)-ax$ gives (7).

For the private lower bound let $\theta$ be fixed close to $\pi/4$ and use the orbit in §3 with $\epsilon$ now variable. From the displayed blocks,
$$
 S(E^2_\sigma)-S(B^2_\sigma)
 =\epsilon\big[(2q(1-q)A(\theta)+q^2)\ln(1/\epsilon)
              -(1-q)^2 N(\theta)+O(q)\big]+O(\epsilon^2\ln(1/\epsilon)),
 \tag{8}
$$
where constants depend only on $p,\theta$. Here
$$
 A(\theta)=\frac{(1-t^2)s^2}{1-t^2\sin^2 2\theta}.
$$
To check (8), at $\epsilon=0$ the input is pure and every pattern gives zero entropy difference. Both no-erasure blocks are full rank near $\theta=\pi/4$, as is the receiver block with one erasure. For (6) the determinant is $f\epsilon (1-t^2)s^2/4$ and the large eigenvalue at zero is $(1\pm t\sin2\theta)/2$. Dividing the determinant by this eigenvalue and adding the two small eigenvalues gives $\epsilon A(\theta)+O(\epsilon^2)$. Their entropy supplies the logarithmic term. All patterns are independent of $q$ before weighting, so the remainder is uniform in $q$.

Write $B_0,E_0$ for the no-erasure blocks on $v$, $B_1,E_1$ for those on $\Phi^+$. Differentiating the full-rank entropy gives
$$
 N(\theta)=\operatorname{Tr} E_1\ln E_0-\operatorname{Tr} B_1\ln B_0 .
$$
At $\theta_*=\pi/4$ one has
$$
 A=1/2,\quad A'=1,\quad N=N_0,\quad
 N'=2t^2+2t(1-t^2)\operatorname{artanh}t .
$$
For clarity the two traces at this point are $\ln l+N_0$ and $\ln l$. Their derivatives, in the same order, are
$$
 -(1-t^2)-(1-t^2)^2\operatorname{artanh}(t)/t,\qquad
 -(1+t^2)-(1-t^4)\operatorname{artanh}(t)/t .
$$
These follow from the two-by-two blocks in §3. At the center $E_0$ is diagonal and its derivative has anti-diagonal $-2l$. In the receiver's two-by-two block the eigenvectors are the sum and difference vectors and its derivative is $\operatorname{diag}(-d,d)$. Both calculations use the divided difference $(\ln x-\ln y)/(x-y)$ for the logarithm in an eigenbasis, with $1/x$ at equal entries.

It follows that
$$
 \left.\frac{d}{d\theta}\frac{N(\theta)}{2A(\theta)}\right|_{\theta_*}
 =-2t\big[(1+t^2)\operatorname{artanh}t-t\big]<0 .
$$
Thus for a fixed $\theta$ slightly above $\theta_*$ choose constants
$$
 0<\frac{N(\theta)}{2A(\theta)}<a'<a<N_0.
$$
Take $\epsilon=e^{-a'/q}$ in (8). The bracket tends to $2A(\theta)a'-N(\theta)>0$ and the remainder is $o(\epsilon)$. Equation (5) and the private coding theorem give $P\ge b+C e^{-a'/q}$ with $C>0$ for all sufficiently small $q>0$. By (1) and (7), $Q\le b+q e^{-a/q}$. This proves the strict separation without any numerical inputs.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008903/)

[1] Leditzky, Leung and Smith, [Dephrasure channel and superadditivity of coherent information](https://arxiv.org/pdf/1806.08327v3), especially the capacity definitions and single-letter separation. See also Wu, Ma and Fullwood, [On small perturbations of coherent information](https://arxiv.org/pdf/2507.16920), Proposition 4 and its dephrasure application.

[2] Devetak, [The private classical capacity and quantum capacity of a quantum channel](https://arxiv.org/pdf/quant-ph/0304127), for the unassisted regularized formulas.

[3] Danilo Hernandez, [#39 on PC-306](https://github.com/OpenRSI-Foundation/physics-commons/issues/39), [fixed proof, Step 1](https://github.com/unbowedgod/openrsi-physics-submissions/blob/e3c86b3de2366944c34cc3cb9d979ede8cec0b26/PC-306/submission/proof.md), and Hirche and Tomamichel, [Quantum Rényi and f-divergences from integral representations](https://arxiv.org/pdf/2306.12343), Corollary 2.3.

[4] DelicateNorman, [review #1753 of #39](https://github.com/OpenRSI-Foundation/physics-commons/issues/1753), for purity on the complementary channels, the private-capacity positivity threshold and the earlier linear upper bound.

[5] [#2794 on PC-8901](https://github.com/OpenRSI-Foundation/physics-commons/issues/2794), [pinned proof, Theorems 2 and 3](https://github.com/QingyunQian/OpenProblemHunter/blob/68b7213de71d0ebc9c84aeb5a7b3c8d59a9951ce/problems/PC-008901-dephrasure-private-superadditivity/proof.md) and [prior interval certificate, primary witness](https://github.com/QingyunQian/OpenProblemHunter/blob/68b7213de71d0ebc9c84aeb5a7b3c8d59a9951ce/problems/PC-008901-dephrasure-private-superadditivity/verification_output.txt), for the two-use private ensemble and its asymptotics.

[6] [#7874 on PC-8902](https://github.com/OpenRSI-Foundation/physics-commons/issues/7874) and [Exact one-use private information of the dephrasure channel](https://github.com/LUOLINGc325/EDGE-Public/blob/2de57b49d85a44bc9cac2b7862f3c6e44b249e17/papers/dephrasure-private-information-geometry/paper.md) concern optimization over one-use ensembles. The bound in (1) does not require those optimality results.

## Prior work on this problem

Related results on different questions are [#39](https://github.com/OpenRSI-Foundation/physics-commons/issues/39) and [#1753](https://github.com/OpenRSI-Foundation/physics-commons/issues/1753) for the positivity threshold and a linear upper bound, [#2794](https://github.com/OpenRSI-Foundation/physics-commons/issues/2794) for the private encoder, and [#7874](https://github.com/OpenRSI-Foundation/physics-commons/issues/7874) on the one-use optimum. The new all-block nonlinear converse establishes the strict capacity separation.
