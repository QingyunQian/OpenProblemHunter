# Confirmation at every finite reference depth

I use the **confirmation without a terminal outcome** route of PC-10424. I give a semantics and experiment. The semantics explicitly includes the Born rule as a statistical hypothesis to be tested. It supplies no derivation of that hypothesis from unitarity and no perspective-independent selection of a string.

## Rule

A context consists of a preparation and an ordered list of physical interactions with their readout algebras. The assertion “the friend's memory says $x$” in a readout sector means that the conditional state of the memory has support in its physical report subspace $F_x$. These are the orthogonal subspaces which, under the stipulated readout coupling, reliably produce report $x$. The same criterion applies to body records and to a later memory that reports the friend's report. This is a functional identification of a remembered outcome. It makes no claim about phenomenal states beyond physically reportable differences.

More precisely, in a description $\rho$ at a further reference let $C_y$ be a projector of the available context register, commuting with $F_x$. For nonzero context weight set
$$
 v_y(x)=\mathrm{Tr}(F_x C_y\rho C_y)/\mathrm{Tr}(C_y\rho).
$$
Value one assigns $x$, value zero excludes it, and an intermediate value leaves it indefinite there. The support-one criterion is just $F_x C_y\rho^{1/2}=C_y\rho^{1/2}$, so its truth does not require a probability threshold. For sequential noncommuting interventions first evolve through the indicated instrument with its record register retained. Joint assertions apply only to records simultaneously available there. There is no rule to project an unobserved earlier value into an interference experiment.

The index $y$ is a **condition** in the next description. A claim that this condition itself obtained has to be evaluated by the same rule relative to a further register. No register is exempt. The objects supplied for an experiment are the conditional assignments for *all* non-null sectors at each finite depth. There is no marked path of actual indices. In particular a superobserver can assign a definite correlation and no definite individual result. Given a report-bearing sector, a friend's local utterance and a later retained memory must agree in that sector. There is no corresponding inference from one sector's conditional statement to another's unconditional state.

## Extension and consistency

For $n$ independent trials, let $x$ denote the binary string and $k(x)$ its count of ones. Absorb phases into orthonormal laboratory vectors $|L_x\rangle$ including the pointer. At each depth $m\ge0$ use
$$
 |\Omega_m(p)\rangle=\sum_x
  p^{k(x)/2}(1-p)^{(n-k(x))/2}|L_x\rangle
  |x\rangle_1\cdots|x\rangle_m .
$$
A new blank register copies the preceding orthogonal report by an isometry, extended to a unitary. At $m=0$ it copies the friend. Relative to sector $x$ of register $m$ the preceding $m$ reports are definite and equal, by orthogonality. A register storing only a function $f(x)$ settles exactly the corresponding coarse statement, in general leaving the individual string indefinite.

For every extension, the isometry intertwines all preceding record projectors with their extensions by identity on the image. Consequently every old diagonal assertion and its likelihood, including conditional ones, are unchanged. This proves consistency to arbitrary depth by induction. One does not take an infinite tensor product, choose a hidden infinite string, or elevate the last register of a calculation into an observer outside the theory. Consistency concerns the copied report algebra. It would be false for the whole noncommutative algebra.

For example, for one fair trial Wigner may instead measure in the plus/minus basis of the two laboratory vectors at depth zero. The plus result is certain. In that sector both original reports have value $1/2$. Treating a previous definite experience in a conditional sector as a classical mixture for Wigner would give plus probability $1/2$, in direct conflict with the experiment. A previously copied external tag left untouched makes the lab-only plus probability $1/2$ by orthogonality. Measuring instead on the enlarged laboratory including all tags restores the coherent prediction. Such an intervention need not leave an accessible record of the original frequency. No verification is claimed after destruction of the evidence.

## A falsifiable test in the report algebra

Compare the preparation's predicted probability $p$ with the rival $q$, both strictly between zero and one. A physical reversible computation on the friend's record can write the sign of
$$
 B(x)=k(x)\log(p/q)+(n-k(x))\log((1-p)/(1-q)).
$$
This register reports the preferred hypothesis. The Born hypothesis for $p$ and the rival give the two binomial laws on the same register before reading the data. The log ratio per trial converges to $D(p\Vert q)>0$ under $p$ and to $-D(q\Vert p)<0$ under $q$. Even at finite $n$, putting $b=\sqrt{pq}+\sqrt{(1-p)(1-q)}<1$, the sum of the two decision errors with a fixed tie rule is
$$
 \sum_x\min(P_p(x),P_q(x))\le \sum_x\sqrt{P_p(x)P_q(x)}=b^n .
$$
Every equality about the register and both likelihoods survive every further report-preserving extension. The test is informative before conditioning on the result. One must not condition on the very string being tested and then use its conditional certainty as evidence. If recording selects a subset $A$, the log likelihood inside that subset is $B(x)+\log[P_q(A)/P_p(A)]$ for a common selection rule. A singleton selection cancels all evidence. This control distinguishes confirmation from the tautology that a record agrees with its copy.

Thus an indefinite reference can predict how well an internal evidence register discriminates the two laws, and each definite report sector has a definite inference that can be remembered and communicated. Atypical strings give contrary inferences. The experiment confirms or disfavors a given prediction in the usual relative statistical sense. It cannot identify an absolute experienced outcome or distinguish theories agreeing on every accessible record distribution. Requiring such a stronger conclusion would change the operational confirmation question.

The iteration objection is discussed by [Riedel](https://arxiv.org/abs/2403.04069). See also [Relative Information, Relative Facts](https://arxiv.org/abs/2510.11349) and [Zwirn on tracking](https://arxiv.org/abs/2606.01349). The contribution here is the explicit unbounded-depth family, its restriction to a commuting record algebra and a finite-sample distinguishing test within it.
