# A proposed common-readout test for relative facts over a chosen time window

A fixed commuting register can distinguish two alternatives at every known time while failing common calibration. Use three readable labels 0,1,2. Start with conditional memory states |0〉 and |1〉. Rotate the first from 0 to 2 in their plane, then the second from 1 to 0, then the first from 2 to 1. At each stage a unitary on the memory fixes the unused label of the other branch. Read only the same three diagonal projectors. Their conditional supports are disjoint throughout, so at each known instant the label determines the input perfectly. At the endpoints the code is interchanged. A single effect answering yes on the first input must assign both ≥1−e and ≤e to label 0. Thus e ≥ 1/2, attained by the fair coin. The two-label drift below alone does not separate the tests.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9608#issuecomment-8111263612) points to [Di Biagio and Rovelli, Secs. III, VII and Appendix B](https://arxiv.org/abs/2510.11349) on graded confidence for fixed commuting variables. The three-label example separates perfect instantaneous information in such a fixed register from one decoder valid without the read time.

## The operational choice

I propose that a value is definite at the resolution of an apparatus when **one calibrated pointer question** can stand in for the intended sharp question over the whole read-time uncertainty window, to the specified accuracy. The exact limit uses zero error. This is a rule for when an apparatus counts as having acquired a fact, without assigning an observer-independent collapse time. One must specify the apparatus interface and the time resolution. In particular an arbitrarily high prior probability of one answer is not by itself evidence of a record.

Let $P$ be a nontrivial yes projection on a finite system, $\tau$ the ready state, $U_t$ the joint evolution, and $\mathcal A$ the finite-dimensional algebra of readable apparatus variables. For a pointer effect $0\le M\le1$ there define
$$
 E_t(M)=\operatorname{tr}_A[(1\otimes\sqrt\tau)U_t^\dagger(1\otimes M)U_t(1\otimes\sqrt\tau)] .
$$
For the acquisition of the input value take $P$ at preparation. In a nondemolition interaction this is also the corresponding value during the measurement. For a destructive interaction it is a dated record, not a statement that a later remeasurement will agree. To require repeatability too, one can separately test the supremum probability of a disagreement between the pointer and the final system projection: use the largest eigenvalue of the effect obtained by replacing $1\otimes M$ by $(1-P)\otimes M+P\otimes(1-M)$.

For a compact interval $J$ set
$$
 e(J)=\min_M\ \max_{t\in J}\|E_t(M)-P\|,\qquad d(J)=1-2e(J).
$$
The effect $1/2$ is always allowed, hence $0\le d\le1$. If the physical pointer is already fixed, use that effect with optional classical relabeling and randomization throughout the window. For more than two alternatives replace the binary error by half the diamond distance of the two classical-output measurement channels, minimizing over one accessible POVM. A recorded value has the pointer's Born law. The degree above refers to the reliability of identifying it with the intended system value; stochastic outcome and readout error are different.

The binary expression already gives the entanglement-assisted error. Put $D=E_t(M)-P$. For an arbitrary reference and input $\rho$ the two output differences are opposite blocks $\pm\operatorname{tr}_S[(D\otimes I)\rho]$. Their half trace norm is at most $\|D\|$ by duality against a Hermitian contraction on the reference. An extremal eigenvector input attains equality. Thus a perfect record identifies the event even when the system had correlations inaccessible to the apparatus.

## First passage, and a no-plateau theorem

For read-time uncertainty $[t,t+\delta]$ and allowed error $\epsilon<1/2$ take the earliest $t$ with $e([t,t+\delta])\le\epsilon$, or no formation in the experiment if the set is empty. The effect set is compact. On compact timing ranges the minimum is attained and depends continuously on $t$ by uniform continuity of the channel. This definition can be applied retrospectively to a trailing window as well. It does not imply permanent irreversibility. A later failed window describes record loss.

There is a certified finite mesh algorithm. For a mesh of covering radius $\eta$ minimize $r$ under $0\le M\le1$ and $-rI\le E_s(M)-P\le rI$ at each mesh point $s$. The answer is a lower bound on $e(J)$. Add $2\eta\sup_J\|H(t)\|/\hbar$ for an upper bound, by differentiating the conjugated effect. This works also at degeneracies and without a fixed basis for the apparatus dynamics.

Suppose the evolution is real analytic on a connected time interval containing preparation $U_0=1$ and the read window. Then **no exact nonzero-duration record is possible for a fixed pointer**, even when the optimal pointer is selected retrospectively. If $e(J)=0$ its attaining effect has $E_t(M)=P$ on an interval, hence by analyticity at zero. But $E_0(M)=\operatorname{tr}(\tau M)I$ cannot equal $P$. Even allowing an individually retuned perfect effect at every time on an interval would require orthogonality of the reduced pointer states for two fixed opposite eigeninputs throughout it. Their trace overlap is analytic and equals $\operatorname{tr}\tau^2>0$ at zero. Switching off a pulse piecewise, or using a nonanalytic limit, can evade this theorem.

## A soluble noisy pointer

Take a qubit label $\pm1$ controlling opposite rotations of a qubit memory about $y$ through angles $\pm gt$ from ready Bloch vector $r\hat z$, $0\le r\le1$. For example use $H=\hbar g Z\otimes Y/2$, with $g>0$. The pointer vectors are $r(\pm\sin gt,0,\cos gt)$. The pulled-back measurement is diagonal because the system control is preserved. At each time the minimum average binary error at equal priors is $(1-r|\sin gt|)/2$, by taking the positive eigenspace of the state difference. It lower bounds the worst-input error. On a window with constant sign of sine the same signed $X$ pointer balances both errors and attains the pointwise bound simultaneously. A window crossing a node necessarily has error $1/2$, which random guessing attains. Thus
$$
 d(J)=r\min_{s\in J}|\sin gs|.
$$
If $r>0$ and $h=(1-2\epsilon)/r\le1$, the first possible start is $\arcsin(h)/g$ provided $g\delta\le\pi-2\arcsin h$ and the window fits in the experiment. Otherwise no such window exists. The pure noiseless memory has isolated perfect times but no exact plateau during continuous rotation. Stopping the coupling at $\pi/(2g)$ and leaving the pointer fixed produces a permanent exact record for $r=1$.

Finally a perfect instantaneous correlation can also be spoiled by **pointer drift alone**: after writing orthogonal basis states, rotate the memory by a common unitary continuously from identity to a swap. Every instantaneous pair is orthogonal, but any fixed effect over this interval has worst error at least $1/2$ by comparing the two endpoint assignments to the same memory state. This separates the proposed timing test from an instantaneous maximal-information test. A synchronized compensator would be a different physical interface.
