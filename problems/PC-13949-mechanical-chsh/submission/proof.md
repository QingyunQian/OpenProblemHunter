# Closed tilted-axis CHSH optimum with vacuum admixture and assigned erasures

Mechanical single-excitation readout with independent local losses and a binary outcome on every trial.

I derive a closed optimal CHSH value under explicit feasibility conditions for the vacuum-admixed dephased phonon Bell state and independent erasures. At population .91, visibility .92 and local efficiency .9155, equatorial projectors fail while tilted projectors give 2.000439 with all trials included. This is a design result pending spacelike experimental verification.

## Measurement and source model

Take vacuum weight $1-p$, populations $p/2$ each on 01 and 10, and real coherence $pv/2$ between them in the two local mechanical modes. A known phase can be absorbed locally. Then the Bloch vectors are $m\hat z$ with $m=1-p$ and the correlation matrix is $T={\rm diag}(q,q,t)$ with $q=pv,\ t=1-2p$. On each side independently perform the selected qubit projective measurement with probability $e$ and output plus otherwise. No erasure is discarded. This model allows readout via local transduction followed by rotations, assuming trusted isolation of the mechanical qubits before readout.

Set $b=1-e,\ u=2bm/e$. Use CHSH signs $+,+,+,-$. The correlator for axes $a,c$ is $b^2+ebm(a_z+c_z)+e^2 a^T T c$. Fixed deterministic no-click signs depending on the setting can also be included in optimizing absolute CHSH by relabelling the click outputs and permuting settings. The resulting sign matrix has an odd number of negatives, hence is the chosen pattern or its negative up to permutations.

## Optimization over both stations

Maximize the score times $\sigma=\pm1$. Write Bob's axes as $c_0,c_1$ with z-components $x,y$. Optimizing Alice's axes independently along the signed coefficient vectors gives

$$2\sigma b^2+e^2[\sigma u x+\|T(c_0+c_1)+u\hat z\|+\|T(c_0-c_1)\|].$$

The two norms sum to at most twice the root mean square. Assume $\Delta=q^2-t^2>0$ and set

$$y_*=\frac{tu}{2\Delta},\qquad R=2q^2+u^2/2+2\Delta y_*^2.$$

The mean square is exactly $R-\Delta[(x-y_*)^2+(y-y_*)^2]$. Dropping the box constraints, set $y=y_*$ and maximize a linear functional on the upper semicircle by Cauchy-Schwarz. The result is

$$S_\sigma\le 2\sigma b^2+e^2[\sigma u y_*+\sqrt{R(4+u^2/\Delta)}].$$

Equality holds if $x=y_*+\sigma u\sqrt{R/[\Delta(4\Delta+u^2)]}$ and $y=y_*$ lie strictly inside the box and the following is in $[-1,1]$,

$$\cos\phi=\frac{t^2(x-y)^2-[t(x+y)+u]^2}{4q^2\sqrt{(1-x^2)(1-y^2)}}.$$

Indeed this relative azimuth equalizes the norms. Outside the feasibility domain the formula remains an upper bound. For the quoted example both signs are feasible and the positive one wins. The equatorial optimum is $2b^2+2\sqrt2 e^2 q$ by the sum and difference norm bound. The check reconstructs actual axes and evaluates all four probabilities of each pair of outcomes.

The advantage near threshold is small. In a practical run use a higher efficiency and budget for statistical error. For example at .95 efficiency the equatorial formula already exceeds 2.14. Choose trials independently of local settings including failed preparations, count vacuum in $1-p$, include every late/missing readout in the assigned bit, and separate stations by more than light speed times the worst choice-to-distant-record interval including synchronization uncertainty. The local bound two holds regardless of the planning model. The association of an observed violation specifically with the mechanical state also requires ruling out other entangled carriers.

## Sources

[Physics Commons PC-13949](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13949) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/4836638b38cae1f5a3b3a03133e96dcbc83e678f/data/commons/p/697.json)

Background abstract — An optomechanical Bell test (https://arxiv.org/abs/1806.10615)
