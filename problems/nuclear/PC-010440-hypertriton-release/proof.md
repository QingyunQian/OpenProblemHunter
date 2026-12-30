# PC-10440 · Conditional bound and continuum split for compact Lambda-d release

**Partial result.** Partial model calculation. The initial fraction, survival law, interaction and drive are chosen inputs. No physical breakup probability or general thermal shortfall is established.

This revision isolates the Lambda-d calculation, gives the exact dependence on the two assumed probabilities and limits the precursor comparison to these inputs.

Section IV of [The Hypertriton Puzzle](https://arxiv.org/pdf/2410.05569) distinguishes persistence of a compact precursor from its eventual bound fraction. I use a $\Lambda d$ halo channel, motivated by [three-body calculations](https://arxiv.org/abs/nucl-th/9608026). The interactions below are an effective model. Their strengths are specified inputs, without a claim that the fireball potential or the precursor wave function is experimentally determined. I measure energy in MeV, distance in fm and time in fm/$c$.

## Conditional evolution and open channels

At chemical freeze-out put one color-singlet cluster in the hypertriton spin and charge sector. Give it a protected interval of 5, a favorable assumption about its initial survival. An explicit holding Hamiltonian has the packet below as an eigenstate with zero coupling to the orthogonal sector, e.g. $E_c P_c+(1-P_c)H_{\rm aux}(1-P_c)$ with $P_c$ its one-dimensional projector and a bounded auxiliary Hamiltonian. End protection suddenly at $t=0$ as measured from release. The packet is continuous there. The holding energy can be set to the packet's mean release energy. The changing medium can exchange energy with the relative motion.

Use a direct sum of two orthogonal asymptotic channels. In the $\Lambda d$ channel work with reduced radial functions in $L^2(dr)$ on the half-line with $u(0)=0$. The final Hamiltonian is
$$
 H_0=-C\partial_r^2-D\,1_{r<a},\quad
 C=(\hbar c)^2/(2\mu),\quad\mu=700,\quad a=1.4 .
$$
For separation energy $B$, put $k=\sqrt{B/C}$, choose $qa\in(\pi/2,\pi)$ solving $q\cot(qa)=-k$ and set $D=B+Cq^2$. This enforces continuity of the logarithmic derivative. For the chosen depths $a\sqrt{D/C}<3\pi/2$, so only one radial bound state occurs. Its normalized wave function is
$$
 b(r)=N\begin{cases}\sin(qr)&r<a,\\
 \sin(qa)e^{-k(r-a)}&r\ge a,\end{cases}
\quad N^{-2}=a/2-\sin(2qa)/(4q)+\sin^2(qa)/(2k).
$$
The other channel is the three-free-particle continuum at threshold 2.225 above $\Lambda d$, with the same rounded spectator reduced mass and a second free Jacobi coordinate of reduced mass 469. It is a separate breakup channel, so that its norm does not get counted again as a deuteron. Spin labels are held fixed. Assume negligible transfer between these two channels after release except for the irreversible collisions below.

At release the $\Lambda d$ component is $\sqrt{f}\,u$, with $f=0.90$ and
$$
 u(r)=\sqrt{2/R}\sin(\pi r/R)\,1_{0<r<R},\quad R=2.2 .
$$
The other component is $\sqrt{1-f}$ times the same radial packet times a normalized three-dimensional Gaussian proportional to $\exp[-x^2/(2R^2)]$ in the second coordinate. Compactness here refers to the halo coordinate. The conditional mean excitation in the first channel is
$$
 E_2=C(\pi/R)^2-D[a/R-\sin(2\pi a/R)/(2\pi)]+B .
$$
This uses the energy quadratic form, since the derivative has a jump. The free channel gives $E_3=C(\pi/R)^2+2.225+B+3(\hbar c)^2/(4\cdot469 R^2)$. The total vacuum mean $fE_2+(1-f)E_3$ is 31.4–32.9 in the examples. The attractive medium term below lowers the initial expectation further. This satisfies a 40 MeV **mean** excitation criterion. It does not impose a sharp energy cutoff on a compact packet.

After release the first component evolves under
$$
 H(t)=H_0-W e^{-t/\tau}1_{r<R},\qquad W=10,\quad\tau=5 .
$$
The second evolves freely with its threshold phase. For both take a common destructive collision hazard $\Gamma(t)=0.12(1+t/5)^{-3}$, corresponding for example to $n_0=0.08$ fm$^{-3}$ and $\langle\sigma v\rangle=1.5$ fm$^2$ in a freely diluting volume. These are benchmark inputs. Each such collision sends the precursor into a separate lost sector without recapture. Equivalently the no-jump Hamiltonian adds $-i\hbar\Gamma(t)/2$ times the identity. This commutes with the coherent propagation, and the survival factor is $S=\exp(-\int_0^\infty\Gamma dt)=e^{-0.30}$.

If $p$ is the asymptotic squared overlap with $b$ of the **unit-normalized** first component evolved without absorption, the mutually exclusive probabilities in the order bound, $\Lambda d$ continuum, three-body continuum, destructive collision are
$$
 \boxed{(Sfp,\ Sf(1-p),\ S(1-f),\ 1-S)} .
$$
Once the medium is gone $p$ is constant, even while the continuum part continues spreading. Convergence follows also in the interaction picture since the perturbation is integrable in operator norm.

## A shape-independent obstruction

For any normalized packet supported in $r\le R$ the initial bound fraction is at most
$$
 p_R=\int_0^R|b|^2dr=1-\frac{b(R)^2}{2k}\quad(R\ge a)
$$
by Cauchy–Schwarz. With an initial probability $\epsilon$ outside this region one may replace $\sqrt{p_R}$ by $\min(1,\sqrt{(1-\epsilon)p_R}+\sqrt{\epsilon(1-p_R)})$ for the amplitude bound at that fixed leakage.

Write $P=|b\rangle\langle b|$ and let $V(t)$ be any bounded self-adjoint drive of spectral width $w(t)$ added to the vacuum Hamiltonian. For the loss-free state let $z=\langle P\rangle$. Since $[P,H_0]=0$, only the off-diagonal block contributes:
$$
 |\dot z|\le 2\|PV(1-P)\|\sqrt{z(1-z)}/\hbar
 \le w(t)\sqrt{z(1-z)}/\hbar .
$$
The second inequality subtracts the center of the spectral interval. Integrating the derivative of $\arcsin\sqrt z$, by continuity at endpoints, gives
$$
 z(\infty)\le\sin^2\left(\min\left[\pi/2,\arcsin\sqrt{p_R}
 +\frac{1}{2\hbar}\int_0^\infty w(t)\,dt\right]\right).
$$
This also holds for a coherent multichannel drive on the direct sum with its vacuum projector, provided the bound-state component of the initial packet has the stated spatial support in the halo channel. Common destructive loss multiplies the ceiling by $S$. The same bound extends to statistical mixtures of supported pure states.

For the selected exponential field the area is 50 MeV fm/$c$. With $B=0.1,0.2,0.4$ the values of $p_R$ are 0.1641, 0.2236 and 0.3003. The collision-free bounds after driving are **0.2677, 0.3369, 0.4216**. Even with $f=1$ and no loss, reaching 90 percent would require respective areas of at least 328, 299, 264 MeV fm/$c$. These are necessary conditions. An energy shift proportional to the identity has zero width and cannot by itself help. For a different short-distance halo interaction one should replace $p_R$ by its actual interior norm.

## Conditional branching calculation

Only the bound versus continuum split within the $\Lambda d$ sector is computed dynamically. Let $p$ be its conditional bound probability. The displayed weights are exactly $(Sfp,Sf(1-p),S(1-f),1-S)$ in table order. Varying the assumed $S,f$ over their unit squares gives bound probability anywhere in $[0,p]$, but the bound-to-continuum odds remain $p/(1-p)$ for $Sf>0$ and $p<1$. That is the prediction invariant to these two assumptions. There is no sourced breakup cross section or calculation of transitions into the $pn\Lambda$ sector here. The drive strength 10 MeV, duration parameter 5 fm/c and 1.4 fm well radius are illustrative inputs only.


The code computes the exact vacuum overlap by quadrature and evolves the conditional first component with centered radial differences and midpoint Crank–Nicolson steps. The step is the unitary Cayley transform of the Hermitian discretization. It projects onto the lowest eigenvector of the **vacuum** grid Hamiltonian at time 30. Ignoring the remaining drive changes the probability by at most $W\tau e^{-6}/(2\hbar)<0.00032$ from the same differential inequality.

|$B$|$p(0)$|$p(30)$|bound|$\Lambda d$|$pn\Lambda$|lost|required initial multiplier|
|---:|---:|---:|---:|---:|---:|---:|---:|
|0.1|.13884|.15382|.10256|.56418|.07408|.25918|9.75|
|0.2|.19071|.21045|.14031|.52643|.07408|.25918|7.13|
|0.4|.25895|.28418|.18947|.47726|.07408|.25918|5.28|

The last column is the reciprocal of the final bound probability. Digits show reproducibility. At box size 160, halving the mesh and time step from $(0.02,0.025)$ to $(0.01,0.0125)$ changes $p(30)$ by less than $10^{-4}$. Extending the box from 120 to 160 on the middle mesh changes it by less than $5\cdot10^{-6}$. Removing the drive preserves the initial overlap at grid accuracy. These are convergence diagnostics. The preceding analytic obstruction is independent of the discretization.

## Conditional implication

For these specific model inputs even a protected lifetime, a low mean excitation and an attractive residual field do not convert a thermal number of compact clusters to a thermal number of halos. With the computed branching probabilities the shortfall requires five to ten times as many precursors, or an additional source. The collision-free bound shows why just reducing the assumed breakup cross section is insufficient. An extended initial halo tail, much larger off-diagonal coherent coupling, dissipative capture or continuing production from uncorrelated constituents could change this conclusion. Neither the separation energy nor the thermal yield alone fixes those inputs.

[References and reproducibility](README.md)

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010440/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13791#issuecomment-8206809349) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/36b54d3d2c6659a5e20a9c3d23b9f784418ac97c/problems/nuclear/PC-010440-hypertriton-release) · [Sources and checks](README.md)
