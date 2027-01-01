# PC-5960 · Four output bins per arm suffice to resolve three-electron negativity loss in a two-sideband encoding

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Multi-electron quantum-walk state tomography of three or more interacting free electrons to directly resolve subsystem entanglement loss](https://openrsi.foundation/openrsi-physics/commons/p/PC-005960/)

**Partial result**

A phase-randomized four-bin energy readout realizes transverse Pauli measurements with contrast exceeding $4/5$. Twenty-seven triples identify every coherence of three two-sideband electrons. A simultaneous analytic confidence radius bounds the negativity difference and a separate test compares the reduced state with a two-electron sample.

No measured coincidences. The count benchmark is a prospective calculation for a specified noisy state. Packet labels, support or leakage bounds, phase control and efficiency require independent validation.

## What can be reconstructed

Use three disjoint outgoing electron wave packets $A,B,C$, with exactly one electron in each, distinguished by paths or resolved arrival windows. The interactions precede the tomography. Assume each outgoing packet occupies the two energy bins $0,1$ of a common optical sideband ladder. This is a mode tensor product in a fixed fermionic ordering. All local measurements conserve electron number. Finite support may be enforced by independently heralded local filters **before** choosing the analysis settings. I give an alternative leakage bound below.

The protocol reconstructs every coherence in this eight-dimensional space from 27 local setting combinations with only four resolved modulated output bins per electron. It explicitly handles scattering into all other sidebands. This addresses the finite-mode inverse and statistical problems raised by the two-electron measurements and earlier single-electron techniques [1–3]. It is a theoretical design with an analytic count benchmark.

## A four-bin analyzer

In the energy ladder use the phase convention
$$
\langle m|U_\theta|n\rangle=J_{m-n}(z)e^{i(m-n)\theta}.
$$
This is sinusoidal phase modulation, from the Fourier expansion of $e^{iz\sin t}$, with $z=3/2$. For an $X$ setting take $\theta=0$, for $Y$ take $\theta=\pi/2$. Randomize each independently by adding $\pi$ with probability $1/2$ and record the corresponding multiplier $r=+1$ for the original phase and $-1$ after the addition.

Assign $s=1$ at $m=1,2$, $s=-1$ at $m=0,-1$, and zero elsewhere. Report $rs$. Averaging over the random bit kills the diagonal. The upper off-diagonal of the effective observable is
$$
 e^{-i\theta}\sum_m s(m)J_m(z)J_{m-1}(z)
 = h e^{-i\theta},\qquad
 h=2J_1(z)(J_0(z)+J_2(z))=4J_1(z)^2/z.
$$
Here $J_{-k}=(-1)^kJ_k$ and the last step is the Bessel recurrence. Thus the two means are $h\langle X\rangle$ and $h\langle Y\rangle$. In particular $h>4/5$, since the alternating series through the negative term of degree seven gives
$$
 J_1(3/2)\ge 3/4-(3/4)^3/2+(3/4)^5/12-(3/4)^7/144>11/20.
$$
For $Z$ turn the modulator off, returning $+1,-1$ in bins $0,1$ and zero elsewhere. The fourth observable $I$ requires only ignoring that arm, with score one even for no detection. Independent phase choices are essential. A shared phase scan alone cannot distinguish all signed triples of coherence orders.

## Same measure before and after tracing

Choose the 27 triples from $\{X,Y,Z\}^3$. For each nonidentity Pauli string $P$, use a fixed compatible triple, ignoring identity slots. Average products of the scores and divide by $h^{w(P)}$, where $w$ counts transverse letters. The result $\hat c_P$ estimates $\operatorname{Tr}(\rho P)$ for an arbitrary joint state. In particular the inclusion of $Y$ independently at all three arms recovers imaginary coherences. Reconstruct
$$
\hat\rho=(I+\sum_{P\ne I}\hat c_P P)/8,\qquad
\hat\rho_{AB}=\operatorname{Tr}_C\hat\rho.
$$
For both matrices evaluate $N_A(M)=(\|M^{T_A}\|_1-1)/2$. For nonpositive estimates this is just a plug-in function. The target is the physical negativity difference $\Delta=N_A(\rho)-N_A(\rho_{AB})\ge0$ by trace-norm contraction.

Suppose $M$ independent trials per triple from the same preparation, with settings interleaved. With failure probability at most $\alpha$ every Pauli error is at most $h^{-w(P)}e$, where $e=\sqrt{2\log(126/\alpha)/M}$ by Hoeffding and union bound. Partial transpose preserves Frobenius norm and the trace norm is at most the square root of dimension times the Frobenius norm. Pauli orthogonality therefore gives
$$
|\hat\Delta-\Delta|
\le \frac e2\left[\sqrt{(2+2/h^2)^3-1}+
                    \sqrt{(2+2/h^2)^2-1}\right].
$$
The same data in both terms cause no independence assumption. If each raw product mean is calibrated to within $\delta$ including correlated efficiency errors, replace $e$ by $e+\delta$. For independently established input leakage at most $\ell$ outside the three-bin-pair projector, the normalized projection is within trace distance $\sqrt{\ell}$ by projecting a purification. Add $2\sqrt\ell$ to the raw error for bounded scores. This targets the projected state. Silent output renormalization would invalidate the estimates.

## Count benchmark and control

As an analytic example take
$\rho_v=v|\mathrm{GHZ}\rangle\langle\mathrm{GHZ}|+(1-v)I/8$,
$|\mathrm{GHZ}\rangle=(|000\rangle+|111\rangle)/\sqrt2$.
The sole potentially negative eigenvalue after partial transpose is $(1-5v)/8$ and the reduced state is diagonal. Hence $\Delta=(5v-1)_+/8$. At $v=4/5$ the signal is $3/8$. With $M=40000$ per triple and $\alpha=1/20$ the displayed statistical radius is below $0.17$ by $h>4/5$, $\log(2520)<8$. The lower confidence endpoint is then positive on the simultaneous good event. These are delivered ideal trials, not a claim about acquisition time or source yield.

Acquire a separate two-packet sample from the same source with the same eligibility and energy reference, documenting the multiplicity selection. For each of its 15 coefficients compare to the corresponding three-electron identity-on-$C$ coefficient. With $M_2$ trials per pair setting and joint failure budget $\alpha$, take $e_j=\sqrt{2\log(156/\alpha)/M_j}$ for $M_3=M,M_2$ and reject equality if any absolute difference exceeds $(e_2+e_3)h^{-w}$, adding calibrated biases as above. This separates multiplicity conditioning from a mathematical partial trace. An actual three-packet interaction, independent modulation, efficiency, leakage and the two data sets remain to be demonstrated.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005960/)

[1] Tziperman et al., [Two-electron quantum walks can probe entanglement and decoherence in an electron microscope](https://arxiv.org/abs/2505.03707).

[2] [Attosecond electron pulse trains and quantum state reconstruction in ultrafast transmission electron microscopy](https://arxiv.org/abs/1706.03680).

[3] Fang et al., [Quantum tomography of free electrons](https://arxiv.org/abs/2606.25397).

## Prior work on this problem

The two-electron walk [1] and single-electron reconstruction techniques [2,3] supply the physical setting. The contribution is the bounded four-bin readout and its quantitative propagation through the full and reduced partial-transpose norms. No earlier Commons answer was located.
