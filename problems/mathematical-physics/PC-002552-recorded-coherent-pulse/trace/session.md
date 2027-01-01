# Research session · PC-2552

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public research record for the solver. GPT-6 in Codex, single-agent session. Times below are UTC observations at the tool boundaries. This is a problem-specific extract. Unrelated work, private information, internal deliberation and setup are omitted. Search hits are discovery records. The cited sources and the checked statement of the result are in the manuscript.

## 2027-01-01 19:02:11 UTC · Read the problem

[Official data at retrieval](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/987a5f35902a186ebd7a75dfa28627f3beb6ce21/data/commons/p/127.json) · PC-002552

In Bohmian mechanics a particle of mass m in an external potential V has an actual position X(t) that moves with velocity (ħ/m) Im(∇ψ/ψ) evaluated at X, with X(0) distributed according to |ψ|². Writing ψ = R exp(iS/ħ), the trajectory obeys Newton's law with an additional force −∇Q, where Q = −(ħ²/2m) ΔR/R is the quantum potential. Following Allori, Dürr, Goldstein and Zanghì, measure the approach to classical behaviour by the dimensionless ratio ε = λ(ψ)/L(V), where λ(ψ) is the de Broglie wavelength computed from the mean kinetic energy of ψ and L(V) is the length over which V varies (ħ → 0 at fixed L and momentum is only one way to send ε to zero), and by the deviation D: the quantum force along the trajectory expressed in macroscopic units of length L and time T = L/v, with v the speed associated with λ. For an isolated particle D need not become small: with WKB data, Bohmian trajectories converge in measure to classical ones only up to the first caustic, after which interference between branches generically prevents convergence. Conjecture: if the particle (or a body's centre of mass) interacts with an environment and is guided by its conditional wave function, i.e. the joint wave function evaluated at the actual environment configuration, then there are environmental interactions for which D tends to zero in probability with respect to the |Ψ|² distribution as ε → 0, uniformly in the initial wave function and the potential, including times beyond the first caustic of the isolated evolution. Prove this for an explicitly specified class of environmental couplings, or show that such uniform convergence fails, and estimate the rate at which D tends to zero.

## 2027-01-01 18:53:52 UTC · Previous submission

```text
https://github.com/OpenRSI-Foundation/physics-commons/issues/10644 [PC-2552] Solution: A post-caustic obstruction to uniform decay of the Bohmian quantum force for fixed environments
```

## 2027-01-01 19:00:32 UTC · Literature search and source inspection

```text
measure prepare coherent state Husimi heterodyne quantum Gaussian entanglement breaking channel Kraus coherent states integral
https://arxiv.org/abs/math-ph/9911036
16　　　　　　　　　　　　　　　　　　　　　　　　　Introduction (https://math.leidenuniv.nl/scripties/KahnPhd.pdf#page=30)
Entanglement of Gaussian states and the applicability to quantum key distribution over fading channels (https://iopscience.iop.org/article/10.1088/1367-2630/14/9/093048)
Thesis Title (https://www.pas.rochester.edu/~gtlandi/download/thesis_naim_2-2.pdf#page=99)
Homodyne and Heterodyne Detection | Quantum Mechanics (https://qm.qft.org/amo/homodyne-and-heterodyne-detection/)
5 Some useful properties of contravariant channels (https://api.newton.ac.uk/website/v0/events/preprints/NI13068#page=14)
Standard super-activation for Gaussian channels requires squeezing (https://iopscience.iop.org/article/10.1088/1367-2630/15/12/123003)
Witnessing effective entanglement in a continuous variable prepare&measure setup and application to a QKD scheme using postselection (https://arxiv.org/abs/quant-ph/0603271)
Chapter 7: Single Quadrature Continuous Variable Quantum Key Distribution (https://backend.orbit.dtu.dk/ws/portalfiles/portal/127693547/Thesis.pdf#page=108)
```

## 2027-01-01 19:00:39 UTC · Coupling and metric

```text
Use a single coherent-state instrument storing both quadratures in a static pointer. In the moving packet scale the exact amplitude and its derivatives differ from a metaplectic Gaussian by O(sqrt(h)). A growing tube controls the entire conditional path on fixed macroscopic windows.
```

## 2027-01-01 19:01:30 UTC · Manuscript and verification notes

## Scales and a specified environment

Measure lengths in $L$, momenta in $mv$ and times in $L/v$ using the incident kinetic scale. Write $h=\hbar/(mvL)$, equal to $\epsilon$ up to the wavelength convention, and $U=V/(mv^2)$ in these coordinates. Fix dimension $d$, a horizon $b<\infty$, and uniform bounds on derivatives of $U$ of orders $2$ through $k+3$, $k>d/2+4$ integral. No bounds on the affine part, initial packet count, phase regularity or focal time are needed. The incident state is arbitrary normalized with finite positive kinetic scale. The instrument uses the scales, not the detailed state or potential.

At time zero implement the isometry with static pointer coordinates $q,p$,
$$
\Psi(x,q,p)=(2\pi h)^{-d/2} g_{q,p}(x)\langle g_{q,p},\psi\rangle,\quad
g_{q,p}(x)=(\pi h)^{-d/4}\exp[-|x-q|^2/(2h)+ip\cdot(x-q)/h].
$$
Fourier Plancherel in $p$ then integration in $q$ proves normalization. For a concrete unitary realization start with coordinates $(z,a,c)$, $z$ carrying the input, $a,c$ independent width-$\sqrt h$ Gaussian wave functions as in $g_{0,0}$. Change variables to $(y,q,c)=(a,z-a,c)$, Fourier transform $y$ to $p$ with phase $-p\cdot y/h$, translate $c$ to $x=c+q$, and multiply by $e^{ip\cdot(x-q)/h}$. The resulting integral is exactly the displayed state. These are ideal impulsive canonical gates (the Fourier rotation can use a quarter oscillator period in internal pulse time). A coordinate reflection, if needed, is a half oscillator rotation. Born equivariance applies to the gate sequence, or equivalently the instantaneous instrument is specified by this outgoing quantum-equilibrium law. Subsequent joint Hamiltonian acts only on $x$. In particular no residual pointer current enters the conditional guidance equation.

This intervention keeps the distribution of incoming phase-space observations. For example integrating over $q$ gives the incident momentum density convolved with a Gaussian of variance $h/2$ per component, so the outgoing mean squared momentum differs by $dh$ including packet spread. There is no assumption that the outgoing paths coincide with a particular incident branch.

## Uniform wave packet estimate

Condition on any record of nonzero weight. Write $(Q,P)$ for the classical solution starting there, translate by $Q$, remove the plane wave of momentum $P$ and classical action, and dilate by $y=(x-Q)/\sqrt h$, normalizing in $L^2(dy)$. The new amplitude $w$ starts at $\pi^{-d/4}e^{-|y|^2/2}$ and solves
$$
i w_t=(-\Delta_y/2+W)w,\qquad
W=[U(Q+\sqrt h y)-U(Q)-\sqrt h\nabla U(Q)\cdot y]/h.
$$
Let $G$ use $W_0=y^\top U''(Q)y/2$. On $[0,b]$
$$
\|w-G\|_{C^3}\le C_b\sqrt h .
$$
Here are details to ensure uniformity. The quadratic solution is a centered complex Gaussian. With $\dot M=N,\ \dot N=-U''(Q)M,\ (M,N)(0)=(I,iI)$ its quadratic phase matrix is $NM^{-1}$. Both matrices are bounded by Gronwall, $M^*N-N^*M=2iI$ bounds $M^{-1}$, and $\operatorname{Im}(NM^{-1})=(MM^*)^{-1}$. Gaussian widths have uniform upper and lower bounds. This holds even when the real classical projection has a caustic.

Apply the weighted norms $\sum_{|\alpha|+|\gamma|\le k}\|y^\alpha\partial^\gamma(\cdot)\|_2$ to the equation for the difference with source $(W-W_0)G$. Taylor's formula bounds each derivative of order $j\le k$ of the multiplier difference by $C\sqrt h(1+|y|)^{\max(3-j,0)}$. Thus the source is $O(\sqrt h)$ in these norms. In the commutator with the Laplacian a lost weight pays for a derivative. The first derivative of $W$ grows at most linearly and each higher derivative is bounded, so commuting through $W$ also closes the sum. The real potential cancels in the undifferentiated energy estimate. These estimates can first use smooth spatial cutoffs on $W$ at radius $R$ (the same growth bounds follow by the product rule), with the additional Gaussian tail source tending to zero, and pass by weak compactness and uniqueness. Gronwall and Sobolev embedding give the estimate.

## Control along paths

Write $|G|=c(t)\exp(-|B(t)y|^2/2)$ with $B$ the positive square root of the imaginary phase matrix. The linear Gaussian velocity $\operatorname{Im}\nabla G/G$ (imaginary part of the quotient) transports the ellipsoidal radius $|By|$ exactly, by the Gaussian continuity equation. The actual scaled velocity is $\operatorname{Im}(\nabla w/w)$. Put $R^2=\tfrac14\log(1/h)$. On $|By|\le R$, $|G|\ge c_b h^{1/8}$, and the quotient $w/G-1$ with three derivatives is bounded by $C h^{3/8}(1+R)^3$. The velocity difference is thus $o(1)$ uniformly. The radius changes by at most $b\sup\|B\|$ times this error up to first exit. Starting at radius at most $R-1$ guarantees the path stays inside for small $h$, away from nodes.

Write $l=\log|w|$. On this tube $\nabla l=O(1+R)$, and second and third derivatives are bounded by the quotient estimate. Consequently the dimensionless force satisfies
$$
|D|=\tfrac12\sqrt h\left|\nabla_y(\Delta l+|\nabla l|^2)\right|
\le C_b\sqrt h(1+R).
$$
The conditional initial density is $\pi^{-d/2}e^{-|y|^2}$. The excluded tail is $O(h^{1/8})$ by radial integration. Averaging over records changes no constant. The same tube bounds position and velocity errors from the recorded classical path by $O(\sqrt h(1+R))$.

The time convention is essential. A force test including the instant before any interaction cannot be uniform over arbitrary incident states. Even an incident real packet of width comparable to $h$ has typical force of order $1/h$ in these units. The existence result starts at $0^+$ and covers every fixed later time including post-caustic times.

Checked unit Jacobians, outgoing packet momentum variance, the h powers from three spatial derivatives, node exclusion and the whole-interval exit argument. For quadratic potentials the comparison Gaussian is exact.

## 2027-01-01 19:02:21 UTC · Prepublication check

```text
Checked official status at 987a5f35902a186ebd7a75dfa28627f3beb6ce21 and GitHub issues in all states including padded and unpadded PC identifiers. Status partially_resolved. Title matches:
#16947 open [Solution review] #10644 — PC-2552: Confirmed correct (negative result for fixed scalar Schrödinger environments in classes S/F)
#10644 closed [PC-2552] Solution: A post-caustic obstruction to uniform decay of the Bohmian quantum force for fixed environments
```

## 2027-01-01 18:46:57 UTC · Prior submission lookup

All-state GitHub issue inventory up to #18628. Matches in the inventory for this problem, excluding problem and review posts, were #10644. Official solution entries consulted at this stage were #10644.

## 2027-01-01 19:02:22 UTC · Scope after checks

The existence alternative for an explicitly specified scale-dependent instantaneous environmental intervention. Uniformity over incoming states and a normalized smooth class of potentials from just after the intervention through any fixed macroscopic time.

Checked unit Jacobians, outgoing packet momentum variance, the h powers from three spatial derivatives, node exclusion and the whole-interval exit argument. For quadratic potentials the comparison Gaussian is exact.
