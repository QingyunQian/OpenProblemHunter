# A commuting collapse record from a three-dimensional Ramsey density microscope

## What is being realized

I give an existence answer for a physical **measurement environment** in the quantized-record sense. The model applies to one species of spinless target atoms of mass $m$. An apparatus that measures their number density measures their mass density divided by $m$. There is no assumption about an unknown gravitational field, no universal rate for matter in empty space and no claim that unitary dynamics selects exactly one history. Those stronger claims do not follow from a commuting record.

Specify independently a density sensor. A distinguishable probe of mass $M$ in the ground state of an isotropic harmonic trap of angular frequency $\Omega$ has probability density
$$
 g_a(x)=(\pi a^2)^{-3/2}\exp(-|x|^2/a^2),\qquad a=\sqrt{\hbar/(M\Omega)}.
$$
Its two Ramsey levels have elastic scattering lengths $b_\pm$ against the target. The low-energy contact couplings are $g_\pm=2\pi\hbar^2 b_\pm/\mu$, $\mu=mM/(m+M)$. A probe at $x$ interrogates the sample for effective pulse time $\tau$. In the frozen orbital and impulsive target approximation the interaction unitary, apart from the known common light or collisional shift, is
$$
 U_x=\exp(-i\kappa Z A_x),\quad
 \kappa=\pi\hbar\tau(b_+-b_-)/\mu,\qquad
 A_x=\sum_j g_a(x-\hat q_j).
$$
This follows by projecting the two contact interactions on the same sensor orbital. Take opposite scattering lengths, or cancel the known common shift for the realized interrogation pattern. Random common shifts left uncorrected would give another noise term. Assume negligible probe excitations, inelastic channels and interprobe interactions. The pulse is slow on the probe orbital scale and fast on the resolved target scale. The scaling limit below is of this projected instrument, not of arbitrarily dense interacting probe matter. A fixed sensor scan density $\nu$ counts probes per volume per time. All parameters can be calibrated by trap spectroscopy, elastic scattering and a record of the interrogation sequence independently of any localization experiment.

## Finite instrument and fields

Initialize each probe in $|+X\rangle$ and store its $Y$ quadrature. Up to a record phase the two Kraus operators are
$$
 K_y=2^{-1/2}(\cos(\kappa A_x)+y\sin(\kappa A_x)),\quad y=\pm1.
$$
They sum in squared norm to identity. For a history the probability is the squared norm of the ordered product including the target free steps. This follows even when no probe is read until the end. Each outgoing $Y$ acts on a fresh register and never couples again. All records therefore commute; in input coordinates they are conjugates by the same total unitary. Earlier records commute with later target observables. Storing this quadrature rather than the conjugate one is material: reading $Z$ would instead give random phases without the same conditional localization.

Here are the white field and its conjugate explicitly. Sum the incoming $Y$ and $Z$ over a spacetime bin and divide each sum by $\sqrt{\nu}$. In a uniform dense scan their variances tend to the bin four-volume and their commutator to $2i$ times that volume in product-state moments, since $[Y,Z]=2iX$ and the initial $X$ is one. Disjoint bins are independent. For one test function $h$, the characteristic function of the $Y$ sum is $\prod_l\cos(h_l/\sqrt{\nu})\to\exp(-\int h^2/2)$. For ordered mixed moments the same Gaussian limit follows by expanding the sums: singleton indices vanish, blocks of three or more are lower order, and equal pairs retain their ordered two-point functions. Thus the input record is a commuting quadrature field with conjugate generator supplied by the same sensors. The spatially indexed output is its interacting transform. The noise densities are distributions, so these statements are for smeared fields.

## Conditional law without an assumed noise measure for the outcomes

Use independent fair signs as a *reference* probability measure. Let $dY$ denote their scaled spacetime increments. For fixed volume bins take $\nu\to\infty$, $\kappa\to0$, $\nu\kappa^2=\Gamma$ fixed, with sign of the readout chosen for $\kappa>0$. Expanding $\sqrt2 K_y$ gives $1+y\kappa A_x-\kappa^2 A_x^2/2+O(\kappa^3)$. On a bounded region with bounded particle number the generator remainder per time is $O(\nu|\kappa|^3)$. First fixing a spatial mesh, the conditional first and second increments therefore yield the linear Itô equation
$$
 d\tilde\psi=\left[-iHdt/\hbar+\sqrt\Gamma\int A_x\,dY(x,t)
                   -\tfrac\Gamma2\int A_x^2\,dx\,dt\right]\tilde\psi .
$$
One can take finite target energy truncation first. Products of the bounded finite-dimensional updates converge by the martingale diffusion limit (vanishing maximum jumps on bounded sets, the displayed conditional covariances and a linear Lipschitz limiting equation). Refine the spatial quadrature after this limit. The Gaussian kernels are square integrable and $\int A_x^2dx\le N^2\|g_a\|_2^2$ for $N$ particles. Finite boxes should include the tails of the sensor profiles.

The physical path density up to time $t$ relative to this white reference is precisely $\|\tilde\psi_t\|^2$, as already seen before taking the limit. It is a mean-one martingale by Itô cancellation and bounded quadratic variation of the stochastic logarithm on finite intervals. Normalization with
$dW=dY-2\sqrt\Gamma\langle A_x\rangle_t\,dx\,dt$
gives
$$
 d\psi=\left[-iHdt/\hbar+
 \sqrt\Gamma\int (A_x-\langle A_x\rangle)dW
 -\tfrac\Gamma2\int (A_x-\langle A_x\rangle)^2 dx\,dt\right]\psi .
$$
This is the normalized CSL record law. The innovation is white under the physical measure. The observed field itself has the signal drift. Tracing records gives $-\Gamma\int[A_x,[A_x,\rho]]dx/2$ in addition to Hamiltonian evolution.

## Rate and resolution

The overlap of two translated kernels is $(2\pi)^{-3/2}a^{-3}\exp[-d^2/(4a^2)]$. Therefore the one-atom off-diagonal decay rate at separation $d$ is
$$
 \lambda_m(1-e^{-d^2/(4r_C^2)}),\qquad
 \boxed{r_C=\sqrt{\hbar/(M\Omega)},\quad
 \lambda_m=\frac{\nu}{(2\pi)^{3/2}r_C^3}
 \left[\frac{\pi\hbar\tau(b_+-b_-)}{\mu}\right]^2}.
$$
For the convention with mass density divided by a reference mass $m_0$, $\lambda_0=\lambda_m(m_0/m)^2$. Two rigid branches give the rate $\Gamma\int(A_x^{(1)}-A_x^{(2)})^2dx/2$, hence quadratic amplification for a compact cloud. In the frozen-branch limit individual weights update by Bayes' rule for distinct constant Gaussian drifts. Under either branch the log likelihood against any other with distinct profile has negative linear drift for the wrong hypothesis and fluctuations of order square-root time. Thus the posterior selects a distinguishable profile almost surely with its initial Born weight. Equal profiles remain unresolved.

The microscopic quantities fix a rate and length for this environment. A mixture of species would need the differential scattering strengths per unit mass to agree, which generic atoms do not guarantee. Nor does the apparatus predict intrinsic spontaneous localization with the probes absent. For the distinction between a quantized dilation and an additional outcome postulate see the works linked in the README.
