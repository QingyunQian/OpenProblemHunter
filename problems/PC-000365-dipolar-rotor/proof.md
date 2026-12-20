# PC-365 · Finite phase loss and a thermodynamic test with dipolar charging

**Answer and scope.** At fixed droplet count, loss of array-wide coherence can be a smooth crossover even at zero temperature. At positive temperature a long narrow array can lose coherence with increasing length at every fixed overlap. A distinct equilibrium order boundary is possible under other, explicit conditions. We prove it for a two-dimensional square array at zero temperature, integer mean occupancy, fixed spacing and transverse confinement, with stable droplet positions, repulsive dipolar number coupling and nearest-neighbor tunnelling. The proof keeps the entire inverse-cube charging tail. It separates an exponentially incoherent regime from one with a positive condensate fraction in the phase variables. The bounds are sufficient conditions, and do not locate the critical scattering length of a particular trap.

## 1. From droplets to the variables being measured

Take well formed droplets of large mean occupation $N_0$, each with one slow phase $\phi_i$ and integer number deviation $n_i=-i\partial_{\phi_i}$. The shift $e^{i\phi_i}$ raises the occupation by one. Use fixed total deviation zero. During an overlap scan assume a stable array, no change of droplet count, and higher shape modes separable from the number and phase dynamics. The energy to quadratic order in number deviations and first order in tunnelling is

$$
H=\tfrac12 n^T C n-J\sum_{\langle ij\rangle}\cos(\phi_i-\phi_j),
\qquad C=UI+D,\quad D_{ii}=0 .
$$

Indeed the diagonal curvature is the derivative of droplet chemical potential with respect to population. Expanding an inter-droplet energy $D_{ij}N_iN_j$ gives its off-diagonal curvature. Equal linear terms drop at fixed number, or are compensated by site potentials in a finite trap. With dipoles normal to the array, well separated droplets give $D_{ij}=d_0/|i-j|^3$ in lattice units, $d_0$ the dipolar coefficient divided by spacing cubed. Projecting a hopping $-t(a_i^\dagger a_j+\mathrm{h.c.})$ at large filling gives $J=2tN_0$. Reduced overlap can strongly reduce $J$ while the diagonal and dipolar charging terms remain finite. In a soft array, a stable quadratic displacement energy with matrix $K$ and number-displacement coupling $n^T B u$ instead gives $C_{\rm relaxed}=C-BK^{-1}B^T$ on static relaxation, with translation zero modes removed. This distinction matters when using measured curvatures. It is not an adiabatic elimination of gapless modes in general.

We give exact statements for the compact quantum rotor model, with $C>0$. This is a low-energy approximation to the gas. It treats number and phase fluctuations as conjugate, and requires fluctuations small compared to $N_0$ and all relevant energies below internal droplet scales. An equilibrium winding or phase order statement does not follow from a single classical field. The order diagnostic is

$$
G_{ij}=\langle e^{i(\phi_i-\phi_j)}\rangle,\qquad
m^2_\Lambda=|\Lambda|^{-2}\sum_{ij}G_{ij}.
$$

To leading order $G_{ij}$ is the normalized one-body coherence between droplets. $m^2_\Lambda$ is a normalized coherent peak weight including the self background $1/|\Lambda|$. In a homogeneous system it measures occupancy of the uniform mode. Absolute phases need not be selected.

## 2. Finite arrays and an elongated thermodynamic limit

The finite rotor Hamiltonian is uniformly elliptic on a compact torus with bounded potential, so the ground state is unique by positivity of the heat kernel. It is invariant under a common phase rotation and hence has total deviation zero. Bounded analytic variation of $J$ makes the isolated ground projection analytic at every finite $J$, including zero. The canonical positive-temperature trace is also analytic on the real axis. At $J=0$ the ground state is the number vector zero. For a single edge the energy cost of one oriented transfer is $\Delta_{ij}=U-D_{ij}$. Perturbation about the zero vector gives

$$
G_{ij}=J/\Delta_{ij}+O(J^2),\qquad
\langle n_i^2\rangle=\tfrac12\sum_{j\sim i}(J/\Delta_{ij})^2+O(J^3).
$$

The first formula is for neighbors. A separated coherence first occurs at order at least the graph distance. The hopping expansion has nonnegative coefficients before normalization in the number basis. For $J>0$ on a connected graph each coherence is positive. Strong number localization can therefore make the coherence across the whole array practically invisible while neighboring droplets still visibly interfere.

For an open chain of arbitrary length at $T>0$, in energy units, set $x=J/T$ and $a=\operatorname{arsinh}(1/x)$. At distance $r$,

$$
|G_{ij}|\le \exp[-r\{a-x(\cosh a-1)\}].
\tag{1}
$$

One derivation uses a number-basis similarity transformation by $\exp(\sum_l h_l n_l)$ with real $h$ changing by $a$ per link between the endpoints and constant outside. Choose the slope so the observable picks up $e^{-ar}$. The charging term is unchanged. The Hermitian change to the hopping Hamiltonian has norm at most $Jr(\cosh a-1)$ since the remaining term is anti-Hermitian. For finite number cutoff the trace norm of the transformed exponential is at most the trace of the exponential of its Hermitian exponent. Indeed split the exponent by a product formula and apply Schatten Hölder to the Hermitian factors interleaved with unitaries. Eigenvalue comparison bounds the latter trace by the original partition function times $e^{xr(\cosh a-1)}$. All operations preserve total number. Remove the cutoff by quadratic confinement and bounded hopping. Optimizing gives (1), whose exponent per link is strictly positive since $\cosh a-1<a\sinh a$. Thus at fixed temperature, spacing, filling and transverse confinement even a very coherent finite chain need not exhibit a finite-overlap transition to true long-range order. At large $x$ the upper length scale grows as $2x$. Fixed finite width only multiplies the bond cost by that width. This statement concerns true long-range phase coherence, without excluding other kinds of transitions.

## 3. Small overlap at zero temperature, with number interactions

Let the maximum degree be $z$ and suppose $\|D\|\le d<U/2$ uniformly. Define

$$
c_0=U-d-\frac{d^2}{U-d}>0,\qquad \theta=\frac{2zJ}{c_0}.
$$

We obtain a volume-uniform bound for distinct sites at distance $r$,

$$
0\le G_{ij}\le \frac{\theta^r}{1-\theta}\qquad (\theta<1).
\tag{2}
$$

The proof takes care of interactions between a transferred charge and the fluctuating background. Dropping those interactions without an estimate would leave a volume-dependent error.

Use the vacuum-to-vacuum imaginary-time amplitude on $[-s,s]$, where vacuum denotes the all-zero number vector. Insert the desired shift pair at time zero and divide by the amplitude without insertion. Send $s$ to infinity at the end. The positive hopping expansion consists of piecewise constant integer currents $n(t)$ with weight
$(J/2)^k\exp[-\tfrac12\int n^TCn\,dt]$
and ordered integration over $k$ single-unit oriented bond hops. There is positive ground overlap with the vacuum by the positive ground wave function in angle space.

Draw a directed vertical strand per unit of $|n_l(t)|$, upwards for positive charge and downwards for negative. Draw the hops as directed horizontal edges. The insertion supplies one source and one sink. At ordinary vertices the flow is conserved. Select one directed source-to-sink path by any deterministic rule, erasing cycles if necessary. After removal the background $m$ is a valid vacuum history without insertion. The vertical path current $p=n-m$ and the remaining vertical current have the same sign wherever both are nonzero. In particular $p^T m\ge0$ and $\int\|p\|^2dt$ is at least the total vertical length $\ell$ of the path. The path has $k'\ge r$ hops. The original history is recovered from the background and the ordered spatial path with its hop times listed in path order. No pairing of indistinguishable strands is counted in the original expansion. Except for null time ties, the times determine the merged chronological order uniquely.

Relative to the background, the charging weight is bounded above by

$$
\exp\left[-\tfrac{U-d}{2}\int\|p\|^2dt-\int (Dp)^T m\,dt\right].
$$

Here the diagonal cross term was dropped **before** extending the sum to unrestricted backgrounds. At fixed path the background average of the last exponential is at most

$$
\exp\left[\tfrac12\int (Dp)^T C^{-1}(Dp)\,dt\right].
$$

To verify this, add the real time-dependent linear number term $(Dp)^T n$ to the background Hamiltonian and complete the square. On each constant time slice the shifted kinetic heat kernel in angle space is a sum over winding images of the ordinary Gaussian kernel multiplied by phases of modulus one, by Fourier inversion of the shifted Gaussian. Its absolute kernel is dominated by the unshifted heat kernel. Multiplication by the positive potential exponential, a product formula, concatenation in time and the constant vacuum wave functions preserve domination. The completion-of-square scalar gives the displayed bound. This argument uses unrestricted rotor charges, with the vacuum endpoints enforcing the conserved total.

The net factor is at most $e^{-c_0\ell/2}$. For $k'$ path hops there are at most $z^{k'}$ spatial walks. Starting at time zero integrate each next hop time over the whole real line with the weight $e^{-c_0|t'-t|/2}$, discarding the last return factor to time zero. This costs at most $(4/c_0)^{k'}$. The directed time segments, including possible reversals at hops, are determined by the times. Multiplying by $(J/2)^{k'}$ and summing proves (2). For the two-dimensional square geometry this implies $m^2_\Lambda\to0$ since the number of sites at distance $r$ is at most linear in $r$.


## 4. Ordered regime retaining the dipolar tail

Consider even square tori of side $L$ at fixed spacing and fixed areal density $N_0$ per cell in lattice units. Use $D$ given off site by the periodization of $d_0/|x|^3$, $d_0>0$. Keep $C_{ii}=U$. One may use the uniform bound $d=d_0\sum_{x\in\mathbb Z^2\setminus0}|x|^{-3}$ by row sums. At zero temperature

$$
m^2_\Lambda\ge 1-\sqrt{\frac{U+d}{2J}}\ I_L,\qquad
I_L=\frac1{L^2}\sum_{k\ne0}
\frac1{\sqrt{4\sin^2(k_1/2)+4\sin^2(k_2/2)}}\le1.
\tag{3}
$$

The momenta are $2\pi l/L$. For the last bound use representatives with $|l_i|\le L/2$. The square root in the denominator is at least $4\|l\|_\infty/L$, and at most $8r$ modes have $\|l\|_\infty=r$. In particular $J>(U+d)/2$ suffices. Here is a derivation including the sign of the density interaction, extending the usual [rotor reflection argument](https://arxiv.org/abs/1507.03079).

**Cross-plane positivity.** Across a bond reflection the kernel of $D$ from the left to the reflected right is positive semidefinite. For normal separation $x>0$ and transverse displacement $y$ use

$$
(x^2+y^2)^{-3/2}=
\frac1\pi\int_{\mathbb R}e^{iky}\int_{|k|}^{\infty}
e^{-\lambda x}\sqrt{\lambda^2-k^2}\,d\lambda\,dk .
$$

Integrating first in $k$ gives $\lambda J_1(\lambda y)/y$ under the Laplace integral, with the limit at zero. The formula follows by differentiating the Laplace transform of $J_0$. Periodizing in $y$ replaces the transverse integral by its discrete Fourier series. For two left points at distances $s,t$ from the reflection plane the normal image sum is

$$
\frac{e^{-\lambda(s+t)}+e^{-\lambda(L-s-t)}}{1-e^{-\lambda L}}.
$$

Both terms are positive multiples of outer products. The integrable endpoint at $\lambda=0$ in the zero transverse mode is understood by the limit with its weight. This gives positivity at both seams. Complex conjugation in the angle representation fixes $S_i=(\cos\phi_i,\sin\phi_i)$ and reverses $n_i$. The positive cross charging interaction thus has the required **negative** sign when written as products of left operators with their conjugate reflections.

**Domination.** For real two-component shifts $h_i$, deform each bond by adding
$-J(S_i-S_j)\cdot(h_i-h_j)+\frac J2|h_i-h_j|^2$.
The ground energy of $H(h)$ is minimized at zero. For clarity, first truncate each local Fourier basis symmetrically and use the full finite-temperature trace over charges. The cross hopping becomes $-J(S_i-h_i)\cdot(S_j-h_j)$ up to single-side terms $-JS_i\cdot h_i+J|h_i|^2/2$ per incident bond. Factor the positive cross charging matrix above into real outer products. The entire cross part then has form $-\sum_a A_a(h_L)\otimes\overline{A_a(h_R)}$ after reflection, with matched indices. The thermal expansion in cross terms has products of two half-traces at the same ordered times, one conjugated. Cauchy-Schwarz in these indices and times yields

$$
Z(h)^2\le Z(h_L,\mathrm{ref}\ h_L)\ Z(\mathrm{ref}\ h_R,h_R).
$$

A maximum exists modulo constant shifts by quadratic coercivity. Among maximizers choose one with the fewest unequal neighboring pairs. Reflecting through any unequal bond gives two maximizers whose total unequal count is strictly less than twice the original count. Internal inequalities are duplicated and all seam inequalities removed. This is impossible. Thus $Z(h)\le Z(0)$. Take zero temperature and remove the Fourier cutoff by the variational principle on the Fourier core. The untruncated ground state at zero shift is the neutral state already identified.

**Infrared estimate.** Let $f$ be a real normalized nonconstant eigenmode of the graph Laplacian with eigenvalue $\lambda>0$. For one component $\alpha$ set $F=\sum_i f_i S_i^\alpha$ and $h_i=b f_i e_\alpha$. The deformation is $-J\lambda b F+J\lambda b^2/2$. Ground-state second-order perturbation at the minimum gives, with excitation energies $\omega_\nu>0$,

$$
\sum_{\nu>0}\frac{|\langle\nu|F|0\rangle|^2}{\omega_\nu}
\le\frac1{2J\lambda}.
$$

On the other hand the energy-weighted sum is $\tfrac12\langle[F,[H,F]]\rangle=\tfrac12\langle(\nabla F)^T C(\nabla F)\rangle\le(U+d)/4$ by rotation invariance. Since $\langle F\rangle=0$, Cauchy-Schwarz bounds its second moment by the geometric mean. Sum over the two components and an orthonormal real mode basis. Parseval gives total weight $L^2$ and the constant mode contributes $L^2m^2_\Lambda$. Subtraction proves (3).

For example choose $d/U\le1/4$ and $z=4$. Then $J/U<1/12$ implies exponential decay by (2), while $J/U>5/8$ ensures true phase order by (3). Thus at least one thermodynamic boundary of the ordered regime lies between these sufficient regimes on an overlap scan at fixed charging matrix. A precise convention is the infimum of $J$ with positive $\liminf_L m_\Lambda^2$. The bounds neither require monotonicity nor establish a single critical point, its order or its universality class. They exhibit a transition in the long-range coherence diagnostic on a stable droplet branch. Both scales can be below shape excitations when the charging curvature is small enough.



## 5. Finite tests and an experimental discrimination

[The calculation](verify.py) uses open chains, $U=1$, $D_{ij}=0.08/|i-j|^3$, total deviation zero, and hard number truncation $|n_i|\le M$ only for numerics. The following values use $M=5$ for four sites and $M=4$ for six. Variance is the mean across the six sites.

|$J/U$|four-site ends|six-site ends|six-site neighbor mean|six-site number variance|
|---:|---:|---:|---:|---:|
|.05|.000364|.00000311|.05428|.00246|
|.10|.002846|.00009597|.10813|.00976|
|.25|.03803|.007267|.26284|.05833|
|.50|.18526|.09972|.47210|.19585|
|1|.43806|.35879|.66603|.43662|
|2|.61069|.54451|.77247|.70051|

At six sites through $J/U=.5$, raising $M$ from three to four changes the end coherence by at most $1.4\times10^{-6}$. At $J/U=2$ the change is about $0.00060$. These are convergence checks, not certified error bars. At $J/U=.25$ in the four-site model with $M=4$, increasing $T/U$ from $.025$ to $.5$ lowers end coherence from $.03803$ to $.00786$. The [output](check_output.txt) also checks (1), evaluates finite-size infrared sums and tests a finite-image approximation to the reflection kernel. No critical coupling is inferred from these small systems.

A useful scan measures $G$ both on neighboring peaks and across increasing distances, the local population noise and the charging matrix, holding filling and transverse confinement fixed. One can extract $J$ independently from weak-link dynamics. The small-$J$ relations in Section 2 then give a joint number and coherence test rather than a threshold chosen from visibility alone. Walls of a finite trap, nonuniform couplings, atom loss and slow rephasing can all shift a visibility threshold. A scan that also changes droplet number, crosses a mechanical instability or strongly mixes displacement modes need not follow this phase-only path. The droplet branch and compressibility must be checked before applying the two-dimensional criterion. A square array with a fixed geometry may require positional stabilization. The proof does not require that a freely relaxing crystal select square order.

[The original review](https://arxiv.org/abs/2007.06391) and [the later review](https://arxiv.org/abs/2405.09537) discuss the droplet problem. [Quench measurements](https://arxiv.org/abs/1912.10892) already used a Josephson-array description. [Microscopic Monte Carlo](https://arxiv.org/abs/2310.10222) and [the density-functional comparison](https://arxiv.org/abs/2311.04597) address finite systems. [Earlier angle-rotation bounds](https://arxiv.org/abs/math-ph/9905004) and [rotor infrared bounds](https://arxiv.org/abs/1507.03079) are relevant precedents. Our criterion uses one charging matrix in the open-current and reflection arguments. It supplies disjoint, explicit equilibrium regimes with long-range density forces and a separate finite-array crossover test.

