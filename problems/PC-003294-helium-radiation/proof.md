# Spontaneous emission of correlated helium with a stochastic Maxwell source and retarded feedback

Qingyun Qian and Huai-Ming Yu

## Result

For [PC-3294](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3294) we use a two-electron variational electronic structure calculation and a secular, electric-dipole, positive-frequency Maxwell envelope model. We initialize the **pure** helium $2\,{}^1P$ state with $M=0$, no incident field and exactly zero transition coherence. We supply the missing polarization variance by random-phase transition sources. The emitted field is propagated with its complex phase and acts back on the electronic excitation. No measured lifetime, fitted dipole or pretabulated atomic wavefunction enters the propagation.

The free-space total population rate is $1.80090\times10^9$ s$^{-1}$. After 8 ns, 21.19898 eV has left the atom. A small branch populates the metastable $2\,{}^1S$ state, so one should **not** equate the energy radiated on this time scale to the excitation above the absolute ground state. A delayed return test shows re-excitation with the full energy ledger closed.

![Helium radiation and feedback](radiation.png)

We build on the missing-fluctuation observation and the idea of adding radiative relaxation in [Ehrenfest+R](https://arxiv.org/abs/1806.04662). For context see [Maxwell–DFTB](https://arxiv.org/abs/2509.10111), [MaxwellLink](https://arxiv.org/abs/2512.06173) and [self-consistent cavity relaxation](https://arxiv.org/abs/2610.38992). Here the emitter is a correlated stationary-state expansion with evolving populations and a stochastic polarization correction. We exploit the single initially occupied upper level. This allows an outgoing-mode Maxwell solver with explicit energy-conserving returns, without an optical-frequency time grid. The observable scope is populations and radiated energy, as requested. A classical field ensemble does not reproduce photon antibunching.

## 1. Electronic calculation

Use nonrelativistic atomic units and an infinite-mass nucleus at the origin. Write $r=|\mathbf r_1|,\ s=|\mathbf r_2|,\ u=|\mathbf r_1-\mathbf r_2|$ and $z_i$ for Cartesian coordinates. The Hamiltonian is
$$
 H=-\tfrac12(\nabla_1^2+\nabla_2^2)-2/r-2/s+1/u .
$$
The last term is retained throughout. The spin singlet requires symmetric spatial functions. With $F=r^i s^j u^k e^{-ar-bs}$ choose $(1+P_{12})F$ for S and $(1+P_{12})z_1F$ for the real $P_z$ component, where $P_{12}$ exchanges electron coordinates. Use nonnegative indices of total degree at most $m$, and both exponent pairs $(1.75,1.75)$ and $(0.55,2)$. Remove exchange duplicates in the equal-exponent S block. These are explicitly correlated Hylleraas-type functions. For background on related precision calculations see [NIST on helium oscillator strengths](https://www.nist.gov/publications/exponentially-correlated-hylleraas-configuration-interaction-studies-atomic-systems-iii). The matrices here are built from the Hamiltonian.

The orientation-averaged volume element is $8\pi^2 r s u\,dr\,ds\,du$ on the triangle domain. The three nonnegative perimetric coordinates give $r=y+z,\ s=x+z,\ u=x+y$ with Jacobian 2. For products with summed exponents $a,b$, integration of a monomial with powers $i,j,k$ reduces, after dropping a common $16\pi^2$, to the coefficient of $X^{i+1}Y^{j+1}Z^{k+1}$ in
$$
 \frac{(i+1)!(j+1)!(k+1)!}
 {(b-Y-Z)(a-X-Z)(a+b-X-Y)} .
$$
This follows by adding the linear generating exponent $Xr+Ys+Zu$ and integrating three elementary decaying exponentials. The angular factors are $\langle z_1^2\rangle=r^2/3,\ \langle z_2^2\rangle=s^2/3,\ \langle z_1 z_2\rangle=(r^2+s^2-u^2)/6$.

For reproducibility, the scalar Laplacian applied in [atom.py](atom.py) is
$$
 F_{rr}+F_{ss}+2F_{uu}+2F_r/r+2F_s/s+4F_u/u+
 \frac{r^2-s^2+u^2}{ru}F_{ru}+
 \frac{s^2-r^2+u^2}{su}F_{su}.
$$
Multiplying by $z_1$ adds the product-rule term $2[z_1 F_r/r+(z_1-z_2)F_u/u]$ in addition to $z_1$ times the displayed Laplacian. We normalize basis columns, remove overlap eigenvalues at or below $10^{-11}$ of the largest, and diagonalize in the remaining orthonormal space. The lowest two singlet S eigenvectors and first singlet P eigenvector define our electronic projection. The dipole is obtained from $z_1+z_2$. The velocity check uses the independently evaluated operator $-(\partial_{z_1}+\partial_{z_2})$ divided by the transition energy from the S ket to the P bra, by the commutator with $H$.

| $m$ | Retained S, P | $E(1S)$ | $E(2S)$ | $E(2P)$ | $\lvert d_{1S}\rvert$ | $\lvert d_{2S}\rvert$ |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 17,20 | −2.90349962 | −2.14594338 | −2.12383453 | 0.4205981 | 2.9168929 |
| 4 | 57,69 | −2.90371189 | −2.14597285 | −2.12384302 | 0.4207878 | 2.9163290 |
| 5 | 83,106 | −2.90371966 | −2.14597360 | −2.12384307 | 0.4207829 | 2.9163094 |
| 6 | 114,147 | −2.90372242 | −2.14597386 | −2.12384308 | 0.4207811 | 2.9163082 |

At $m=6$ the length and velocity dipoles differ relatively by $2.14\times10^{-7}$ and $4.70\times10^{-5}$. These are consistency checks, not rigorous basis error bars. The two energies released in an E1 transition are $21.22160$ and $0.602209$ eV. We neglect finite-mass, relativistic, spin-changing and multiphoton corrections. The lower states have no mutual E1 transition. [Electronic output](atom.txt).

## 2. A stochastic polarization correction

Let $\ell$ run over the two lower levels, $S_\ell=|\ell\rangle\langle e|$ and $p=\rho_{ee}$. The positive-frequency dipole has contributions $\mathbf d_\ell S_\ell$. Single-trajectory expectation-value dynamics has no optical source for the given initial state, since $\langle S_\ell\rangle=0$. But $\langle S_\ell^\dagger S_j\rangle=p\delta_{\ell j}$. In particular a randomization of the phase of a zero expectation value would do nothing.

Our semiclassical closure replaces each lowering source in Maxwell's equation by $\xi_\ell b(t)$, with $b(0)=\sqrt{p(0)}$ and independent uniform fourth roots of unity $\xi_\ell$. The variable $b$ is an auxiliary radiating amplitude. Its squared modulus is the upper **population**. The electronic density is diagonal at initialization in every member. It remains diagonal in the population model, with the lower populations advanced by net line-resolved energy transfer. The transition current is the time derivative of the sampled dipole, with its carrier restored. There is no electronic superposition with a lower state inserted at $t=0$. The closure enforces zero mean source and the normally ordered equal-time covariance above for all times in the frequency-preserving return experiment, since $b$ is phase independent. It does not impose the rate of population decay independently of Maxwell propagation.

### Outgoing waves and reciprocal back action

Use SI here, $\omega_\ell=(E_e-E_\ell)/\hbar$, $k_\ell=\omega_\ell/c$. A physical field is the positive-frequency complex wave plus its conjugate. At retarded time the source-generated field is
$$
 \mathbf E_\ell^{(+)}(r,\mathbf n,t)=
 \frac{k_\ell^2}{4\pi\epsilon_0 r}
 (I-\mathbf n\mathbf n^T)\mathbf d_\ell
 \xi_\ell b(t-r/c)e^{-i\omega_\ell(t-r/c)} .
$$
This is the outgoing transverse Maxwell dipole solution to leading order in bandwidth over carrier frequency. The corresponding magnetic field is $\mathbf n\times\mathbf E/c$. Define the real positive coupling $J_\ell$ from the outward Poynting flux with unit envelope,
$$
 J_\ell^2=\frac{2\epsilon_0 c}{\hbar\omega_\ell}
 \int r^2|\mathbf E_\ell^{(+)}|^2\,d\Omega\Big|_{|b|=1}.
$$
[verify.py](verify.py) evaluates the angular integral with 16 Gauss–Legendre nodes. One normalized complex dipole wave per color is sufficient since orientation and far-field shape are fixed. Port intensities in this normalization are power divided by $\hbar\omega_\ell$.

Write $C_\ell=\xi_\ell J_\ell$. Incoming and outgoing port waves satisfy $v=u+C b$. In the absence of an imposed incident field $u$ consists only of returns. The reciprocal back action on the auxiliary transition amplitude is
$$
 \dot b=-\tfrac12 C^\dagger(u+v)=-\tfrac12 C^\dagger C b-C^\dagger u,\qquad
 \dot p_\ell=|v_\ell|^2-|u_\ell|^2 .\tag{1}
$$
To obtain it, require that the matter action $|b|^2$ lose the net outward flux in action units for **each** complex driving amplitude $u$. The interference term $2\Re(b^* C^\dagger u)$ fixes the reciprocal coefficient for a linear envelope. The source-only term fixes the real diagonal reaction. An imaginary self term is a frequency shift, absorbed in the carrier convention. Independently the regular imaginary Maxwell self field at the source is $i k_\ell^3\mathbf d_\ell\xi_\ell b/(6\pi\epsilon_0)$. Indeed the transverse part of the retarded Green tensor has on-shell imaginary part
$$
 \frac{\pi}{(2\pi)^3}\int (I-\hat q\hat q^T)\delta(q^2-k_\ell^2)d^3q
 =\frac{k_\ell}{6\pi}I .
$$
Multiplication by $k_\ell^2/\epsilon_0$ gives the stated field. Projection with $i\xi_\ell^*\mathbf d_\ell^*/\hbar$ yields the same self coefficient as (1). We use this local-field expression for the diagonal dynamics and the separate angular integral for outgoing waves. We discard the reactive frequency shift and never integrate the longitudinal singular self-field as a second Coulomb interaction.

This is a restricted semiclassical model for one upper state, with orthogonal, frequency-resolved decay channels, no external drive and passive returns. It exploits the same linear single-excitation structure that permits a quantum wave-amplitude treatment in the rotating-wave limit. Its propagated light variables are classical fields with a stochastic source correction. The correction is essential. A diagonal electronic density alone under the ordinary mean-field current would radiate zero. We do not identify the sampled current with the expectation value in a single physical electron state.

## 3. Energy recovery, including feedback

For a passive color-preserving return choose $u_\ell(t)=r_\ell v_\ell(t-\tau)$ with $v(t<0)=0$, $|r_\ell|\le1$. The complex reflection includes carrier phase and can be independently tuned at each line in this idealized model. The return can be implemented by a delay line in each dipole port. With zero return one recovers open free space, with the reference observation surface placed one flight time away. Define the field in flight and the escaped radiation in units of each line's energy,
$$
 B_\ell(t)=\int_{t-\tau}^t |v_\ell(s)|^2 ds,\qquad
 L_\ell(t)=(1-|r_\ell|^2)\int_0^t|v_\ell(s-\tau)|^2 ds .
$$
Then $p_\ell(t)-p_\ell(0)=B_\ell(t)+L_\ell(t)\ge0$ by (1). Also $\dot p+\sum_\ell\dot p_\ell=0$. Therefore the diagonal many-electron state stays positive with unit trace. In particular the following is the **energy** relation, including the remaining bound electronic excitation,
$$
 E_e p(t)+\sum_\ell E_\ell p_\ell(t)
 +\sum_\ell\hbar\omega_\ell[B_\ell(t)+L_\ell(t)]
 =E_e p(0)+\sum_\ell E_\ell p_\ell(0).
$$
The passive feedback model has no external energy input. No line energy is counted again on a round trip.

With step $h$ dividing the delay, retrieve $u_j$ from the queue and solve
$$
 b_{1/2}=\frac{b_j-(h/2)C^\dagger u_j}{1+h C^\dagger C/4},\qquad
 b_{j+1}=2b_{1/2}-b_j,\qquad v_j=u_j+C b_{1/2}.
$$
The identity $|b_{j+1}|^2-|b_j|^2=2\Re[b_{1/2}^*(b_{j+1}-b_j)]$ gives **exact discrete balance** with line increments $h(|v_{j,\ell}|^2-|u_{j,\ell}|^2)$. The code also verifies the queue norm against the integrated difference of arriving and departing powers. For the chosen return the random phases can be factored out exactly. [ensemble.py](ensemble.py) retains all 16 phase combinations, checks zero mean field and zero inter-line covariance and recovers the phase-eliminated populations throughout with maximum difference below $3\times10^{-16}$ in the recorded run.

## 4. Quantum comparison and strong initial excitation

In free space $u=0$ and (1) gives $p(t)=p(0)\exp(-\sum J_\ell^2 t)$. Integrating the transverse pattern gives $\int\sin^2\theta\,d\Omega=8\pi/3$. Hence $J_\ell^2=\omega_\ell^3 |d_\ell|^2/(3\pi\epsilon_0\hbar c^3)$. Independently, the quantum vacuum coupling squared to a plane wave in volume $V$ is $\omega|\mathbf d_\ell\cdot\boldsymbol\epsilon|^2/(2\hbar\epsilon_0 V)$ in frequency units. Fermi's golden rule multiplies it by $2\pi$ and integrates against $Vd^3 k/(2\pi)^3$ with $\delta(ck-\omega_\ell)$, summing the two transverse polarizations. This yields the same coefficient. In atomic units the benchmark in [atom.py](atom.py) is $(4/3)\alpha^3\Delta E_\ell^3 |d_\ell|^2/t_{\rm au}$. This comparison tests the normalization of the polarization correction and of the Maxwell flux. The agreement at leading order follows analytically from the closure, so the numerical agreement should not be read as an independent high-precision test of QED.

| Lower state | Maxwell power at unit source (W) | Rate from electronic calculation (s$^{-1}$) |
|---|---:|---:|
| $1\,{}^1S$ | 6.116497e-9 | 1.798930e9 |
| $2\,{}^1S$ | 1.905173e-13 | 1.974588e6 |

As an external check the [NIST neutral helium table](https://physics.nist.gov/PhysRefData/Handbook/Tables/heliumtable3.htm) gives $17.989\times10^8$ s$^{-1}$ for the 584.33436 Å resonance line. Our main branch is within $2\times10^{-5}$ relatively of that tabulated value. The comparison uses the $M=0$ oriented upper state and integration over all directions, equal by rotation to the individual rates of the other magnetic components. There is no factor of three to add.

The sum of the rates divided by the smaller optical frequency is about $1.97\times10^{-6}$. The E1, secular and envelope approximations target this weak-coupling hierarchy. Initial electronic excitation can nevertheless be **one**. With a fixed 2 ps step over 2 ns, the fitted population rates at dipole factors $1,1/2,1/4$ divided by their respective quantum rates are 1.00000027, 1.000000017 and 1.000000001. For a 1 ps step over 8 ns the maximum absolute population errors against the continuous quantum curve at $p(0)=1,0.5,0.03,0$ were $2.49\times10^{-8},1.25\times10^{-8},7.46\times10^{-10},0$ or smaller. In the mixed examples any initial lower weight can be assigned to the ground state and the code records only the added populations.

From $p(0)=1$, at 1 ns in free space the upper population is 0.1651494. At 8 ns it is $5.534\times10^{-7}$ and the two lower populations are 0.9989030 and 0.00109644. Radiation in the two lines, including the last flight interval, carries 21.19832 eV and 0.00066029 eV respectively. The retained 0.022620 eV above ground includes the metastable branch. Population balance and the energy ledger in Hartree have a maximum residual below $2\times10^{-11}$ in all reported tests. That is a discretization consistency test, independent of the electronic basis uncertainty.

### Returning a pulse changes the state

Set $\tau=0.5$ ns and $r_\ell=-0.85$ in both bands. Writing $\Gamma=\sum J_\ell^2$, the exact first-return solution for $0\le x\le\tau$ is
$$
 b(\tau+x)=e^{-\Gamma(\tau+x)/2}-r_\ell\Gamma x e^{-\Gamma x/2}
$$
for unit initial population. It follows by inserting the initial outgoing pulse in (1). The initial free-space evolution is identical up to the delay. The population then rises from 0.406386 at 0.5 ns to 0.799783 at 1 ns. It is 0.251318 at 8 ns. This reversal tests the field-to-matter coupling and would be missed by simply assigning an exponential decay and radiating its energy afterwards. The 0.75 ns population error against the first-return formula decreases from $2.22\times10^{-7}$ at 2 ps to $1.39\times10^{-8}$ at 0.5 ps.

[Full radiation test](check_output.txt) · [Phase ensemble](ensemble.txt) · [Histories](history.csv) · [Reproduction](README.md)

The simulated return is an idealized port experiment. A spatially resolved, lossy and dispersive cavity would require its return Green function. Nonsecular interference among nearly overlapping lines, arbitrary incident light, multiphoton statistics, and strong-coupling corrections to the narrowband closure are outside this demonstration.
