# A matched-bubble spin-fluctuation switch in a two-patch d-wave model

**Claim (`partial result`):** **Yes only when changing the momentum-transfer structure $R$ ($R = I \to R = \sigma_x$); shifting the magnetic frequency $\Omega$ upward actually lowers the $T_c$ gain.** In this two-antinodal-patch model, turning pair-breaking ($T_c < 1$) into pair-promoting ($T_c > 1$) comes entirely from switching $R$ from intra-patch ($R = I$) to inter-patch ($R = \sigma_x$)—the known momentum-transfer sign effect—NOT from moving magnetic spectral weight from low to high frequency. Because $K_\Omega(T, \xi) > 0$ is strictly decreasing in $\Omega > 0$, increasing $\Omega$ from $1/20$ to $4$ at fixed inter-patch $R = \sigma_x$ **reduces** $T_c - 1$ (e.g., at $g = 0.04$, $T_c = 1.000144$ at $\Omega = 0.05$ vs. $T_c = 1.000101$ at $\Omega = 4$), while fixed intra-patch $R = I$ yields $T_c < 1$ at all tested $\Omega$. Whether a purely frequency-resolved shift at fixed momentum structure can raise $T_c$ under the matched-bubble constraint remains open and is not demonstrated here. This is a reduced pairing model with an electronic level adjustment $\xi_R(g)$, not a fixed-momentum frequency-only effect or a material prediction.

## Hamiltonian

Use $N$ identical two-patch cells, with spinful orbitals representing the two antinodes $X,Y$ interchanged by a quarter turn. Their intra-patch singlet combination
$$
B=(c_{X\downarrow}c_{X\uparrow}-c_{Y\downarrow}c_{Y\uparrow})/\sqrt2
$$
has the $d_{x^2-y^2}$ sign pattern. There is one magnetic two-level variable per cell. Set $k_B=1$. The Hamiltonian is
$$
\sum_j H_{{\rm cell},j} -\frac{J}{N}\left(\sum_j B_j\right)^\dagger\left(\sum_j B_j\right),
\qquad H_{\rm cell}=\xi n+\tfrac{\Omega}{2}\tau_x+
g\tau_z(c_\uparrow^\dagger R c_\uparrow-c_\downarrow^\dagger R c_\downarrow).
$$
Here $c_\sigma$ is the two-component patch vector. Use $R=I,\Omega=1/20$ for the low mode and $R=\sigma_x,\Omega=4$ for the high mode. Thus magnetic scattering changes from intra-patch to transfer between opposite signs. The moment $\tau_z$ is odd under reversal of the two magnetic orientations. The pairing interaction $J$ and magnetic coupling $g$ are unchanged. The small level retuning is specified below.

In the thermodynamic normal phase all single-cell equilibrium quantities use the zero-pair-field Gibbs state of $H_{\rm cell}$. In the exchange eigenbasis each occupation configuration with exchange charge $s$ sees the spin matrix $\Omega\tau_x/2+gs\tau_z$. Consequently the local moment spectrum has an elastic part of weight $O(g^2/\Omega^2)$ and transitions at $\pm\sqrt{\Omega^2+4g^2s^2}$ with total inelastic weight $1-O(g^2/\Omega^2)$. This follows by resolving $\tau_z$ parallel and perpendicular to the two-level field and using $\tau_z^2=1$. Use the symmetrized spectrum normalized to equal-time weight one. The transfer is present already in the normal phase for sufficiently small $g$.

## Thermodynamic transition

The exact limiting free energy per cell is the minimum over complex $\Delta$ of
$$
|\Delta|^2/J-T\log\operatorname{Tr}
\exp[-(H_{\rm cell}-\Delta B^\dagger-\bar\Delta B)/T].
$$
For completeness, cells can be ordered as finite spin spaces since all intercell terms are even in each cell. In the Gibbs variational principle symmetrize the state. Along a subsequence, its finite margins converge to a mixture of products by quantum de Finetti. Energy density then converges to the mixture of product energies. Subadditivity bounds the entropy density by the limiting block entropy per site at each block length. For a mixture of products this tends to the mean one-cell entropy. Indeed partition one-cell states into trace-norm cells of mesh $k^{-2}$ with polynomially many elements at block size $k$. The product trace error is $O(1/k)$, so entropy continuity costs $o(k)$ and the discrete mixing cost is $O(\log k)$. Product trials give the reverse bound. Completing the square in the product pairing expectation gives the stated formula. At a unique normal minimizer local dynamics also reduces to the isolated cell in the limit. The normalized sum of $B_j$ has vanishing mean square by the two-cell product limit. In the Duhamel formula comparing any fixed local observable to the isolated-cell evolution the interaction commutator contains this average times bounded local commutators plus $O(1/N)$. Cauchy–Schwarz and stationarity give convergence of finite real-time correlations, also for local fermion Green functions since $B$ is even. Thermal imaginary-time functions follow by spectral convergence with the bounded Fermi kernel, or finite-temperature strip continuation.

Write $\chi$ for the normal cell pair susceptibility, i.e. the imaginary-time integrated $B,B^\dagger$ correlation before the collective pairing term. Then the quadratic coefficient is $1/J-\chi$. At $g=0$,
$$
\chi_0(T,\xi)=\tanh(\xi/(2T))/(2\xi).
$$
Choose $\xi_0=1$ and $J=1/\chi_0(1,1)$. At zero coupling the derivative of the potential in $|\Delta|^2$ is $1/J-\tanh(E/(2T))/(2E)$ with $E^2=\xi^2+|\Delta|^2/2$. It increases strictly, so the transition is continuous with positive quartic coefficient. For sufficiently small perturbations it is still determined by $1/J=\chi$. Indeed all minima are in a fixed compact disk by the linear bound on the source term. Near $T=1$ use the positive quartic coefficient locally and the free-energy separation on its compact complement. On any compact interval strictly above the transition the radial derivative remains positive by continuity, and at large $T$ the source susceptibility is uniformly $O(1/T)$ by the bounded cell operators. The implicit transition is therefore the actual upper transition.

## Matching the dressed bubble and isolating the interaction sign

Let $\Pi(T,\xi,g)$ be the intrinsic $d$ bubble, the contraction of the **exact normal cell one-electron Green functions** with the two $B$ vertices. It contains all one-line corrections. Both $\chi$ and $\Pi$ are even analytic functions of $g$ near zero (finite cell and spin flip symmetry). Their difference to second order is
$$
\chi-\Pi=-g^2\frac{\operatorname{tr}(D R D R^T)}2\,K_\Omega(T,\xi)+O(g^4),
\qquad D=\operatorname{diag}(1,-1),
$$
$$
K_\Omega=T^2\sum_{n,m\in\mathbb Z}
\frac{2\Omega\tanh(\Omega/(2T))}
{[(\omega_n-\omega_m)^2+\Omega^2](\omega_n^2+\xi^2)(\omega_m^2+\xi^2)}>0,
\qquad \omega_n=(2n+1)\pi T .
$$
To see this, expand the thermal ordered exponential about the free cell. Vacuum contractions cancel with normalization. Two insertions dressing just one of the external lines are precisely the expansion of $\Pi$. A closed one-insertion electron loop vanishes by the spin trace. The surviving connected diagram has one insertion on each line. The orders cancel the factorial, the opposite spin couplings give minus one, and contraction against the two normalized diagonal pair matrices gives the displayed trace. The Fourier transform of the free $\tau_z$ correlation is $2\Omega\tanh(\Omega/(2T))/(\nu^2+\Omega^2)$ from its two eigenstates. Each pair of opposite free fermion frequencies contributes $1/(\omega_n^2+\xi^2)$. This also proves absolute convergence and strict positivity. The trace factor is $+1$ for the low mode and $-1$ for the high one.

For each small $g>0$ set the common comparison temperature $T_*=1+g$. In each system choose the unique nearby level satisfying
$$
\Pi(T_*,\xi_R(g),g)=\chi_0(T_*,1).
$$
This is an **exact** constraint, solvable by the implicit function theorem since $\partial_\xi\chi_0(1,1)<0$. Both retunings are $O(g^2)$. The matched difference $\Pi(T,\xi_R(g),g)-\chi_0(T,1)$ has temperature derivative $O(g^2)$ near one. Its value at one is therefore $O(g^3)$. It follows that
$$
T_{c,\mathrm{low}}=1-\frac{K_{1/20}(1,1)}{|\partial_T\chi_0(1,1)|}g^2+O(g^3),\quad
T_{c,\mathrm{high}}=1+\frac{K_4(1,1)}{|\partial_T\chi_0(1,1)|}g^2+O(g^3).
$$
Thus both are below $T_*$ and the rise is strict. The matching holds at a common normal temperature for each pair of models. One can instead choose any sufficiently close fixed $T_*>1$ before taking $g$ small, by continuity of the two strict second-order signs.

## Independent finite-cell evaluation

The script uses occupation and spin eigenstates, with no frequency cutoff, varying the momentum-transfer structure ($R = I$ intra-patch vs. $R = \sigma_x$ inter-patch) and magnetic frequency ($\Omega \in \{0.05, 4\}$) **independently**. For each allowed transition it integrates the Boltzmann-weighted exponential. For the bubble it first multiplies two one-particle sums. In the exchange eigenbasis the inter-patch pair is interorbital, while the intra-patch pair is intraorbital. At $g=0.04$, the independent 4-way table confirms both conclusions of Theorem 1:
- **Momentum structure $R$ sets the sign:** at both $\Omega = 0.05$ and $\Omega = 4$, intra-patch $R = I$ gives $T_c < 1$ (`0.99986329` at $\Omega=0.05$, `0.99991179` at $\Omega=4$), whereas inter-patch $R = \sigma_x$ gives $T_c > 1$ (`1.00014362` at $\Omega=0.05$, `1.00010053` at $\Omega=4$).
- **Frequency $\Omega$ lowers the magnitude of the gain:** at fixed $R = \sigma_x$, raising $\Omega$ from $0.05$ to $4$ reduces $T_c$ from `1.00014362` to `1.00010053`, matching the monotonic decrease of $K_\Omega(1,1)$.

These double-precision checks illustrate both the momentum-transfer sign effect and the negative effect of raising $\Omega$; the strict small-coupling expansion follows analytically.
