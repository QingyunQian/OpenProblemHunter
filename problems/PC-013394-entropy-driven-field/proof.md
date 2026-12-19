# A local link Hamiltonian with a common entropy and propagation metric

Take two spatial dimensions. The example engineers a dynamical constitutive relation at the microscopic level. No Einstein equation or emergent choice of topology is assumed or claimed.

## Microscopic operators

Use a square torus of coordinate spacing $b$. At each site put a canonical oscillator $(\phi_i,\pi_i)$, $[\phi_i,\pi_j]=i\delta_{ij}$, and the local halves of $N$ qubit pairs on each incident edge. On each pair put
$$Y_e=i(|11\rangle\langle00|-|00\rangle\langle11|).$$
The geometry Hamiltonian is $\Omega$ times the sum of these operators over all pairs. Initially every pair is $\cos u|00\rangle+\sin u|11\rangle$. In the uncoupled motion $p(t)=\sin^2(u+\Omega t)$ is the occupation of the 11 component. Use a fixed interval with $0<u\le u+\Omega t<\pi/4$.

Write $H_2$ for binary entropy in bits. At site $i$ let $P_i$ be the average number operator of its $4N$ link halves (the fraction excited). Define the positive operator $A_i=F(P_i)$ by a bounded Lipschitz function $F$ equal to $H_2$ on a closed neighborhood of the occupied probability interval and continued constantly at each outer endpoint. Thus $A_i$ stays bounded away from zero. Add the time-independent local terms
$$H_m=\tfrac12\sum_i\left[\frac{\pi_i^2}{b^2 A_i^2}+b^2 m^2 A_i^2\phi_i^2\right]
+\tfrac12\sum_{\langle ij\rangle}(\phi_i-\phi_j)^2,\qquad m>0.$$
This is a fixed microscopic operator, without nonlinear dependence on a state. At finite lattice and $N$ use the closed positive oscillator form of $H_m$ plus the bounded geometry generator. Uniform positivity and bounded coefficients give the usual oscillator form domain. There are no prescribed time-dependent couplings.

## Control of the product approximation

Start matter in a finite superposition of low-mode oscillator number states of the initial quadratic effective Hamiltonian, or a Schwartz packet. Use as comparison evolution the free link rotation times the matter evolution replacing every $A_i$ by $a(t)=H_2(p(t))$. On that product state the RMS deviation of $P_i$ is $\sqrt{p(1-p)/(4N)}$. By spectral calculus the norm error for each coefficient $A_i^{\pm2}$ on the link state is at most its Lipschitz constant as a function of $P_i$ times this deviation. Thus for the true and comparison vectors,
$$\|\Psi(t)-\Psi_0(t)\|\le\frac1{8\sqrt N}\int_0^t\sum_i
\left[b^{-2}L_-\|\pi_i^2\chi(s)\|+b^2m^2L_+\|\phi_i^2\chi(s)\|\right]ds,$$
where $\chi$ is the comparison matter state and $L_\pm=\mathrm{Lip}(F^{\pm2})$. This follows by Duhamel on the comparison vector, using $p(1-p)\le1/4$. The integral is finite at fixed lattice and finite time since a finite quadratic evolution maps Schwartz vectors to Schwartz vectors. The same argument on successive intervals applies after any finite set of matter Weyl insertions, which preserve that class. It therefore gives convergence of bounded field probes and their time-ordered correlations. Take $N\to\infty$ first. This does not assume a cutoff-independent backreaction bound.

## Reconstruction and field limit

The comparison entropy of the link halves in any site region $D$ in bits is exactly $N|\partial D|a(t)$, where $|\partial D|$ counts crossing bonds. Internal pairs are pure. For the true state trace out matter and the other halves. Entropy continuity on at most $4N|D|$ qubits bounds the error divided by $N$ by $4|D|$ times the trace-distance bound plus $1/N$. Thus the short-distance area in two spatial dimensions, using conversion $b/N$, is $ba(t)$ per crossed bond. Equivalently use half the mutual information of neighboring link bundles. Orientation is calibrated by the two axis cuts and square symmetry including reflections, which fix equal diagonal lengths and zero cross term. This reconstructs the smooth isotropic metric, without treating staircase lengths along arbitrary slants as Euclidean lengths. I impose the unit lapse by identifying the microscopic time with the proper time of comoving observers. I also impose zero shift. Neither is inferred from the entanglement calculation. Every fixed-time spatial slice is intrinsically flat. With these assumptions the spacetime metric is
$$ds^2=-dt^2+a(t)^2(dx^2+dy^2).$$
It is curved wherever $\dot a\ne0$, since the spatial sectional spacetime curvature is $(\dot a/a)^2$.

Finally $\pi_i=b^2a^2\dot\phi_i$. For Fourier modes of the comparison matter field the exact equation is
$$\ddot\phi_k+2(\dot a/a)\dot\phi_k+
\left[m^2+\frac4{b^2a^2}\sum_{\mu=1}^2\sin^2(k_\mu b/2)\right]\phi_k=0.$$
The low-energy excitations are the oscillator quanta in a fixed physical momentum band at the initial time, evolved by this equation. They need not remain particle-number eigenstates. For fixed torus and band the squared-frequency error from the continuum Klein–Gordon equation on **the reconstructed metric** is $O(b^2|k|^4)$ uniformly on the interval. Variation of constants for the two-component mode ODE gives the same order for the transfer matrices, hence convergence of the corresponding Weyl probes with canonical Fourier normalization. The proper mass and coordinate light speed $1/a$ follow together. Geometry is a driven coherent background in this limit, not a ground state of the total Hamiltonian. The low-energy qualification concerns matter relative to this background.

## Check

The script compares the entropy-derived coefficient to the microscopic binomial mean and checks the spatial dispersion error.

## A control coupling

The agreement is engineered by choosing $F=H_2$ on the operating interval. Replace $F$ there by $F_\lambda=H_2(1+\lambda H_2)$ with $\lambda>0$ and the same type of cutoff. Positivity and the Lipschitz estimate used in the fixed-lattice, large-$N$ limit persist. In that limit the link state and cut entropies are unchanged. Yet the squared spatial propagation coefficient becomes $a^{-2}(1+\lambda a)^{-2}$ instead of $a^{-2}$, and the damping changes by $2\lambda\dot a/(1+\lambda a)$. The ratio varies in time on an expanding interval, so a constant spatial recalibration does not repair the mismatch. Thus the entropy data do not select the propagation law even within this family. Both versions use a driven background with vanishing matter backreaction in the limit $N\to\infty$ taken first. This toy construction does not derive coupled spacetime dynamics.
