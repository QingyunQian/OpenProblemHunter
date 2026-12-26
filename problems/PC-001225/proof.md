# Vertical stretched hyperfine transport for one turn

A large spin precession angle does not by itself destroy polarization. The dangerous term is the matrix element out of the prepared spin ray. Here is an explicit high-energy reference-orbit design for which that term vanishes in the axial spin Hamiltonian, followed by quantitative tolerances for departures from it.

## Species and preparation

Use hydrogenlike $^{209}\mathrm{Bi}^{82+}$, $I=9/2$, electronic $1s_{1/2}$, and choose the vertical as spin axis. The positive ground-state hyperfine splitting puts $F=5$ above $F=4$. Use the upper stretched state
$$
 |s\rangle=|5,5\rangle=|9/2,9/2\rangle_I|1/2,1/2\rangle_J .
$$
Both angular momenta are polarized, with no electronic spectator trace loss. The [LIBELLE analysis](https://arxiv.org/abs/1812.05983) gives the zero-field energy 5.08503 eV and rest lifetime 399.5 microseconds. The finite upper lifetime is important.

One preparation in principle is circular magnetic-dipole pumping of $4,m\to5,m+1$, allowing spontaneous return between pumping cycles and finally driving $4,4\to5,5$. All upward matrix elements are nonzero. Return cannot decrease $m$ relative to its pre-absorption value. Below 4 there is a nonzero probability to increase it. The upper stretched state returns only to the lower stretched magnetic sublevel. The pumping stage therefore has an absorbing lower population at $m=4$ when all transitions are addressed, with resolved Zeeman shifts handled by multiple frequencies. Allow many turns for preparation. The preservation test is conditional on the last excitation.

For circular light directed vertically in the ion frame, aberration requires lab direction cosine $\beta$ along the beam and $1/\gamma$ vertically. The lab photon energy is $\gamma$ times the rest energy, plus resonance corrections. At $\gamma=20$ this is about 101.7 eV at angle 0.0500 rad rather than a head-on optical pulse. This cost in source geometry is part of the proposal. It requires an extreme-ultraviolet source with appropriate spectral coverage. The calculation does not estimate the achievable excited yield.

## Ring and spin map

Consider a planar smooth weak-focusing magnetic ring of design radius 1100 m. The median-plane guide can be chosen locally as $B_z(r)=B_0(R/r)^{1/2}$ with mirror symmetry about that plane and its source-free field extension. The weak-focusing field index $1/2$ gives positive linear horizontal and vertical focusing coefficients $(1-n)/R^2,n/R^2$. This specifies an ideal test ring, not a model of the installed SPS lattice. A planar separated-function lattice also has the axial property on its aligned reference orbit whenever all guide and correction fields there are vertical and the beam is coasting.

For mass energy 194.7 GeV the magnetic rigidity condition $B_0 R=p_{\rm GeV/c}/(0.299792458\,82)$ gives 0.14382 T. The reference fields in the comoving frame are a vertical $\gamma B_0=2.8764$ T and radial motional electric field $\gamma\beta cB_0=8.61\,10^8$ V/m. The axes co-rotate with the orbit. The Thomas and frame rotation terms are vertical. With dimensionless spin matrices the projected Hamiltonian in proper time has the form
$$
 H_0=A\,I\cdot J+\epsilon_e(\tau)J_z+\epsilon_I(\tau)I_z
      -\hbar\Omega_{\rm frame}(\tau)(I_z+J_z)+c_0(\tau)I_{\rm id},
 \qquad 5A=\Delta_{\rm hf}.
$$
The two magnetic coefficients can have different signs and magnitudes. Off-axis corrections are treated below. For the isolated electronic $J=1/2$ doublet a static electric field has no diagonal parity-odd dipole and no rank-two electronic Stark operator within the doublet. Its leading spin-independent Stark shift is included in $c_0$. Hyperfine-mediated tensor shifts, field gradients and other spin couplings are not discarded as a matter of symmetry.

The $I_z+J_z=5$ block is one dimensional. Thus **every** axial history, including abrupt changes, takes $|s\rangle$ to itself times a phase. No matching of electronic and nuclear spin tunes is needed. This reasoning also permits additional terms commuting with the total vertical projection. The axes return after one revolution. The electronic Zeeman phase alone is about $5.05\,10^5$ radians, which illustrates why a transverse superposition is a poor default.

## One-turn bounds

The turn takes 23.083 microseconds in the lab and 1.1542 microseconds of proper time. With the measured nominal lifetime and no repumping the probability of decay is about 0.002885. Even assigning polarization $-1$ to all decayed ions, either normalized mean $2\langle J_z\rangle$ or $\langle I_z\rangle/I$ exceeds 0.994 in the axial model. The statement is one-turn retention among transported ions. It makes no many-turn lifetime claim for an unpumped upper level.

Two distinct tolerance tests are useful.

* In an instantaneous guide basis let the total angular variation of its axis, including endpoint alignment rotations, be $V_b$. Let the remaining nonaxial Hamiltonian have norm bounded by $h(\tau)$ modulo a scalar. The rotating-frame generator has norm at most $5\hbar$ times the angular speed of the axis, using a minimal rotation frame. Duhamel bounds the pure-state amplitude error by $a=5V_b+\int h\,d\tau/\hbar$. For spontaneous decay with $\|\sum L^\dagger L\|\le\Gamma$, the generator changes a density matrix by at most $2\Gamma$ in trace norm per unit time. Contractivity and the expectation bound for norm-one observables give both final polarizations at least $1-2a-2\Gamma\tau_{\rm turn}$. For an **assumed** $V_b\le 10^{-3}$, $h\le10^{-11}$ eV and lifetime at least 390 microseconds, this is 0.949. Axis variation is a total variation allowance, not a pointwise tilt.
* On the ideal smooth orbit a static perturbation in the rotating frame admits a much better bound. If the stretched level has distance $g$ to the other axial eigenvalues and a constant residual has norm $h<g/2$, its perturbed eigenvector has perpendicular component at most $h/(g-h)$ by projection of the eigenvalue equation. Decomposing the initial state into that eigenvector and its complement bounds the leakage amplitude for **all** times by $2h/(g-h)$. As a scale check, the electronic Zeeman coefficient is about $2.88\,10^{-4}$ eV. In the upper multiplet $P_5 J_zP_5=F_z/10$, giving adjacent spacing near $2.88\,10^{-5}$ eV before nuclear and frame terms. Off-block mixing shifts energies by order $\epsilon_e^2/\Delta_{\rm hf}$. A bound $g\ge 2\,10^{-5}$ eV and $h\le10^{-8}$ eV would give amplitude leakage below 0.0011. This is a tolerance calculation, not a measurement of either residual.

The electric dipole mixing scale obtained from the rest electric field, $a_0/83$ and an illustrative 60 keV excitation denominator is $9.2\,10^{-9}$ in amplitude. The corresponding second-order energy scale is about $5\,10^{-12}$ eV. This estimate motivates the species choice but is not an operator norm proof for the full atomic spectrum. [Reproduction](verify.py) and [output](trace/check.txt) separate nominal ring data from assumed error allowances.

## What is established

This is a constructive one-turn polarization channel in a planar high-energy model, with a laser geometry, spontaneous-loss budget and explicit criteria for accepting a more detailed lattice tracking calculation. A real ring requires measurement or computation of off-plane orbit excursions, fringe and correction fields, relevant atomic residuals, source strength and surviving beam fraction. It is not a demonstration of an operational polarized heavy-ion beam. For related pumping and preservation ideas see the [highly charged ion review](https://www.sciencedirect.com/science/article/abs/pii/S0370157311001608), [ESR indication](https://doi.org/10.1103/PhysRevAccelBeams.24.024701) and [Gamma Factory outlook](https://arxiv.org/abs/2106.06584).
