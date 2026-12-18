# An error budget for simultaneous laser depletion and photon counting

## Evolve the fluctuations

Fix a box, transverse modes i of positive frequencies $\omega_i$, and a finite fermion basis with both signs of energy, filling the reference sea. Project the Coulomb-gauge Hamiltonian with these cutoffs, normal ordering the charge against the reference. In units $\hbar=1$ it has the form
$$H=H_f+\sum_i(\omega_i a_i^\dagger a_i+a_i^\dagger J_i+J_i^\dagger a_i).$$
Here $H_f$ includes the projected instantaneous Coulomb interaction. $J_i$ is minus the integrated Dirac current against the conjugate normalized transverse mode function, including its $1/\sqrt{2\omega_i}$ normalization. It is a bounded matrix at fixed regulator. Initial data are the fermion state and the complex coherent amplitudes, including phases. Use purification for mixed beams. This is a regulated prediction with convergence checks needed on the spatial basis, volume and cutoffs.

Write $\Psi=D(\alpha)\chi$ using a multimode displacement, dropping a common scalar phase. Substituting $D^\dagger a_iD=a_i+\alpha_i$, the coefficient of $a_i^\dagger$ is $J_i+\omega_i\alpha_i-i\dot\alpha_i$. Use
$$ i\dot\alpha_i=\omega_i\alpha_i+\langle J_i\rangle_{\chi_K}.$$
Evolve the normalized vector $\chi_K$ with total residual photon number at most K and the projected Hamiltonian
$$H'=H_f+\sum_i[\bar\alpha_iJ_i+\alpha_i J_i^\dagger+\omega_i n_i+a_i^\dagger B_i+B_i^\dagger a_i],\quad B_i=J_i-\langle J_i\rangle_{\chi_K}.$$
Start with residual vacuum. This couples mean-field acceleration to coherent emission and pair creation without using emitted photons again as an external field. Even with this centering rule retain $b_i=\langle a_i\rangle_{\chi_K}$ in readout. For M modes the photon factor costs $\binom{M+K}K$, independent of the input coherent occupation. The particle state can be compressed if its equation residual is also budgeted. This is useful for a small number of residual quanta, with no promise of polynomial cost in a dense many-body cascade.

## Overlap-safe observables

At the output the mean amplitude is $m_i=\alpha_i+b_i$. The photon spectrum is $|m_i|^2+(\langle n_i\rangle-|b_i|^2)$, with all residual expectations evaluated in the displaced state. Report the mean-field loss $\sum_i\omega_i(|\alpha_i(0)|^2-|m_i|^2)$, or specify an outgoing pulse-mode projector before computing a restricted loss. Coherent scattering can interfere with the incident wave. It is impossible to tag indistinguishable photons by origin. Mode mixing uses the full one-body matrix and the same subtraction of the outer product of the mean. In the exact theory the total mean-field loss equals the gain in connected field energy plus the change in matter **and interaction** energy by conservation of H. At finite K monitor this balance too.

## A posteriori certificate

For the computed displacement compare with exact evolution in the **same** prescribed frame, even if its displacement came from approximate backreaction. The missing vector $r=(i\partial_t-H')\chi_K$ for exact projected evolution is the negative of $\sum_i a_i^\dagger B_i\Pi_K\chi_K$, where $\Pi_K$ projects on exactly K. Include time integration residuals when using an interpolated numerical solution. Put $N=\sum n_i$, $R(t)=\int_0^t\|r\|\,ds$ and
$$W(t)=\int_0^t[\|\sqrt{N+1}r\|+R(s)(\sum_i\|B_i\|^2)^{1/2}]\,ds.$$
Then the state error e satisfies $\|e\|\le R$ by unitarity and $\|\sqrt{N+1}e\|\le W$. Indeed differentiate the squared weighted norm. The number commutator is bounded by $2(\sum\|B_i\|^2)^{1/2}\|e\|\,\|\sqrt{N+1}e\|$ by Cauchy and the forcing term is bounded by twice the weighted norms' product. Start with zero error. For finite time these bounds also follow by an auxiliary larger photon truncation and passage to the limit.

The amplitude error is at most $\delta_i=W+R\|a_i\chi_K\|$. The residual occupation error is at most $(2\|a_i\chi_K\|+W)W$ by differencing squared norms. Thus the photon-spectrum error is bounded by this last quantity plus $2|\alpha_i|\delta_i$, and mean-energy error by $\sum_i\omega_i(2|m_i|+\delta_i)\delta_i$. Increase K until the desired tolerances hold. Integrals require upper enclosures for a rigorous numerical certificate. The bound distinguishes field-amplitude accuracy from accuracy in a small difference of large energies.

## Overlap test

For one forced mode take a conserved source with two equiprobable eigenvalues. In the free rotating frame choose its integrated displacements to be $-3\pm i$ and the initial amplitude 4. Each conditional state is coherent by the linear drive equation. In that very mode the mean energy in photon units drops from 16 to 1 while the final total count is 2. One unit is connected radiation. The check reconstructs these values in the residual basis and bounds truncation errors for this exactly soluble drive. This is a source test of the machinery, not a beam simulation.
