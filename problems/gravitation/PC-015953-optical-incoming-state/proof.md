# PC-15953 · Preparation-dependent input occupations in two linear analogue models

**Partial result.** The uniform switch is prescribed. Preparation during formation of a physical material horizon remains to be derived.

Corley and Jacobson already exhibited bosonic lattice precursors identified modulo a reciprocal vector. The new comparison is of the occupation maps at fixed final parameters in two explicit models. I withdraw the earlier characterization of lattice work as exclusively fermionic.

Qingyun Qian

## What can and cannot be inferred

For [PC-015953](https://openrsi.foundation/openrsi-physics/commons/p/PC-015953/) there is no material-independent incoming oscillator or prescribed vacuum. The missing data are the high-frequency eigenvectors and the prepared state propagated to the entrance of the scattering zone. I give the state determination below, including a lattice example where **both** short-wave precursors lie past the first zone edge in extended momentum. I also evaluate the input for a published three-resonance optical black-hole analogue, using its dielectric constants. A preparation quench and a stationary ground state give different occupations even with identical final dispersion at **all** wavelengths.

I use the linear wave regime of the question. Frequencies and momenta below use \(\hbar=c=1\). The microscopic variables can include material resonances and, for a dissipative system, their reservoirs. Dropping the reservoir from a lossy wave equation and retaining only a complex index would discard part of the state.

## 1. Finding and populating a branch

For a medium at rest with a front moving to the right at \(v\), use \(x=X-vt\). A homogeneous bulk mode has rest energy \(E_j(k)>0\). Keep **both** signs of the frequency in the moving-front equation,
\[
 \sigma E_j(k)-vk=\omega,\qquad \sigma=\pm1.
\]
Here \(\omega\) is conjugate to lab time at fixed \(x\). On the right, incoming channels have \(\sigma E'_j(k)-v<0\). A negative-sign wave represents a creation operator of the positive-energy mode at \(-k\) for a reciprocal medium. A lattice of spacing \(a\) conserves this equation modulo \(2\pi v/a\), by invariance under one simultaneous space and time step \((a,a/v)\). Equivalently solve in extended \(k\) and reduce the result to a Bloch momentum only when identifying the oscillator. For a root near a turning point follow the eigenvector along the characteristic up to the entrance. If bands mix, use the coupled evolution below.

Let \(Y=(q,p)\) collect the canonical microscopic variables, \(J=\left(\begin{smallmatrix}0&I\\-I&0\end{smallmatrix}\right)\), \(H\) their quadratic energy matrix. Use packets or box normalization before taking sharp momenta. A positive-energy column satisfies \(JHu=-iEu\), \(i u^\dagger Ju=1\). The annihilator is \(b=i u^\dagger JY\). If \(S\) solves \(\dot S=JH(t)S,\ S(t_0)=I\), the exact incoming occupation at an entrance cut is
\[
 n_{\rm in}=u^\dagger J S G_0 S^\dagger J^\dagger u-\tfrac12 ,
 \quad (G_0)_{ab}=\tfrac12\langle Y_aY_b+Y_bY_a\rangle_0 . \tag{1}
\]
Real phase-space notation is used before Fourier transformation. This follows by substitution and \([b,b^\dagger]=1\). The second moment includes displacement. More generally pull back the annihilator in the microscopic Heisenberg dynamics and take the prepared expectation of its number operator. Equation (1) evaluates this pullback for linear propagation, even with a non-Gaussian initial state. Noise from any coupled reservoir enters the same formula through its columns of \(S\) and initial correlations. Thus \(n=0\) precisely when the pulled-back annihilator kills the support of the preparation, by positivity of the number operator. For the vacuum of initial columns \(w_\ell\),
\[
 n_{\rm in}=\sum_\ell |u^\dagger J S w_\ell^*|^2 . \tag{2}
\]
This gives a necessary and sufficient vacuum test without assuming an adiabatic cutoff. A passive stationary ground state passes. So does a strictly adiabatic preparation in the limit on an isolated finite-frequency packet band with a uniform gap to the negative-frequency subspace, by adiabatic decoupling. Degeneracies within the positive subspace can rotate the basis without changing this conclusion. A stationary thermal input gives \((\exp(E/k_BT)-1)^{-1}\) in a positive mode at **rest energy** \(E\). The signed negative-frequency component has contraction \(1+n\) in the creation channel. Off-diagonal and anomalous moments of a quench must also be retained in predicting outgoing flux. No thermal assumption in the moving frame is warranted.

## 2. A lattice completion at a genuine cutoff

Consider a lossless resonator line with one field coordinate \(A_j\) and one local dipole \(X_j\) per cell. Take \(a=1\), unit nearest-neighbor wave stiffness and unit velocity coupling, with Lagrangian
\[
 L=\tfrac12\sum_j [\dot A_j^2-(A_{j+1}-A_j)^2+
 \dot X_j^2-R(j-vt)^2 X_j^2+2 X_j\dot A_j].
\]
Thus the positive Hamiltonian contains \((p_A-X)^2+p_X^2\) in its kinetic part. This is a lattice realization of a subluminal lower polariton, with an actual microscopic momentum cutoff. Put \(R=1\) on the right and \(R=0.1\) on the left with a smooth increasing front, \(v=0.21\). The long-wave speed \(R/\sqrt{1+R^2}\) crosses \(v\). On a constant side the normal modes satisfy
\[
 p^2=E^2[1+1/(R^2-E^2)],\qquad p=2\sin(k/2).
\]
The lower positive solution on the right is \(E_-^2=(p^2+2-\sqrt{p^4+4})/2\). Replacing \(p\) by \(k\) is the effective continuum law. It would let the high-\(k\) solution of \(E_-(k)-vk=\omega\) escape to infinity as \(v\downarrow0\) for \(0<\omega<1\). That continuation misses the lattice fold.

Take \(\omega=0.04\). Put \(F(k)=E_-(k)-vk\). It starts at zero with positive slope. At \(\pi\), \(F=\sqrt{3-\sqrt5}-0.21\pi>0.04\), and at \(2\pi\), \(F=-0.42\pi\). Between these last two momenta it decreases strictly. Hence there is a unique first-return root there of each of \(F=0.04\) and \(F=-0.04\). For the latter we report the oscillator of positive rest energy, so negate both energy and momentum to get its signed wave. The result is

| Channel | Extended oscillator \(k\) | Bloch \(k\) | Rest \(E\) | Group speed minus \(v\) | Quench \(n\) |
|---|---:|---:|---:|---:|---:|
| Long outgoing |0.080590|0.080590|0.056924|0.494812|0.001377|
| Short incoming |3.885271|−2.397914|0.855907|−0.262791|0.003987|
| Incoming conjugate |4.173095|−2.110090|0.836350|−0.294982|0.003912|

The location of the folded roots is consequential. Ignoring extended momenta would lose the positive incoming root of this first lobe. On \(0<k<\pi\), \(E_-\) is strictly concave because \(p(E)=E\sqrt{1+1/(R^2-E^2)}\) is increasing and strictly convex below the pole and \(p(k)\) is concave. On \((\pi,2\pi)\) the band velocity is negative. Hence on this lobe the two positive-frequency solutions lie on the two sides of a single maximum. As \(R\) decreases the maximum decreases continuously to zero once the sound speed drops below \(v\). The short root moves through the zone edge and meets the outgoing root at a dispersive turning point for a slow front. This identifies the incident ray in the usual geometric-optics limit. The conjugate root is a distinct incoming oscillator, available for pair conversion. There is no symmetry excluding the coupling. The perturbation \(\sum_j\delta R^2(j-vt)X_j^2/2\) has nonzero dipole matrix elements in both modes, with a Fourier factor at the extended momentum transfer, or sum for pair creation. This follows by inserting the plane waves and summing the lattice phases. The actual conversion amplitudes require the profile. Other bands and aliases are not implicitly set to zero.

The table compares the stationary final vacuum (all \(n=0\)) with a homogeneous sudden change on the incident side from the ground state with \(R_{\rm old}=R/\sqrt{1.3}\) to the stated \(R\), preceding arrival of the packet. Coordinates and momenta are continuous, so \(S=I\) across the switch in (2). Subsequent uniform propagation changes phases but leaves diagonal occupations fixed. The first row reports the analogous preparation number in the outgoing basis before scattering, **not** final Hawking flux. The last two rows show explicitly that a Brillouin-zone origin does not select an occupation.

## 3. A published optical analogue, with input-state predictions

For material parameters use [Finazzi and Carusotto](https://arxiv.org/pdf/1207.3833), Eqs. (1), (79)–(80) and the black-hole-like example of Fig. 6. Their continuum three-pole theory retains polarization dynamics lost by a single low-order wave equation. It is a separate benchmark from the lattice. After canonical rescaling and integration by parts use
\[
 L=\tfrac12(\dot A^2-A_X^2)
 +\tfrac12\sum_i(\dot X_i^2-R_i^2X_i^2)+\sum_i g_i X_i\dot A.
\]
On the right take \(R=(0.125285,10.6661,18.1252)\) eV and \(g_i=R_i\sqrt{4\pi\beta_i}\) with \(\beta=(0.07141914,0.03246304,0.05539915)\). Their left side has \(R_i/\sqrt{1.3}\) and unchanged \(g_i\). This large contrast is illustrative. Use \(v=0.66\), boosted frequency \(0.08\) eV, i.e. \(\omega=0.08\sqrt{1-v^2}\) eV in our coordinates.

For positive rest frequency \(E\), put \(d_i=R_i^2-E^2\) and
\(N=1+\sum_i g_i^2R_i^2/d_i^2\). The equations of motion and canonical momenta give
\[
 k^2=E^2(1+\sum_i g_i^2/d_i),\quad
 u=\frac{(1,\ x_i,\ -iE+\sum_i g_i x_i,\ -iE x_i)^t}{\sqrt{2EN}},
 \qquad x_i=-iE g_i/d_i .
\]
Direct substitution gives the symplectic normalization, and \(dE/dk=k/(E N)\). Thus one finds **all** roots by substituting \(k=(E-\omega)/v\) and clearing three denominators, using signed \(E\) in the dispersion. For a negative solution take the conjugate of the positive mode at \(-k\). Two relevant incoming optical roots and their outgoing counterpart are

| Signed lab \(E\) | Signed \(k\) | Relative group speed | Rest thermal \(n\), 300 K | Quench \(n\) |
|---:|---:|---:|---:|---:|
|−5.710065|−8.742677|−0.084307|\(1.19\,10^{-96}\)|0.002416|
|4.451239|6.653239|−0.033700|\(1.67\,10^{-75}\)|0.002137|
|1.452051|2.109015|0.022302|\(4.04\,10^{-25}\)|0.001595|

The last row has the same pre-scattering meaning as above. The verifier prints the other roots too. The incoming conjugate here is the optical negative-frequency channel prominent in the published Fig. 6. Its positive oscillator's energy fractions in the transverse field and the three material resonances are approximately
\((0.62872,0.000081,0.19388,0.17732)\). For the 4.45 eV incident oscillator these are \((0.67757,0.000149,0.14714,0.17514)\). They follow from the positive energies \((E^2+k^2)|u_A|^2\) and \((E^2+R_i^2)|u_{X_i}|^2\), which sum to \(E\). The source of the short wave is a collective photon–dipole excitation. Its laboratory rest vacuum is essentially unpopulated thermally at these energies. To quantify the dependence on preparation I used a separate homogeneous switch from \(R_i/\sqrt{1.3}\) to \(R_i\) at fixed \(g_i\) on the incident side before the pulse arrives. This switch is a predicted protocol, not a reported measurement. In (2) all four initial positive modes at the paired momentum contribute. The verifier independently constructs the ground covariance for a real, positive energy matrix \(H_0\) as
\[
 G_0=\tfrac12 H_0^{-1/2}\left| i H_0^{1/2}JH_0^{1/2}\right| H_0^{-1/2}.
\]
Indeed in the variables \(H_0^{1/2}Y\) the energy is Euclidean and the commutator form splits orthogonally into oscillator planes with the indicated singular values. Each such plane has vacuum variance half its commutator scale.

## Implications and limits

[Corley and Jacobson](https://arxiv.org/pdf/hep-th/9709166), §§3–5, already use a **bosonic scalar** on a falling lattice. Short incoming waves identified modulo the reciprocal lattice vector feed outgoing waves from a free-fall vacuum. The [fermionic Floquet and local-quench study](https://arxiv.org/pdf/2204.06583) is a separate reference. Folding and a short-wave origin are prior work.

The additional lattice calculation here follows two roots through the zone boundary in the specified resonator model and evaluates occupations on those same branches for two specified preparations at identical final parameters. The uniform switch from $R/\sqrt{1.3}$ to $R$ gives .003987 and .003912, compared with zero for preparation in the final vacuum. The optical calculation treats three resonances explicitly. These are model comparisons. There is no derivation of the actual pre-front state in a material, of the switch during horizon formation or of the subsequent outgoing temperature.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015953/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13899#issuecomment-8207501560) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/02387094ce9bcf2a473d72856cf8602402914d6e/problems/gravitation/PC-015953-optical-incoming-state) · [Sources and checks](README.md)
