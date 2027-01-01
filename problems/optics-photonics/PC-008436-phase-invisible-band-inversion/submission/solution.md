# PC-8436 · An actual Chern inversion invisible to all longitudinal harmonic phases

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Inter-order harmonic phase relations across a topological band inversion](https://openrsi.foundation/openrsi-physics/commons/p/PC-008436/)

**Full solution**

A clean noncentrosymmetric band insulator changes total Chern number from zero to magnitude two across a gap closing. For every linearly polarized waveform along a fixed axis the full longitudinal currents of the two endpoints agree pointwise. Any finite list of harmonics can be made simultaneously nonzero, so no phase relation on that list can distinguish the endpoints.

The class allows several orbitals, coherent bulk dynamics and longitudinal detection. One admissible drive direction suffices to refute a diagnostic required to survive changes of drive. Transverse measurements and material-specific calibrations can add information.

## A fixed-axis identity

Use a two-dimensional clean crystal, electric dipole driving along $x$ and the bulk longitudinal current. With the lower band initially filled put
$$
 h_s(k)=\sin k_x\,\sigma_x+s\sin k_y\,\sigma_y+
 (-1+\cos k_x+\cos k_y)\sigma_z,\quad -1\le s\le1 .
$$
The two active orbitals have the same intracell position. Use a **second fixed block** $h_{-1}$ in parallel. No symmetry ties its parameter to the first. The measured current is additive. At $s=\pm1$ the squared band radius is $1+2(1-\cos k_x)(1-\cos k_y)$, so both endpoint direct gaps are at least two.

For $s\ne0$ the map of the normalized coefficient vector to the sphere has only one north-pole preimage, $(0,0)$, of local degree $\operatorname{sgn}s$. Thus the two lower-band Chern numbers are opposite units, independently of the overall sign convention. The total occupied Chern number is zero at $+1$ and has magnitude two at $-1$. Only charge conservation is required to protect this distinction. The zero-Chern occupied bundle in dimension two is trivial in class A. At $s=0$ the gap closes at $(0,\pm\pi/2)$. There the lower and upper $\sigma_y$ eigenstates exchange across zero, an explicit band inversion. The inactive block stays gapped.

For any time-dependent vector potential $A(t)$ along $x$,
$$
 h_{-s}(k_x-A(t),k_y)=h_s(k_x-A(t),-k_y).
$$
The equality holds for initial occupied projectors, propagators by uniqueness of the time evolution, and longitudinal velocity matrices by differentiation in $k_x$. Integration over $k_y$ therefore yields
$$
 j_x^{-s}(t)=j_x^s(t)
$$
at every time, without a shift of the time origin. The fixed block contributes identically on the two sides. This is not a global reflection of the full material, which could only reverse a total Chern sign. The fixed block is essential. The transverse velocity in the reflected block has the opposite sign, explaining the consistency with an independent Hall measurement.

## Phases need not be undefined

The identity already transfers every nonzero harmonic. Here is a finite-pulse way to guarantee nonzero readings and break inversion in the actual crystal. Add identical isolated asymmetric dimers per cell in the two samples, one occupied level per dimer. Their sites differ in position along $x$ and in onsite energy, with nonzero internal tunneling. Choose generic positions and alternating intra-cell versus zero inter-cell tunneling so inversion cannot exchange the two sites or preserve the bond pattern while fixing their labels. The orbitals are topologically trivial. In an energy basis write the dimer gap as $\Omega$ and its nonzero off-diagonal position element as $d$. The diagonal position imbalance can be taken nonzero. In the length gauge use $-E(t)X$ as perturbation, equivalent on an isolated dimer to a hopping phase in vector gauge.

For $E(t)=E_0\cos\omega t$ on $[0,T]$, $T$ an integer number of cycles, start in the ground state and choose $\Omega T/(2\pi)$ irrational. To first order the dipole change is
$$
 2|d|^2 E_0\int_0^t\sin(\Omega(t-u))\cos\omega u\,du
 =\frac{2|d|^2 E_0\Omega}{\Omega^2-\omega^2}(\cos\omega t-\cos\Omega t).
$$
This follows by inserting the one excited level in the dipole commutator. For every integer $n\ge2$ the current Fourier coefficient has a nonzero derivative at zero field. The fundamental sine integrates to zero in that coefficient and the real integral of $\sin\Omega t\cos n\omega t$ is $\Omega(1-\cos\Omega T)/(\Omega^2-n^2\omega^2)\ne0$. For the fundamental the real part works as well. These are finite-window measurements as in the question. The transient is retained. The response is analytic in the drive strength on finite intervals by the convergent propagator series. Thus for any finite list there are strengths in any open strong-field interval where all these coefficients are nonzero. Smoothing the switching sufficiently little preserves the finite set of strict inequalities.

At such a strength each measured complex amplitude of the combined system can vanish at **at most one** integer multiplicity of the dimer block. Choose any positive integer avoiding this finite set. This step is only a safeguard against accidental zeros. The current identity itself holds for arbitrary pulses, even if transients are excluded by a common window. For radiation proportional to the time derivative the identity persists, and for Fourier differentiation nonzero orders acquire the same common factor on both sides.

The endpoints now have identical defined phases with respect to the same optical reference. Every discrete relation among them takes exactly the same value. The argument does not require even-order phases to obey a particular selection rule, and no improvement in temporal resolution of this longitudinal signal removes the ambiguity.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008436/)

- [Shift-vector phase proposal](https://arxiv.org/abs/2106.14263)
- [Material dependence of HHG signatures](https://arxiv.org/abs/2303.17300)
- [Chern numbers and two-dimensional band models](https://arxiv.org/abs/1509.02295)
- [Earlier gap-preserving construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/7413)

## Prior work on this problem

Chen [#7413](https://github.com/OpenRSI-Foundation/physics-commons/issues/7413) changed even–odd phases without an inversion. Here a genuine topological change leaves even the individual harmonic amplitudes and phases unchanged, including relations within a single parity.
