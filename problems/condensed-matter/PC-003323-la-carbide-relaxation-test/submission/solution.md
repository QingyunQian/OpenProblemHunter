# A shift-constrained soft-mode test and a third-frequency prediction for La₂C₃ relaxation

PC-3323 · [Origin of the anomalous sub-Tc increase in NMR spin-lattice relaxation rate 1/T1 in La2C3](https://openrsi.foundation/openrsi-physics/commons/p/PC-003323/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

I derive a finite-frequency softening ceiling for a three-dimensional damped mode. If a uniform mode keeps its own static susceptibility constant, softening alone at fixed damping and stiffness cannot cause the rise. A nonuniform mode can yield a twofold increase in a specified example. Two excess relaxation measurements predict a third with no unknown amplitude in this model.

The mechanism is a conditional model test. There is no material-specific determination of the pairing channel or extraction of a gap from a measured relaxation curve. The constant total shift need not mean constant susceptibility for an individual mode.

When can a triplet spin collective mode give a rising ¹³⁹La relaxation rate while the NMR shifts remain nearly unchanged, and how can this be tested?

## Distinguish two collective channels

The La anomaly is a rise of $1/T_1$ itself, so the explicit thermal factor matters. A simple two-boson scattering explanation with temperature-independent spectrum and matrix elements cannot produce that rise. Its positive Golden Rule terms contain $n_B(E)[1+n_B(E+\omega)]$ and the reverse products, each increasing with temperature at fixed positive energies. A triplet component by itself therefore supplies no such prediction. The spin-wave literature below motivates considering a distinct channel, the low-frequency spectral weight of a damped spin orientation fluctuation.

Assume a transverse component of a triplet fluctuation with nonzero magnetic matrix element. Let its quadratic spatial kernel near a minimum at $Q$ be $m^2+c^2|q-Q|^2$, with linear dissipative term $-i\Gamma\omega$. The retarded spin response in the relaxational regime is

$$
\chi(q,\omega)=\frac{Z}{m^2+c^2|q-Q|^2-i\Gamma\omega}.
$$

Here $m^2\ge0$, $\Gamma,c,Z>0$. Dropping an inertial term requires $\omega^2\ll |m^2-i\Gamma\omega|$ in a normalization with unit inertial coefficient. Take $\hbar=k_B=1$, $\omega\ll T$. Assume a smooth, nonvanishing transverse La hyperfine form factor over the important wavevectors. Include powder averaging and equivalent minima in a positive factor $C$. This assumes common scalar dynamical parameters for contributing orientations, and a resolved magnetic relaxation channel. Write $R$ for the mode contribution after independent subtraction of other rates.

## Integral and its implications

The magnetic relaxation formula samples $T\int d^3q\,\Im\chi/\omega$ with this weight. Put $b=\Gamma|\omega|$ and

$$
L(m,b)=\Re\sqrt{m^2+i b}
=\sqrt{(m^2+\sqrt{m^4+b^2})/2}.
$$

Then

$$
R=\frac{CT Z\Gamma}{2\pi^2 c^3}
\int_0^\infty\frac{p^2\,dp}{(p^2+m^2)^2+b^2}
=\frac{CT Z\Gamma}{8\pi c^3 L(m,b)} .
$$

Factor the denominator into $p^2+m^2\pm i b$ and use the integral $\pi/[2(a+a^*)]$ for the product of inverse quadratic factors with numerator $p^2$ and roots specified by $a^2=m^2+i b$, $\Re a>0$. The error of extending an actual radial cutoff $P$ to infinity in the integral is at most $1/P$ since the tail is bounded by $p^{-2}$. The approximation requires $L\ll P$ and control of the background outside the mode region.

At fixed $Z,c,\Gamma$ a hardening mode fails even the sign test. At fixed frequency and $T_2<T_1$, softening gives at most

$$
\frac{R_2}{R_1}\le \frac{T_2}{T_1}\frac{L(m_1,b)}{\sqrt{b/2}} .
$$

In the quasi-static regime $b\ll m_2^2\le m_1^2$ one needs $m_2/m_1<T_2/T_1$ to leading order. For example $T_2/T_1=0.6$, $m_2/m_1=0.3$, $b/m_1^2=0.01$ give $R_2/R_1=1.997$. At $b/m_1^2=1$ the maximum over **all** softening is only 0.932. These numbers illustrate the criterion and are not fitted temperatures or rates.

The shift measures a different wavevector. For a uniform minimum and a separately constant static contribution $Z/m^2$, the rate at fixed $c,\Gamma$ scales as $T m^2/L$. At fixed $b$ the logarithmic derivative of $L$ with respect to $m$ is $m^2/\sqrt{m^4+b^2}\le1$. Thus $m^2/L$ decreases on softening, and the first example would instead give a ratio of 0.180. An uncompensated uniform pole of fixed residue would cause a large static change. A minimum away from zero can soften while the uniform response stays small, for instance when the stiffness cost at zero greatly exceeds $m^2$. Other possibilities include changing damping or intensity and compensating orbital and spin shifts. The almost constant powder shifts alone cannot separate them.

## A third frequency can falsify the model

At fixed temperature and common mode parameters take three positive frequencies. Put $r_i=\omega_i/\omega_1$, $z_i=[R(\omega_1)/R(\omega_i)]^2$ and $y=m^2/L(m,b_1)^2$. The square-root formula implies

$$
z_i^2-y z_i=(1-y)r_i^2,\qquad
y=\frac{r_2^2-z_2^2}{r_2^2-z_2}\in[0,1],\qquad
z_3=\frac{y+\sqrt{y^2+4(1-y)r_3^2}}2.
$$

For $r_i>1$ one must have $1\le z_i\le r_i$. Use separated frequencies to avoid an ill-conditioned inversion. A single local fluctuator with Lorentzian relaxation can fall much faster than this frequency envelope. Agreement is necessary and would not prove triplet pairing. When changing field also changes the superconducting or vortex state the identity need not apply. Control that change, resolve magnetic versus quadrupolar relaxation via transition-dependent recoveries, and compare with spin-1/2 carbon after correcting the different hyperfine form factors. A magnetic signal at both sites with compatible dynamics would constrain a purely La electric-field-gradient explanation. Determining $Z,\Gamma,m,c$ microscopically and separating vortex power remain open.

## Verification

Run python3 relaxation.py with SciPy. Direct radial integration checks the complex-root formula at twelve parameter pairs including a zero gap at finite frequency. The script evaluates the cooling ratios and reconstructs the third-frequency value from the first two at three different gaps.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 relaxation.py`.

## Sources

[Official statement for PC-3323](https://openrsi.foundation/openrsi-physics/commons/p/PC-003323/)

- [Potočnik et al., La₂C₃ NMR observations](https://doi.org/10.1103/PhysRevB.90.104507)
- [Review of noncentrosymmetric superconductivity, section on Y₂C₃ and La₂C₃](https://arxiv.org/abs/1609.05953)
- [Spin wave contribution to nuclear spin-lattice relaxation in triplet superconductors](https://arxiv.org/abs/cond-mat/0506548)
