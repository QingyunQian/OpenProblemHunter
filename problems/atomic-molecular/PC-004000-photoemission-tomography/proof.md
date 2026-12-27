# Photoionization as a readout of a symmetric photon state

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

We use a hydrogen atom initially in $1s$ and two transverse polarizations of the same ionizing wavepacket. In a specified single-absorption model the normalized channel is independent of the radial matrix element. Coincidences of a very coarse photoelectron detector with polarimetry of the surviving light are informationally complete on every fixed number sector $N\ge2$. The photoelectron detector alone misses even a component of the first-order polarization. There is a direct witness of matter–light entanglement requiring only two electron scores.

## 1. Model and joint state during the pulse

Use nonrelativistic hydrogen in the electric dipole approximation. Let $\mathbf P=\mathbf p_e+\mathbf p_p$ and $\mathbf p=\mu(\mathbf p_e/m_e-\mathbf p_p/m_p)$, with $\mu$ the reduced mass. Equivalently $\mathbf p_e=(m_e/M)\mathbf P+\mathbf p$, $\mathbf p_p=(m_p/M)\mathbf P-\mathbf p$, $M=m_e+m_p$. Center-of-mass motion factors out with its prepared free wavefunction $g_t(\mathbf P)$. This neglects photon momentum and spin. Measure the relative direction from both momenta, or use a source with negligible center-of-mass spread.

Specify a rotating-wave, projected model. Keep $1s$, a continuum band $B$ of positive relative momenta $k=|\mathbf p|$ with nonvanishing ionization strength, and the two pulse modes $x,y$ propagating along $z$. Only the ground–continuum dipole coupling and its adjoint are retained. Their common positive-frequency field envelope per photon is $\mathcal E(t)$ including the carrier above threshold. In a continuum convention with radial measure $k^2dk$, write
\[
 f_t(k)=-d(k)\mathcal E(t)\exp(i[k^2/(2\mu)-E_{1s}]t/\hbar)/\hbar,\qquad
 u_j(\hat p)=\sqrt{3/(4\pi)}\,\hat p_j.
\]
Here the measure is for momentum, with any normalization factors absorbed in $d$. By rotations, the vector dipole matrix element out of a scalar state must point along $\hat p$. Thus one complex scalar (including the outgoing Coulomb phase) suffices. The $u_j$ are orthonormal. The pulse, band and radial response can be fixed by a one-photon calibration. We require $\int \|f_t\|_2dt<\infty$.

The input is an arbitrary density matrix $\rho$ on $\mathrm{Sym}^N(\mathbb C^2)$. Define $|j\rangle$ to be the angular wave $u_j$ and
\[
 V=\frac{|x\rangle a_x+|y\rangle a_y}{\sqrt N}.
\]
The photon number identity gives $V^\dagger V=I$. On a normalized occupation ket with $l$ photons polarized along $x$, the two amplitudes are $\sqrt{l/N}$ and $\sqrt{(N-l)/N}$, with the corresponding occupation reduced by one. This is exactly the inclusion of the symmetric tensor power into one marked slot and $N-1$ symmetric slots.

In the interaction picture the off-diagonal block of $H_I/\hbar$ from ground to continuum is $\sqrt N |f_t\rangle\otimes V$ and the reverse block is its adjoint. Starting from a pure input $\psi$, the state apart from center-of-mass motion is
\[
 b_t|1s\rangle\psi+|h_t\rangle\otimes V\psi,\qquad
 i\dot b_t=\sqrt N\langle f_t,h_t\rangle,\quad i\dot h_t=\sqrt N f_t b_t,
 \qquad (b_{-\infty},h_{-\infty})=(1,0).
\]
Indeed the reverse block preserves the incident vector. This proves the assertion to all orders **within this projection**. Extend by linearity, including the cross blocks of the density matrix. For mixed input the continuum block is $|h_t\rangle\langle h_t|\otimes V\rho V^\dagger$. The yield $q_t=\|h_t\|^2$ is polarization independent. In the weak regime put $R=\sqrt N\int_{-\infty}^t\|f_s\|_2ds$. The first term $h^{(1)}_t=-i\sqrt N\int^t f_sds$ has vector error at most $e^R R^3/6$ by the odd Dyson tail. Thus the leading yield is $N$ times its one-photon value, with absolute error at most $2R e^R R^3/6+(e^R R^3/6)^2$.

Write $\sigma=\mathrm{Tr}_{2,\ldots,N}\rho=(I+s_xX+s_yY+s_zZ)/2$ in the linear $x,y$ basis. The differential probability with respect to $d^3P\,k^2dk\,d\Omega$ is
\[
 |g_t(\mathbf P)|^2 |h_t(k)|^2 \frac{3\sin^2\theta}{8\pi}
       (1+s_z\cos 2\phi+s_x\sin 2\phi).
\]
It gives the joint recoil law by the unit-Jacobian change of variables above. This is a continuum projection at time $t$, or an outgoing measurement for a pulse switched off there. It is informative whenever $q_t>0$. All matter-only continuum measurements depend at most on $\sigma$. In particular an angular intensity loses $s_y$, and the circular states of opposite helicities give identical histograms.

## 2. Recovering the input from coincidences

Condition on ionization. Integrating over $\theta$ gives the azimuth effect
\[
 F_\phi\,d\phi=\frac{I+Z\cos(2\phi)+X\sin(2\phi)}{2\pi}\,d\phi .
\]
The two signs of $\cos 2\phi,\sin 2\phi$ suffice as the entire detector output. Multiplying either sign by $\pi/2$ estimates the corresponding Pauli operator, including in coincidence with any light observable. This follows by integrating the absolute sinusoid, of mean $2/\pi$, and using orthogonality to the other sinusoid under reflection. Dark angles of measure zero need no assignment.

On the residual $m=N-1$ photons use polarization measurements. For instance distribute the single spatial input into $m$ equally weighted ports with a polarization-independent splitter and retain one count in each port. The success probability $m!/m^m$ follows from the multinomial expansion and is independent of polarization, and the conditional polarization vector is precisely the symmetric $m$-slot vector. Prove it first on powers $v^{\otimes m}$ and extend by linearity with the same amplitude. Independent Pauli analyzers in the ports therefore give any required product moment. This scheme is a finite tomography prescription with no efficiency claim.

A Pauli word with at least one $I,X,Z$ can be permuted to have it first, since the input is symmetric. Use the corresponding score $1$, or one of the two signed scores, in coincidence with the rest. For the sole outstanding word use
\[
 \langle Y^{\otimes N}\rangle=
 \langle (II-XX-ZZ)\otimes Y^{\otimes(N-2)}\rangle .
\]
Indeed $II+XX+YY+ZZ$ is twice swap, equal to twice identity on the first two symmetric slots. This completes the Pauli expansion despite the missing helicity channel. For $N=1$ the missing component is genuinely lost in this readout.

For two candidate symmetric states whose conditional data have total variation distance at most $\delta$ at every setting, the first group of moments differs by at most $\pi\delta$ and the last by $(2+2\pi)\delta$. Pauli orthogonality and the support rank give the trace-distance bound
\[
 \tfrac12\|\rho-\rho'\|_1\le
 \tfrac12\sqrt{(N+1)2^{-N}[(4^N-1)\pi^2+(2+2\pi)^2]}\ \delta .
\]
This loose stability estimate is on normalized coincidence data. Low yield and postselection cost real events.

## 3. Entanglement criterion and direct measurement

The state $V\rho V^\dagger$ is separable across matter versus light **if and only if** $\rho$ is a probability mixture of $|v\rangle^{\otimes N}$ powers. One implication follows from $V$ on powers. In any separable decomposition into pure products every product must be in the symmetric support by positivity. If its marked slot is $v$, symmetry makes every other one-slot marginal the same pure state, forcing the whole product to be $v^{\otimes N}$. This classifies exactly when the heralded channel converts polarization correlations into entanglement across the new cut.

For a more economical experiment put $a=x^{\otimes N}$, $b=y^{\otimes N}$ and take
\[
 \rho=p|a\rangle\langle a|+(1-p)|b\rangle\langle b|
       +c|a\rangle\langle b|+\bar c|b\rangle\langle a|,
 \qquad |c|^2\le p(1-p).
\]
The angular histogram depends on $2p-1$ and is blind to $c$. The two residual logical states $A,B$ are the all-$x$ and all-$y$ powers of length $m$. Partial transposition gives nonzero-sector eigenvalues $p,1-p,|c|,-|c|$, hence negativity $|c|$. Use residual logical operators
$Z_L=|A\rangle\langle A|-|B\rangle\langle B|$ and
$X_{L,\chi}=e^{i\chi}|A\rangle\langle B|+e^{-i\chi}|B\rangle\langle A|$, both zero outside this code. Their moments can be assembled by the port measurements above by expanding $|x\rangle\langle y|=(X+iY)/2$. Then
\[
 W_\chi=\langle Z Z_L\rangle+\langle X X_{L,\chi}\rangle
       =1+2\operatorname{Re}(c e^{-i\chi}).
\]
The first operator in each product acts on the relative angular state. Two phases recover both quadratures. Every separable state in the calibrated angular qubit times the full light space satisfies $W_\chi\le1$ by Cauchy–Schwarz on the two local Bloch components and convexity. The logical pair has norm of its mean vector at most the population in its code. A balanced coherent superposition has optimum score two. Its incoherent mixture gives one with exactly the same recoil law. A phase can be chosen on separate pilot data.

By contrast a coherent optical pulse with mode amplitudes $\alpha v$ gives a product of the angular ket $v$ and the original coherent light at first order, because annihilation acts by a scalar. The leading yield at $|\alpha|^2=N$ agrees, and any number-resolved polarization power also remains separable under the exact projected transfer. Transferring an entangled few-photon input is distinct from generating entanglement from a classical pulse.

A polarization-independent survival probability $\tau$ per residual photon gives the extra success factor $\tau^m$ for complete collection. At fixed $N$ the successful loss map is proportional to the identity. At $N=2$ the port step is trivial. For example $p=c=1/2$ gives $W_0=2$ for the detected pairs and $2\tau$ if missing light is scored zero per ionization. This latter value still exceeds one for $\tau>1/2$ under a common calibrated erasure channel. No loophole-free claim is made. The proof requires matched temporal modes, calibrated angular response, a single radial channel per polarization and the stated truncation. Additional electronic channels, counter-rotating terms, propagation, and dark counts require separate error budgets.
