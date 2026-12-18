# A bounded terahertz quadrature witness of correlated charge order (Partial Result)

This is a **partial result**: the witness and finite-pulse error bound are derived for an **effective transverse-field Ising dimer model coupled to a single cavity mode with no cavity leakage during loading and a calibrated coupling envelope**, rather than a full microscopic model or experimental protocol on a real correlated solid. Consider a solid of equivalent polar dimers, one active electron per unit. The two localized charge configurations have opposite dipoles, represented by $Z_j=\pm1$. In units $\hbar=1$ take
$$
H_s=-J\sum_{\langle ij\rangle}Z_iZ_j-h\sum_j X_j,\qquad m=N^{-1}\sum_j Z_j .
$$
A ferroelectric Ising interaction favors charge alignment. The transverse tunnelling term makes the dipole an optical transition operator. Use a sample within a uniform electric antinode and a gated coupling to a single terahertz cavity mode. For instance a switchable effective transition dipole gives the pulse Hamiltonian
$$
H(t)=H_s+\omega a^\dagger a+g(t)(a+a^\dagger)m+D(t)m^2 .
$$
The real coupling includes the collective factor from the number of dimers. A self-polarization term is allowed. Start decoupled, in cavity vacuum and a reproducibly prepared charge state. Use a closed loading interval $[0,T]$, then switch off coupling, release the mode and measure its matched temporal quadrature. The design assumes control of the coupling envelope and a calibrated release. It is a theoretical measurement proposal.

## Observable and exact finite-pulse error

In the rotating frame the oscillator equation integrates to
$$
a(T)e^{i\omega T}=a(0)-i\int_0^T e^{i\omega s}g(s)m(s)\,ds .
$$
Choose homodyne phase for the displacement and include release and detection efficiency $\eta$ as vacuum attenuation. For a single Markov output with amplitude rate $\kappa$ the normalized release envelope is $\sqrt{2\kappa} e^{-\kappa t}$ up to the carrier. Integrating the free input-output equation gives the initial cavity mode in this envelope up to phase. Thus the measured quadrature in vacuum-variance $1/2$ units is
$$
Y=X_v+\int_0^T f(s)m(s)\,ds,\qquad
f(s)=\sqrt{2\eta}\,g(s)\cos(\omega s-\phi).
$$
Here $X_v$ is a vacuum quadrature at the input, commuting with $m(0)$. Select $c=\int f>0$. Charge motion during readout is bounded even with strong back-action, because the interaction commutes with $m$. The full Heisenberg derivative has norm $\|i[H_s,m]\|\le 2|h|$, so
$$
\|Y-X_v-cm(0)\|\le b=2|h|\int_0^T s |f(s)|\,ds .
$$
No independence between the evolved dipoles and field is needed. This bounded difference and the Duhamel inequality for unitaries imply
$$
\left|e^{u^2/4}E[e^{iuY}]-\langle e^{iucm}\rangle\right|
\le |u|b\,e^{u^2/4}.
$$
If $h=0$ this exactly reads the characteristic function of the full charge-order distribution, including any incoherent domain mixture. For nonzero $h$ it gives a finite-motion certificate without an expansion in the coupling.

## A directly estimable order interval

Set $u=1/c$, $A=e^{1/(4c^2)}$ and estimate $F=1-A E\cos(Y/c)$. For $n$ independent runs, except with probability $\alpha$, put
$$
\Delta=A\left(b/c+\sqrt{2\log(2/\alpha)/n}\right).
$$
The first term is dynamical bias, the second Hoeffding for a bounded score. Since $(11/24)x^2\le 1-\cos x\le x^2/2$ for $|x|\le1$, the experiment reports
$$
2(\widehat F-\Delta)\le \langle m^2\rangle
=\frac1{N^2}\sum_{ij}\langle Z_i Z_j\rangle
\le \frac{24}{11}(\widehat F+\Delta)
$$
intersected with $[0,1]$. This is a zero-momentum charge structure factor divided by system size in the usual per-site convention. For a symmetric preparation the mean field vanishes by the joint flip $Z\mapsto-Z$, $a\mapsto-a$. The witness still distinguishes order-one aligned-domain fluctuations from short-range correlations with bounded per-site absolute correlation sum, which give $O(1/N)$. Finite-size measurements alone do not prove a thermodynamic transition. The witness does not distinguish a coherent cat from a classical domain mixture.

## Concrete separation, physical parameter scale, and idealized gating assumption

Use $c=1$, $f\ge0$, $2|h|T\le0.02$, $n=20000$ and $\alpha=0.01$. Such $f$ uses an idealized coupling envelope active for shorter than half a carrier period centered at $\cos(\omega s - \phi) \approx 1$, scaled to calibrated area $c=1$. Then $\Delta<0.057$. For the equally weighted two fully aligned orientations $\langle m^2\rangle=1$, hence $\widehat F\ge11/24-0.057$. For an uncorrelated symmetric state with $N\ge100$, $\widehat F\le 1/200+0.057$. A cut at 0.2 distinguishes them at the specified confidence although both give the same zero field mean. The same inequalities apply to states measured after a pump or quench, with the order defined at pulse start. Excess technical noise must be calibrated or separately bounded. No claim of experimental realization is made.

**Order-of-magnitude physical consistency (effective model):** For a $\nu = \omega/(2\pi) = 1\,\mathrm{THz}$ cavity mode ($\omega = 2\pi\times 10^{12}\,\mathrm{rad/s}$), half a carrier period is $T = \pi/\omega = 0.50\,\mathrm{ps}$. Assuming output/detection efficiency $\eta = 0.5$ and a half-cycle envelope $g(s) = g_{\max}$ of duration $T = \pi/\omega$ with $\phi = \pi/2$, the area $c = \int_0^T \sqrt{2\eta}\,g(s)\cos(\omega s - \phi)\,ds = 2 g_{\max}/\omega = 1$ requires collective coupling $g_{\max} = \omega/2 \approx 3.14\times 10^{12}\,\mathrm{rad/s}$ (so $\Omega_R \sim 0.5\,\omega$, deep-strong-coupling normalized rate). Taking a representative permanent organic-dimer electric dipole $d_0 \approx e\cdot 3\,\text{\AA} \approx 4.8\times 10^{-29}\,\mathrm{C\cdot m}$ ($14.4\,\mathrm{D}$) in a subwavelength THz cavity of effective mode volume $V_{\mathrm{eff}} = 10^{-15}\,\mathrm{m}^3$ and dielectric constant $\varepsilon_r = 4$, the single-dimer vacuum coupling is $g_1 = d_0\sqrt{\omega/(2\varepsilon_0\varepsilon_r\hbar V_{\mathrm{eff}})} \approx 4.4\times 10^7\,\mathrm{rad/s}$, so $N_{\mathrm{dimer}} \approx 7.1\times 10^4$ aligned dimers suffice for $g_{\max} = N_{\mathrm{dimer}} g_1 \sim 0.5\,\omega$ (occupying sample volume $\sim 7\times 10^{-23}\,\mathrm{m}^3$, filling fraction $\sim 7\times 10^{-8}$ at $1\,\mathrm{nm}^3$ per dimer, consistent with a subwavelength sample inside a uniform antinode). Meanwhile, at $T = 0.50\,\mathrm{ps}$, $2|h|T \le 0.02$ requires $|h| \le 2.0\times 10^{10}\,\mathrm{rad/s}$ ($\hbar|h| \le 13\,\mu\mathrm{eV}$, or $\approx 3.2\,\mathrm{GHz}$), restricting the concrete $2|h|T \le 0.02$ separation to deeply localized / heavy-polaron dimer barriers rather than bare $10\text{–}100\,\mathrm{meV}$ intra-dimer hopping.

**Idealized sub-cycle gating assumption:** Static permanent dimer dipoles do not naturally switch their direct cavity coupling $g(t)$ on and off within $0.5\,\mathrm{ps}$. The sub-half-cycle gate in the concrete $c=1, 2|h|T\le 0.02$ example is therefore an **idealized model assumption** (e.g., an instantaneous effective Raman/photonic-cavity coupler with zero loading leakage, no higher-mode excitation, and no switch-induced dynamical-Casimir photon generation) on which the concrete bound depends; experimentally realizing such sub-cycle nondestructive dipole-cavity switching in a correlated solid remains an open hardware challenge. (Alternatively, carrier-modulated coupling $g(t)=g_0\cos(\omega t - \phi)$ over a longer pulse $T \gg 2\pi/\omega$ preserves $f(s)\ge 0$ without sub-cycle switching, but requires proportionally smaller tunneling $\hbar|h|\le 0.01\hbar/T$ to keep $b$ small.)
