# Comparing zero-temperature coefficients

Use positive magnitudes, relative velocity $v$, physical separation $a$ and angular frequencies. The comparison is of the cubic coefficients under the order of limits in [the proof](proof.md).

## Plate phase space

With $K=k_x>0$ and both signs of $k_y$, the prefactor multiplying $K\,d^2k\,d\omega$ times the product of losses, propagation and round trips is $4\hbar/(2\pi)^3=\hbar/(2\pi^3)$. The two positive port frequencies sum to $Kv$. The full plane with $|K|$ has half this prefactor. The first quadrant has twice it. These three forms describe the same pair count.

In [Høye and Brevik](https://arxiv.org/pdf/1403.6635) use the convolution in (64), with both positive energies, in (65), dividing dissipated energy per area by $2\tau v$. The support is $0<\omega_1<|\omega_v|$ even if a lower limit in (65) is read as negative infinity. The full-plane factor is $\hbar/(4\pi^3)$ for the single traversal. Set the round-trip denominator to one to compare. The historical alternative prefactors discussed by (66) do not supply a further degeneracy. In [Volokitin and Persson](https://arxiv.org/pdf/0807.1004) use $n(-x)=-1-n(x)$ and the odd imaginary part in (22). At zero temperature only the anomalous interval survives and reflection of $k_y$ gives the quadrant factor $\hbar/\pi^3$ of (23).

## Magnetic losses

For the TE term the frequency integral gives $(Kv)^3/6$. Strip $\hbar v^3(\mu_0\sigma)^2$. The remaining coefficient is
$$
\frac{1}{2\pi^3}\frac1{16}\frac16\frac{3\pi}8
\int_0^\infty k e^{-2ak}dk=\frac1{2048\pi^2 a^2}.
$$
Here $\mu_0\sigma=\omega_p^2/(\nu c^2)$ in SI. [Dedkov](https://www.mdpi.com/2624-8174/6/1/2), (20), second expression divided by $V$, gives $1/(8192\pi^2 a^2)$ instead.

To locate the factor, use that paper's $t=\omega/\nu$, $y\simeq kc/\omega_p$, $\lambda=\omega_p a/c$, $\zeta=v\omega_p/(\nu c)$, $b=\zeta y\cos\varphi$ and $K_D=\hbar\nu^2(\omega_p/c)^2/(2\pi^3)$, taking the quantum of action as in (20). Equation (15) gives $D\sim4y^2 e^{\lambda y}$ at fixed $y$. The small quantity printed for the squared modulus in (19) is its reciprocal. Thus the signed ratio in (18) is $-t(b-t)e^{-2\lambda y}/(64y^6)$ to leading order. Its integral with $2K_D\zeta y^4\cos\varphi$ indeed gives the power in (20), $-\pi K_D\zeta^4/(4096\lambda^2)$.

The difference enters **before** this expansion. With $r_j=(y-w_j)/(y+w_j)$,
$$
\frac{e^{-2\lambda y}\Im r_1\Im r_2}{|1-r_1 r_2 e^{-2\lambda y}|^2}
=\frac{4y^2\Im w_1\Im w_2}{|D|^2}.
$$
Use the signed second frequency here. The quadrant measure $\hbar v k^2\,dk\,d\omega\cos\varphi/\pi^3$ therefore gives $8K_D\zeta y^4\cos\varphi$ multiplying the signed ratio in (18). The printed multiplier is $2K_D\zeta y^4\cos\varphi$. This accounts for four with identical angular domains.

## Dipole and equilibrium replacement

For [2501.17793v2](https://arxiv.org/pdf/2501.17793v2), compare the opening induced and intrinsic formulas (1) and (3) at weak static dressing. Convert rationalized polarizability and conductivity to $\alpha_0/\epsilon_0,\sigma/\epsilon_0$ and restore $\hbar$. In units $\hbar v^3\alpha_0^2\rho^2/[\pi^3(2a)^{10}]$, (1) gives $135/2$. The two surface ports here have independent rest-frame vacuum inputs and a shared moving susceptibility. The squared creation vertex contains $(\cos\phi-1)^2$ and the pair momentum is the sum. Its even and interference pieces give $63-45=18$. Dropping just the interference term gives 63.

A separate equilibrium closure would collapse the second port onto zero parallel momentum and use the static surface-induced polarizability loss slope $\alpha_0^2 R_0\,\mathrm{diag}(1/2,1/2,1)$. Contracting with the first polarization gives $3\alpha_0^2 R_0/2$. The one-port formula then gives $3\alpha_0^2R_4R_0/(32\pi)$, or $135/4$ in these units. The printed (1) is twice this result. The equilibrium substitution changes the noise model and by itself does not give (1).

For an independent intrinsic bath the coefficient divided by $\hbar v^3$ is $45\rho\,\alpha'_I(0)/[\pi^2(2a)^7]$. The sphere factor $(\epsilon-1)/(\epsilon+2)$ gives $\alpha'_I(0)=3\epsilon_0\alpha_0/\sigma'$. Thus the multiplier of $\epsilon_0\alpha_0/(\pi^2\sigma\sigma'a^7)$ is $135/128$, against $135/64$ in (3). A common doubling of the single-port pair count would give both printed values under the equilibrium substitution. The full-to-half-plane change above leaves the count invariant. These are comparisons of the displayed coefficients, without inferring the authors' intermediate conventions.

## Dilute Lorentz limit

Write $A,B$ for the imaginary polarizabilities of a medium atom and the probe, with $A'(0)=\alpha_{A0}\gamma_A/\omega_A^2$ and likewise for $B$. For density $N$, $\epsilon_r=1+N\alpha_A/\epsilon_0+O(N^2)$, hence $r'_I(0)=NA'(0)/(2\epsilon_0)$ to first order. Replace $\rho$ by $NA'(0)/(4\epsilon_0^2)$ in the electric loss. Dressing alters the leading intrinsic term only at second order in density, as does the induced contribution. In units $\hbar Nv^3 A'(0)B'(0)/(\pi^2\epsilon_0^2a^7)$ this gives $45/512$.

Compare [Microscopic Quantum Friction v1](https://arxiv.org/pdf/2601.13265v1) by formula to avoid numbering differences. The integrated $21\pi\Lambda^{(3)}/[64(4\pi\epsilon_0)^2]$ expression with supplement (51) gives magnitude $21/1024$. There are two independent checks.

1. From supplemental (44) the stated zero-temperature noise is $2\,\mathrm{sgn}(\omega)B(\omega)$. The 2 is absent in (45). For decaying Lorentz response,
$\int_0^\infty (A^{(3)}B+B^{(3)}A)d\omega=[A''B-A'B'+AB'']_0^\infty=A'(0)B'(0)$.
Using that noise in (44) yields $-2A'(0)B'(0)/\pi$.
2. The spatial contraction in the cubic term of main-text (5) integrates by parts laterally from $\partial_x G:\partial_x^3 G$ to $-\|\partial_x^2G\|_F^2$ under the integral. The Coulomb dyadic in lateral Fourier variables has squared norm $k^2e^{-2kz}/\epsilon_0^2$ since the polarization has squared length two. Thus
$$
\int d^2R\,\|\partial_x^2 G\|_F^2
=\frac{3}{16\pi\epsilon_0^2}\frac{7!}{(2z)^8}
=\frac{945}{256\pi\epsilon_0^2 z^8}.
$$
Integrating from $z=a$ to infinity gives $135/(256\pi\epsilon_0^2 a^7)$. With the Taylor prefactor $1/12$ and even keeping the printed (51), the dimensionless number is $45/1024$, a ratio $15/7$.

Together these give $2(15/7)=30/7$. The [independent real-space check](coefficients.py) differentiates all nine Cartesian entries before exact angular and radial integration.
