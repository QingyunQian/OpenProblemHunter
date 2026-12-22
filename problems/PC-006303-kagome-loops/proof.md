# Resolving kagome loop currents by polarized diffraction

We answer [PC-6303](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6303) by deriving the compatible intensity region and a measurement that separates its components. The two reported intensities cannot identify a unique current texture. For straight nearest-neighbor bond loops we give a complete parametrization at the M satellites, including arbitrary superpositions. A four-reflection inversion, and a two-reflection test for the odd triangle channel alone, go beyond point moments at loop centers.

## 1. Data and convention

Use [Liège et al.](https://arxiv.org/abs/2407.14391), Tables I, III and IV and Eqs. (12), (14). For resolution-limited long-range order their working limits in mbarn are

$$
I(1/2,0,0)<0.10,\qquad I(1/2,1/2,0)\simeq0.25\pm0.11 .
$$

The second signal is tentative. Here is the absolute scale for a sum $B$ of **physical** loop moments (in Bohr magnetons), including the normalized face transforms over the four primitive cells. Let $F_N$ be the primitive nuclear amplitude in Liège et al., Eqs. (10)–(12) and Tables III–IV. The experimental input is the count ratio corrected for resolution, multiplied by $|F_N|^2$ in consistent units. At an integer reference reflection the four translated copies add in phase. The nuclear amplitude of the common repeat is therefore $4F_N$ (neglecting structural changes to the reference). For $N$ primitive cells of volume $V$, the common repeat gives the common prefactor $(N/4)/(4V)$. Thus the integrated reference remains $(N/V)|F_N|^2$ apart from flux and resolution. In magnetic scattering the single-moment amplitude is $r_0/2$ per Bohr magneton with $r_0^2=290$ mbarn. Dividing the two intensities gives

$$
\frac{I_{\rm mag}R_0(Q_N)}{I_B R_0(Q)} |F_N|^2
= \frac{(r_0/2)^2 |f|^2 P_\perp\sum_\alpha p_\alpha |B_\alpha|^2}
{|4F_N|^2}|F_N|^2
=72.5\,|f|^2 P_\perp\sum_\alpha p_\alpha |B_\alpha/4|^2\ {\rm mbarn}. \tag{1}
$$

The rounded count rows in Tables III and IV give limits 0.05969 and 0.09388 mbarn and estimates 0.23158 and 0.25980 mbarn respectively. For example the first second-star row gives $1000(10.1)(0.54)(3.6)/(77785\cdot1.09)$ mbarn.

Here $P_\perp=Q_\parallel^2/(Q_\parallel^2+Q_z^2)$ for a layer-normal moment with incident polarization along $Q$, and $p_\alpha$ are incoherent fractions. The spin scattering length and the repeat normalization are separate factors. The near-$0.014$ and $0.024\,\mu_B$ center-model scales inferred using the bare motif convention in the benchmark cannot also be used for our unaveraged sums in (1). We find no compensating factor of 16 in the reference. We retain the calibrated intensity inputs and revise our physical moment estimates. In the uniform limit four equal physical moments give one moment per formula unit, as required.

Take the quoted $|f|^2=0.95,0.85$ at the first and second points for a numerical comparison. For the finite loop model this is an explicit assumption of a common transverse smearing envelope in addition to the shape of each loop. A measured orbital envelope should replace it. We also give predictions divided by the envelope squared. The limits amount to rms amplitudes per primitive cell below $0.03810$ (rounded) and about $0.06369$ respectively at the central value. A different stacking or volume fraction rescales the inferred moments as described below.

## 2. A basis of currents and the neutron amplitude

Use direct axes meeting at $120^\circ$, fractional coordinates, and phase $\exp(2\pi i(Hx+Ky))$. Put a hexagon at the origin with cyclic vertices

$$
(1/2,0),(1/2,1/2),(0,1/2),(-1/2,0),(-1/2,-1/2),(0,-1/2).
$$

Use the triangle $U$ with vertices $(1/2,0),(1,1/2),(1/2,1/2)$ and its inverse $D=-U$. Translate these faces by the four integer $R$ in the supercell. Orient each boundary counterclockwise with signed current $I_P$ and moment $I_P\,{\cal A}_P$ in physical units. On common edges subtract the counterflow. This guarantees current conservation. The periodic kagome graph has 12 vertices, 24 bonds and 12 faces. Its conserved flow space has dimension $24-12+1=13$. The faces span 11 dimensions because the only dependence is a common circulation on all faces (the dual graph is connected). Excluding the two net winding currents gives exactly this span. In each nonzero M parity there are three independent real amplitudes. A zero-moment condition on the uniform sector is separate from Kirchhoff conservation.

For a thin wire, the planar current is the curl of a layer-normal magnetization density constant inside the face, zero outside. This follows from Stokes' theorem applied to a test field. Thus the transverse neutron amplitude from a face is its moment times the normalized area transform

$$
P(q)=\frac{1}{|P|}\int_P e^{ik\cdot r}\,d^2r,\qquad k=2\pi(H,K).
$$

The constant Jacobian of the fractional coordinates cancels. The divergence theorem gives an explicit expression with $d$ the edge displacement and $p$ its start,

$$
P(q)=\frac{\sum_{(p,d)}(k_xd_y-k_yd_x)e^{ik\cdot(p+d/2)}
\,\mathrm{sinc}(k\cdot d/2)}{i(k_x^2+k_y^2)|P|},
\quad\mathrm{sinc}(u)=\sin u/u .
$$

The denominator here uses the fractional-coordinate divergence calculation. Equation (1) uses physical reciprocal lengths. Write $h$ for the real hexagon transform and $a+ib$ for $U$; $D$ gives $a-ib$. For an arbitrary face moment array set $H_s,U_s,D_s$ equal to its three signed sums $\sum_R(-1)^{s\cdot R}m_P(R)$, where $s=(2H,2K)\bmod 2$. Define $X=H_s$, $Z=U_s+D_s$, $Y=U_s-D_s$. The result is

$$
B=hX+aZ+ibY,\qquad
\langle |B|^2\rangle=h^2\langle X^2\rangle+2ha\langle XZ\rangle+
a^2\langle Z^2\rangle+b^2\langle Y^2\rangle. \tag{2}
$$

Here and below brackets average over domains, after expressing each domain in the laboratory convention. Nonzero M parities are unconstrained by the common circulation redundancy. Conversely any such amplitudes can be synthesized by the inverse four-point sign transform setting uniform terms to zero. In the center approximation use $h=1$ and $a+ib=\exp[2\pi i(2H+K)/3]$.

## 3. Patterns compatible with the data

The full test for the two observations is to insert (2) for the respective parities into (1) and impose the two limits in Section 1. For mixtures the $X,Z$ second-moment matrix must be positive semidefinite and $\langle Y^2\rangle\ge0$. These conditions suffice within the model with unrestricted domain populations, since any such moments can be realized by a real random vector in each parity and the inverse sign transform. Single-domain $X,Z$ have a rank-at-most-one moment matrix. Other microscopic symmetries may impose extra constraints.

An important experimental detail is that $M_1=(1/2,0)$ and $M_2=(1/2,1/2)$ belong to **different** sign sectors. For same-sector comparison use $q_1=(1/2,-1/2)$ and $q_2=M_2$. One may use the reported $M_1$ bound at $q_1$ if the first star has equal intensities (e.g. equal rotated domains). Otherwise measure $q_1$ directly. With unrestricted anisotropy even a single hexagon stripe proportional to $(-1)^{R_1+R_2}$ is dark at the measured $M_1$ and bright at $M_2$. Claims ruling out all hexagon currents would be too strong. See also the broken-rotation context in [Feng et al.](https://arxiv.org/abs/2606.25251).

For equal rotated domains, in-phase stacking and the nominal $I_2$:

* A stripe of hexagon center moments $\pm m$ gives $I_1=72.5(0.95)m^2/3$, limiting $m$ to $0.06600\,\mu_B$. It would require $I_1/I_2=0.95/0.85>1$, inconsistent at the central value. Finite hexagon wires increase the ratio by $[h(q_1)/h(q_2)]^2\simeq6.61$. The reported order-$0.01\,\mu_B$ per V bound is model dependent. A moment per loop and an atomic assignment are different quantities.
* Equal-sign triangle pairs on a stripe, $U_R=D_R=m(-1)^{R_1+R_2}$, give $Z=8m$, $X=Y=0$ in the active domain. In the center model $|a_1|=1/2$, $|a_2|=1$. The inferred $m=0.05516\,\mu_B$ gives $I_1=0.06985$ mbarn. For actual straight wires $a_1=4/\pi-8/\pi^2$, $a_2=-8/\pi^2$. Thus $m=\sqrt{3I_2/(72.5\,|f_2|^2)}/(2|a_2|)$. This gives **$m=0.06805\,\mu_B$ and $I_1=0.09103$ mbarn**. Propagating only the endpoints $0.14,0.36$ of the tentative $I_2$ interval gives $0.05092$ to $0.08166\,\mu_B$ before applying the first-point cut. The wire ratio $0.36414$ also requires $I_2<0.275$ mbarn for $I_1<0.10$. Geometry matters even at the same moment scale.
* Another compatible distribution has equal up and down moments per cell, $m$ at one translation and $-m/3$ at the other three. Each nonzero parity then has $Z=8m/3$ up to sign. It gives the same ratio, with $m$ larger by $\sqrt3$ than the equal-domain stripe, about $0.09554$ for centers or $0.11787\,\mu_B$ for wires. These two patterns can give identical intensities on the entire M stars. Resolving domains or measuring correlations between different Fourier components is needed to tell them apart.
* An antisymmetric triangle pair alone has $Z=0$ and $b_2=0$, so it cannot produce the central signal. For triangle-only wires the two measurements bound $\sqrt{\langle Y^2\rangle/\langle Z^2\rangle}<0.180$ at nominal $I_2$, using $b_1=8/\pi^2$. With hexagons present, the real amplitude at $q_1$ can instead cancel at $X/Z=-a_1/h_1$, while $q_2$ remains bright. Hence weak currents and geometric suppression can coexist.

These conclusions condition on long-range order. The reported intensity errors do not establish a nonzero ordered moment.

## 4. A four-point inversion and a direct null test

Measure $q_1,q_2$ and two additional reflections $q_3=(3/2,-1/2)$ and $q_4=(3/2,-3/2)$ under the same domain conditions at $L=0$. They all select $s=(1,1)$. Define $J_j=16I_j/(72.5|f_j|^2)$ in the units of (1). The wire transforms are

| $j$ | $\pi^2 h$ | $\pi^2 a$ | $\pi^2 b$ |
|---|---:|---:|---:|
| 1 | $4(2+\pi)/3$ | $4(\pi-2)$ | $8$ |
| 2 | $8/3$ | $-8$ | $0$ |
| 3 | $-8/9$ | $8/3$ | $-16/3$ |
| 4 | $4(2-3\pi)/27$ | $-4(3\pi+2)/9$ | $-8/9$ |

Equation (2) has rows $(h^2,2ha,a^2,b^2)$. Its determinant in the listed order is $536870912/(6561\pi^{13})$, with numerical two-norm condition number about 9.06. Thus the four observed intensities recover all four accessible quadratic coefficients for this parity. In particular,

$$
\boxed{\ J_3-J_2/9=\frac{256}{9\pi^4}\langle Y^2\rangle\ge0.\ }
$$

The factor 16 in $J$ undoes the repeat average because $Y$ is a raw sum. This isolates the inversion-odd triangle power even in an arbitrary correlated hexagon background. A significant negative value would falsify the common-envelope straight-bond model, subject to resolution and stacking checks. At the nominal stripe fit the predicted $I_3/|f_3|^2$ is $0.03268$ mbarn for wires and $0.07353$ for centers. The corresponding fourth-point predictions are $0.11849$ and $0.29412$ mbarn. The inversion is for finite wire geometry. A center model has different rows. Repeat on rotated stars if orientation populations are unknown. Unpolarized intensities alone cannot fix global current reversal or the sign of $Y$ relative to the other real amplitudes.

## 5. Stacking

For a coherent $p$-layer repeat replace $B$ by $p^{-1}\sum_{j=0}^{p-1}B_j(q)e^{2\pi i Lj}$ at $pL$ integral, with each $B_j$ including the lateral registry phase. This normalization leaves identical integer-$L$ peaks unchanged. For a sign $\sigma=\pm1$ and translation $\delta$ between two layers the intensity multiplier is

$$
\frac{1+\sigma\cos(2\pi[L+q\cdot\delta])}{2}.
$$

Measure both $L=0,1/2$ at each reflection and correct for the transverse projector and the envelope. Their sum restores the single-layer power for this two-layer model. Their difference divided by their sum gives $\sigma\cos(2\pi q\cdot\delta)$ for a pure stack. Compare rotated parities to distinguish translation from reversal. A doubled stack with exact sign reversal and no shift would be dark at $L=0$. Quarter-integer scans test four-layer repeats. In a disordered stack replace squared coherent sums by the Fourier series of layer correlations and integrate the diffuse weight as well as fitting peak widths. Absolutes inferred assuming narrow 3D peaks cannot then be applied without resolution convolution.

The [calculation](verify.py) checks edge integration against independent area quadrature and obtains the determinant and null test by exact symbolic integration. The experimental motivation and the tentative status are reviewed in [Bounoua et al.](https://arxiv.org/abs/2602.17311).
