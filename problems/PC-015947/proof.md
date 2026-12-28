# Finite optical-port gain and a one-pole fit in a driven annular box

The frequency inequalities are imposed. All ten nonempty bands start at the first grid point above the gap and four reach the upper cut. All six empty rows have mΩ below the gap. Only the optical powers, counter-rotation comparison and signed loss inside this mask are computed. The other six nonempty upper edges reflect response tests within this finite box.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10420#issuecomment-8120997108) reports that moving the wall to R + 41 at fixed spacing raises the maximum to 7.52, shortens the example band to 0.11–0.65 and changes median errors to about 0.56 and 0.52 rad. Moving the port to R + 9 instead lowers the 5.29 peak to about 2.7. Mesh checks below hold both locations fixed.

This is a numerical answer for a finite, externally probed family. I use an optical port, so that the reflection is flux normalized even though the polaritons decay. Frequencies are relative to the pump and damping rates are amplitude half widths. [The full map](trace/check.txt) includes all 16 positive-$m$ rows. The code also solves the opposite channels.

## Stationary background and linearization

Use $\hbar=M=gn=1$, unit density, radii $R-5<r<R+11$, and fixed boundary fields (Dirichlet fluctuations). Set
$$
d=\sqrt{1+g_{\rm gap}^2}-1,\quad c=\sqrt{1+d},\quad
S=L\theta-cR\log r,\quad v_r=-cR/r.
$$
Take the rotating-frame Gross–Pitaevskii equation with kinetic term $-\nabla^2/2$, cubic coefficient one, potential including detuning $d-1-|\nabla S|^2/2$, damping $-iK$ and a coherent source. In the frame rotated by $e^{iS}$, $K$ is the positive operator below. Choose the source in that frame as $-d+iK1$. Since $\Delta S=0$ in the annulus this makes the constant unit solution exact. In the physical frame multiply the source by $e^{iS}$ and conjugate the loss operator accordingly. This explicitly engineers the pump and static radial potential. A mode-selective external coupler is part of the model.

In local plane-wave approximation the dispersion is $(\omega-\mathbf v\cdot\mathbf k)^2=g_{\rm gap}^2+c^2k^2+k^4/4$ before loss. The acoustic horizon defined by the coefficient of $k^2$ lies at $R$, with $\kappa=\partial_r(c+v_r)|_R=c/R$ and $\Omega=L/R^2$. For a massive mode this hydrodynamic horizon is not a frequency-independent turning point. Scan $R=9,13$, $L=7,22$, $g_{\rm gap}=0.10,0.35$. Circulation is integer so the three physical controls form a nonrectangular grid.

After multiplying the radial functions by $\sqrt r$ the retarded BdG matrix in the $(m,-m)$ pair is
$$
M_m=\begin{pmatrix}H_m+W_m-iK&1\\-1&-H_m+W_m-iK\end{pmatrix},
\qquad H_m=-\tfrac12\partial_r^2+{m^2-1/4\over2r^2}+1+d,
$$
$$
W_m={mL\over r^2}-i(v_r\partial_r+v_r'/2),\quad
K=K_0+0.20|p\rangle\langle p|,\qquad K_0=0.035+0.55e^{-(r-R+5)/1.2}.
$$
Here $p$ is the unit Gaussian amplitude $\propto e^{-(r-R-7)^2/2}$ in the transformed measure $dr$. The diagonal absorber is strongest at the drain. Apply the same radial coupling to each angular harmonic. The off-diagonal signs follow by conjugating the negative-$m$ equation. The implementation uses centered differences and the Hermitian anticommutator for drift, including at the end sites.

## Measurement and bands

With $b=(p,0)$, take $U=(u,v)=(\omega-M_m)^{-1}b$ and $r_m=1-0.4i b^\dagger U$. The normalized internal response has the additional drive factor $\sqrt{0.4}$. The eigenvalues are poles of the finite box with its coupler and no incoming drive. The port amplitude is not an asymptotic incoming-to-outgoing flow amplitude. Use the first return value of `data` in the program to obtain the entire spectrum. The output table selects a relevant pole by complex-amplitude fitting below. The computed sectors $m=\pm2,\pm4$ have no growing pole. I do not assume stability of untested angular sectors.

The signed balance, obtained by multiplying the resolvent equation by the BdG metric, is
$$
|r_m|^2-0.16|p^\dagger v|^2+0.8\int K_0(|u|^2-|v|^2)dr=1 .
$$
For each positive $m$ I report both the raw gain set and a conservative rotation-selected band. For the latter require $g_{\rm gap}<\omega<m\Omega$, $|r_m|^2>\max(1,|r_{-m}|^2)$ and negative integrated signed loss inside $R$. This last criterion directly tests net removal of negative norm in the interior. Optical idler production alone can give gain without it. The selected band is an operational superradiance diagnostic, not a decomposition into unique microscopic sources. Frequencies sample 0.01 through 1.50 in steps of 0.01, inclusive. Dashes mean empty on the grid. No interpolation across unresolved narrow features is implied.

## One-pole coherent transfer test

Test the coherent transfer of a Gaussian two-mode amplifier with vacuum idler, a passive split and $m$-dependent rotation/recombination, a single light-ring resonance represented by a damped mode, and greybody attenuation. In particular the prompt and filtered amplitudes can be modeled as
$$
r_{\rm fit}=1+C e^{i\omega\tau}{-\Im z\over i(z-\omega)} .
$$
This is realizable: split the amplified signal equally, send one arm through the passive filter, phase and delay, recombine with angle $\theta$ and attenuate by $\sqrt\eta$. Set $\tan\theta=|C|$, $\cosh s=\sqrt{2/\eta}/\cos\theta$ for squeeze parameter $s$ and take the path phase $\arg C$. Ancillary vacuum ports complete the passive maps. Thus even ideal coherent data cannot separately identify a squeezer strength and greybody efficiency. This tests the one-pole transfer hypothesis, not a claim that a particular BdG pole has a ray-optics origin or that the circuit fits spontaneous quantum noise.

Use alternate samples starting at 0.01 for training. For every computed pole with $-0.2<\Re z<1.8$ and every delay $0,0.5,\ldots,8$, project $r-1$ on the complex filter by least squares. Keep the lowest training error. On the held-out samples report $\|r-r_{\rm fit}\|_2/\|r\|_2$, rms wrapped phase error in radians and the same relative amplitude error for prompt alone.

## Findings and accuracy

* For $R=9,L=22,g_{\rm gap}=0.1,m=4$ the selected band is 0.11–0.86 with peak power ratio 3.83 and fitted pole $0.72239-0.16938i$. At $R=9,L=7,g_{\rm gap}=0.35,m=4$ raw optical gain remains but the selected band disappears. The largest selected gain in the table is 5.29 at $R=13,L=22,g_{\rm gap}=0.10,m=2$.
* The one-pole model beats prompt alone but the median held-out error is 0.468 in relative complex amplitude and 0.323 rad in phase. The preferred delay hits the zero boundary. Even freely fitting the effective gain fails to make this a precise single-resonance description.
* Use 200 interior nodes and repeat on 100. Across the map the largest changes are 0.067 in complex reflection and 0.015 in nearest pole distance. The strict mask changes by at most one sample per row. In the first example above 320 nodes give the same sampled band and move the pole by less than 0.00005. Treat printed digits as reproduction aids. These mesh tests are empirical, not certified interval enclosures.
* Direct linear solves at four frequencies independently check the modal expansion. The 200-node balance and solve errors are below $3\cdot10^{-12}$. The file `trace/check.txt` gives the control coordinates, pole, fit coefficients, errors, bands, peak strict gain and mesh diagnostics in that order. The `max` and `median` rows summarize mesh reflection drift, pole drift, mask mismatch count, balance/solve error, two fit errors, prompt error and largest pole imaginary part.

For a reproducible single-thread run set `OPENBLAS_NUM_THREADS=1` and `OMP_NUM_THREADS=1`. See [the problem background](https://arxiv.org/abs/2512.14194) for the optical analogy. These predictions refer to this specified pump, drain, boundaries and coupler.
