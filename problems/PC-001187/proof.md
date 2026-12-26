# Revival law for a linear rotor with orientation dependent scattering

## Inputs and units

Put $u=\hbar t/I$, $b=\beta\hbar^2/(2I)$, $a=\beta V_0>0$, $C(x)=(x\cdot e_z)^2$. Free phases are $\exp[-iu j(j+1)/2]$. The released state is the normalized exponential of $-bJ^2/\hbar^2+aC$. Keep either all $j$ or one parity. A bath preserving an identical-end sector uses even orientation amplitudes.

For each bath take its orientation multiplication amplitudes $f_\xi(x)$ with the incoherent flux or emission rate included in $d\nu(\xi)$, in units per $u$. Thus for the gas use amplitudes at fixed incoming and outgoing momentum with incoming flux and outgoing angular measure. For radiation take a channel per final photon mode and independent source index, contracting source covariances by a square root before summing. Equivalently one may start directly from the positive gain kernel of the master equation. Combine the two baths by addition,
\[
 G(x,y)=\sum_{\rm baths}\int f_\xi(x)\overline{f_\xi(y)}\,d\nu(\xi).
\]
The orientation Lindblad term on the density kernel is multiplication by $G(x,y)-(G(x,x)+G(y,y))/2$. The following analytic law assumes a homogeneous isotropic environment and finite continuous gain, the usual recoil-free orientational localization model. Then $G(x,y)=g(x\cdot y)$ is real by simultaneous rotational invariance and Hermiticity, with $g(1)=\gamma$. An orientation independent Hamiltonian shift cancels. Friction, rotation-dependent scattering rates, or directed illumination require different inputs. No values for material response, gas pressure or photon spectrum are specified in the problem.

## Prediction

Define
\[
 \Delta_a=\partial_a\log\int_0^1 e^{az^2}dz-1/3,\quad
 R(\tau)=\int_0^\infty 2r e^{-r^2}\cos(2r\tau)\,dr,\quad
 \lambda=\gamma-\frac{1}{2\pi}\int_0^{2\pi}g(\cos v)\,dv .
\]
At fixed $a$, fixed bath and fixed integer $m\ge0$, as $b\downarrow0$, uniformly on compact $\tau$ intervals with $u=2\pi m+\sqrt b\,\tau\ge0$,
\[
 \boxed{\displaystyle A(t)-1/3
 =\Delta_a\left[\frac14+\frac34 e^{-2\pi m\lambda}R(\tau)\right]+o(1).}
\]
In particular $\Delta_a>0$ by strict convexity. Each bath contributes its own $\lambda$. This formula keeps the full angular kernel through its great-circle average. At the peak the instantaneous complete reset prescription with the same event rate gives $\Delta_a e^{-2\pi m\gamma}+o(1)$. The difference is
\[
 \Delta_a\left\{\tfrac14(1-e^{-2\pi m\gamma})
   +\tfrac34(e^{-2\pi m\lambda}-e^{-2\pi m\gamma})\right\}+o(1).
\]
It is strictly positive at positive fixed revival order for nonzero rate in this limit. For a separate phenomenological reset rate replace just the reset exponential. A constant gain component cancels from $\lambda$ and should be removed from the event count if the experimental convention excludes null events. The nondecaying term here pertains to a fixed number of revivals as thermal angular momentum grows. It does not predict permanent memory at finite temperature.

## Kernel reduction

Expand $g(z)=\sum_l g_l P_l(z)$. Positivity and the spherical harmonic addition theorem give $g_l\ge0$ and $\sum g_l=\gamma$ (equivalently take the trace of the positive continuous kernel with normalized sphere measure). Multipliers $\sqrt{4\pi/(2l+1)}Y_{lh}$ realize the rank-$l$ channel. Their squared moduli sum to one. Thus the dynamics is exactly free motion with Poisson jumps of rate $\gamma$, choosing $l$ with weights $g_l/\gamma$ and summing over its Kraus indices. Omit jumps at zero rate. Replacing the high-rank tail by null jumps costs at most the probability of a tail event for an observable in $[0,1]$. The addition theorem on an equator gives
\[
 g(\cos v)=\sum_s c_s e^{isv},\quad c_s\ge0,\quad
 c_0=\sum_l g_l P_l(0)^2,\quad \lambda=\gamma-c_0 .
\]
Indeed resolve the harmonics by azimuthal number in any frame with that equator. In particular a rank-two channel gives $3\gamma/4$ for $\lambda$.

## Reduction to a moving circle

Resolve the identity at each $j$ by rotations of the highest weight vector $|j,n\rangle$ about axes $n$ uniform on the sphere, with weight $2j+1$. This follows by irreducibility and the trace. In coordinates around $n$ its wavefunction is a positive normalization times $\sin^j\theta\,e^{ij\phi}$, with an appropriate phase choice. For each fixed finite spherical polynomial $f$ and fixed integer $h$,
\[
 f|j+h,n\rangle=\sum_s f_s(n)|j+h+s,n\rangle+o(1)
\]
in norm uniformly in $n$. Here $f_s$ are the Fourier coefficients on that equator. To see this, the mean square of $\cos\theta$ in the beam is $1/(2j+2h+3)$. Replacing $f$ by its equatorial value costs $O_f(j^{-1/2})$. For each shift the two normalized radial factors have overlap tending to one by the integral of powers of sine (or its beta-function ratio). Free evolution preserves the errors by unitarity. This proves the replacement for any fixed finite string of multipliers and free intervals, even at revival times.

For clarity, the initial noncommuting Gibbs exponential can be handled inside the same trace. Expand it by ordered Duhamel insertions of $aC$ among free heat factors whose time fractions sum to one. In degree $h$ the trace norm is at most $Z_0 a^h/h!$ by Schatten Hölder, where $Z_0=\sum_j(2j+1)e^{-bj(j+1)}$ in the chosen sector. At fixed degree and bounded $r=\sqrt b\,j$ each shifted heat factor acts on a beam with index $j+O(1)$, so their product can be replaced by $e^{-bj(j+1)}+o(1)$. Bounded low $j$ carry vanishing relative weight. For the large-$r$ tail the exact bandwidth two gives the bound $e^{-b(j-2h)_+^2}$ on the product acting on an initial $j$ sector, allowing the cutoff to tend to infinity after the limit. This also justifies taking the trace against each fixed jump history with bounded Kraus operators. The Poisson and Duhamel tails can be cut before taking the limit by trace contraction on Hermitian inputs (or operator norm contraction in the dual). This argument is uniform on bounded time intervals and compact $\tau$ ranges.

The surviving heat weight divided by $Z_0$ converges by Riemann sums to $2r e^{-r^2}dr$ in either parity. After resumming the bounded insertions the initial beam column is therefore the Fourier series of $e^{a C_n(\phi)}$, where $C_n$ is $C$ on the equator about $n$. The reference bra is at index $j$. Normalization uses the mean of this function over $n,\phi$, equal to $\int_0^1 e^{az^2}dz$. This derivation does not assume that the prepared density is diagonal in angular momentum.

## Exact jump average in the limit

For a column harmonic $k$ the two indices start at $j+k,j$. The summed Kraus action on this moving circle shifts both by the same $s$ with probability $c_s/\gamma$. This follows by equating Fourier coefficients of the two-angle gain kernel $g(\cos(\phi-\phi'))$. In particular no stochastic independence of different coherences is needed. Only $k=0,\pm2$ survive the final $C_n$ test. For jumps at $v_i$ with shifts $s_i$ their phase is
\[
 \exp\left[-iu\{jk+k(k+1)/2\}-ik\sum_i s_i(u-v_i)\right].
\]
Averaging the second factor by the Poisson series gives
$\exp\{\int_0^u[g(\cos(kv))-\gamma]\,dv\}$.
For the two nonzero harmonics this tends to $e^{-2\pi m\lambda}$, while the first factor tends to $e^{-ik r\tau}$ by the integer revival phase. Pairing conjugate harmonics gives the cosine transform in the result (the initial and test functions have the same reflection axis on each circle).

Finally the zero mode of $C_n$ is $(1-n_z^2)/2$. Conditional on the initial axis $x$, the normal $n$ is uniform perpendicular to $x$ even after the weight $e^{aC(x)}$. Thus the conditional mean of $n_z^2$ is $(1-x_z^2)/2$. The zero mode therefore contributes exactly one quarter of the initial excess. The remaining three quarters are the two harmonics together. This proves the stated line shape.

## Optional finite-temperature error control

For specified inputs one can also evaluate at finite $b$. Keep Duhamel orders through $H$ and initial columns $j\le J$ with $J>2H$. In trace norm the omitted initial operator divided by $Z_0$ costs at most
\[
 \epsilon=\sum_{h>H}a^h/h!+
 \frac{e^a}{Z_0}\sum_{j>J-2H}(2j+1)e^{-bj(j+1)}.
\]
For the second term project every heat factor onto $j>J-2H$ along paths starting in a discarded column and apply Hölder there. The true normalization is at least $Z_0$ by eigenvalue monotonicity. Hermitize the truncated operator, normalize if $\epsilon<1$, and the resulting trace norm error is at most $2\epsilon/(1-\epsilon)$ by writing the difference over the truncated trace, bounded below by $(1-\epsilon)Z_0$. For a positive rate tail $\gamma_{>L}$ replace those events by null events and truncate the Poisson history after $M$ jumps. Applied to the exact state the two errors in alignment are at most $1-e^{-u\gamma_{>L}}$ and $\Pr(\mathrm{Pois}(u\gamma)>M)$. The truncated map is trace nonincreasing and positive, so the initial error bound still applies. All required harmonics lie below or at $J+2H+ML$. Ordered time integrals are finite integrals of exponentials, with zero-frequency limits taken continuously. This supplies a convergent check even away from the asymptotic scaling.
