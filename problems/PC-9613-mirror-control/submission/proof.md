# Sharp one-period detuning floor at half the full mirror excursion

Suppressing detuning-induced loss of a single-photon revival without sacrificing the intermediate mirror displacement.

For nonnegative bounded radiation pressure closing in one nominal period, the optimal first-order residual amplitude at half the maximum midpoint position shift is $2(\pi-\pi/\sqrt3)$ in scaled units. A three-switch half-period profile attains it and a short extension construction removes the linear error. Hardware and the nonclassicality test remain open.

## Control problem

In nominal angular time use $0\le f(t)\le1$ for the force in one arm relative to continuous photon pressure. A linear oscillator has final complex displacement proportional up to rotation to

$$A(\delta)=\int_0^{2\pi} f(t)e^{i(1+\delta)t}dt.$$

This follows by integrating the first-order equation for the rotating annihilation amplitude. The nominal multiplier in magnitude is $\kappa$, and smooth changes in it do not affect the first derivative at closure. The nominal midpoint position in units of its force-response prefactor is $\int_0^\pi f(t)\sin t\,dt$. Set it to one (continuous pressure gives two) and require $A(0)=0$. These switches assume coherent routing without path information loss.

## Exact dual

Let $g(x)$ be the average of $f(\pi-x)$ and $f(\pi+x)$ on $[0,\pi]$. Imaginary closure gives $\int g\sin x=1$, real closure gives $\int g\cos x=0$. Removing the constant time origin by closure and projecting the derivative gives

$$|A'(0)|\ge 2\int_0^\pi x\sin x\,g(x)dx.$$

Symmetric implementation realizes equality. For $a=\pi/6$ take $g$ one on $[a,\pi/2]\cup[\pi-a,\pi]$ and zero otherwise. Direct integration gives both constraints. The reduced cost

$$(x-\pi/2)\sin x+\frac{\pi}{3\sqrt3}\cos x$$

is negative precisely on the indicated open intervals. On the first half put $y=\pi/2-x$ and use strict decrease of $y\cot y$ from one to zero, crossing $\pi/(3\sqrt3)$ at $\pi/3$. The second half follows by antisymmetry. Thus this profile minimizes the integral pointwise after subtracting fixed moments. Integrating $-x\cos x+\sin x$ at the interval ends gives the stated derivative. More generally a nonzero bounded nonnegative pulse within one period can never close to first order, since $x\sin x$ is strictly positive in the interior.

## Trade time for stability

Take two half-strength continuous periods shifted by $\pi$ and add their envelopes, for total duration $3\pi$. The midpoint at $t=\pi$ still has shift one. The Fourier response factors as $(1+e^{i\pi(1+\delta)})/2$ times a full-period integral and has a double zero. For $|\delta|<1$ it is bounded by $\pi^2\delta^2/(1-|\delta|)$. The longer photon storage has a separate loss cost. For a thermal oscillator with mean occupation $n$ the displacement characteristic function gives visibility multiplier $\exp[-(n+1/2)\kappa^2 |A|^2]$ at fixed prefactor. This changes the detuning contribution in the exponent from quadratic to quartic. No classical exclusion follows from revival alone.

## Sources

[Physics Commons PC-9613](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9613) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/4836638b38cae1f5a3b3a03133e96dcbc83e678f/data/commons/p/480.json)

Background abstract — Towards quantum superpositions of a mirror (https://arxiv.org/abs/quant-ph/0210001)
