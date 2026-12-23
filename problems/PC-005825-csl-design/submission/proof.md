# Optimal three-separation CSL contrast rejecting constant and quadratic loss

Finite-size and counting sensitivity near 100 nm correlation length.

I derive the optimal separation contrast against two nuisance shapes and bound the sensitivity penalty for particles of unknown internal density. At $3.5\times10^{-17}$ per second the example retains a log signal above .0259 before residual calibration errors. A long-duration interferometer and measured limits remain open.

## Observable and optimality

Use fixed duration, mass and readout with three separation holds. Write $x=d^2/(4r_C^2)$ on $[a,b]$. In the point model the negative log contrast is

$$Y(x)=c_0+c_1x+\lambda T(M/m_0)^2(1-e^{-x})+r(x).$$

Here $m_0$ is the reference nucleon mass. The affine terms may include common baseline, saturated collisions and calibrated small-recoil diffusion. All departures including ramps and residual thermal terms must be bounded in $r$.

Reject the affine terms by subtracting linear interpolation. The best interior point and interpolation weight are

$$s=(e^{-a}-e^{-b})/(b-a),\qquad u=-\log s,\qquad w=(b-u)/(b-a).$$

Indeed strict concavity makes the gap largest where the derivative equals the chord slope. Even arbitrary signed designs on the interval with zero constant and linear moments and total variation at most two cannot improve it. Subtract the endpoint chord from the response. What remains ranges from zero to the stated maximum and the positive mass is at most one. Thus $Y(u)-wY(a)-(1-w)Y(b)$ is globally optimal in this normalization.

## Robust score and counts

For rigid mass density with normalized characteristic function $\phi$, the white CSL response per squared mass factor is $E[|\phi(k)|^2(1-\cos(k\cdot d))]$ for isotropic Gaussian $k$ with coordinate variance $1/(2r_C^2)$. The point response follows by Gaussian integration. Two independent mass points and $1-\cos y\le y^2/2$ give $1-|\phi(k)|^2\le k^T\Sigma k$ for spatial covariance $\Sigma$. Each setting thus costs at most $\operatorname{tr}\Sigma/r_C^2$, so a particle inside radius 10 nm at $r_C=100$ nm costs at most .02 in the combined score per unit prefactor.

Use $a=.04,b=4,M/m_0=10^7,T=20$ seconds. The separations are about 40, 240 and 400 nm. The point gap exceeds .39066. The finite-size signal exceeds .0259. For independent binary fringe signs with means at least .6 at calibrated bright phase, Hoeffding and a union bound give simultaneous absolute errors .002 with 99 percent confidence using 3,198,465 shots per setting. Then log score error is at most $-2\log(1-.002/.6)<.00668$. If residual systematic score bias is at most .005, the null and planned alternative bands are disjoint since $2(.00668+.005)<.0259$. These are demanding resource conditions. They do not imply achievable flux or identify the mechanism of a loss.

## Sources

[Physics Commons PC-5825](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5825) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/a851eff66c1b9560eb593a9d3864fe82782ea6aa/data/commons/p/291.json)

Background abstract — Testing the limits of quantum mechanical superpositions (https://arxiv.org/abs/1410.0270)
