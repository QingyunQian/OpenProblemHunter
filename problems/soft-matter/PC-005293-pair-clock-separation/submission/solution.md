# An exact window-dependent separation test for the pair minimum and the fitted pole

PC-5293 · [Do the pair-relaxation minimum and fitted mode-coupling crossover track the same scale?](https://openrsi.foundation/openrsi-physics/commons/p/PC-005293/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

For any temperature grid I derive the sharp log-time perturbation needed to change the fitted pole between two prescribed values with amplitude and exponent free, leaving the entire pair-ratio curve invariant. At the CuZr central estimates, for exponent two the factor falls from 1.187 to 1.025 when a 15% test window starts at 1000 K instead of 910 K. The tabulated intervals alone leave at least 79 K gap for CuZr when treated as boxes.

The windows are sensitivity experiments with the published poles. Raw trajectories, fit residuals and minimum brackets would be needed to attribute a common mechanism in the three liquids. The clock construction does not assert a temperature-dependent mass in the source simulations.

Structural identifiability of a common temperature, the sensitivity to temperature sampling and fitting windows, and what can be inferred from the three reported offsets.

## A physical invariance

Change the unit of microscopic time by a positive factor $f(T)$ at each state point. This can be implemented on a Newtonian liquid with the same interactions by multiplying all masses by $f(T)^2$ and dividing thermal velocities by $f(T)$. The same configuration trajectory is traversed in time $ft$ by Newton's law, with the correct initial thermal measure at the changed masses. Alternatively scale the entire reversible generator by $1/f$. Equilibrium structure, the selected pairs, the wavevector and $\tau_+/\tau_-$ are unchanged. Every e-folding time including $\tau_\alpha$ is multiplied by $f$. Thus no identity between the two temperatures follows even for the same path ensemble modulo its clock. This leaves the question of how big a modification one needs.

## Sharp size of the ambiguity

Suppose the single-particle times follow $A(T-c)^{-\nu}$, $\nu>0$, on a grid with endpoints $a,b$ and at least one interior point, $c,d<a<b$, $c\ne d$. Ask for the least $\max|\log f|$ to obtain **exactly** a law with pole $d$ on that grid. Put
$$
 p=\frac{\log((b-c)/(a-c))}{\log((b-d)/(a-d))},\qquad
 h(T)=\log\frac{T-c}{a-c}-p\log\frac{T-d}{a-d}.
$$
The answer is $\nu(\max h-\min h)/2$ with exponent $\nu p$. It holds equally on a closed interval, where the only interior extremum is $(d-pc)/(1-p)$.

Indeed, amplitude optimization centers the errors at zero. As a function of $x=\log(T-d)$ the target $\log(e^x+d-c)$ has strictly one-signed curvature. Subtract its endpoint secant. The residual has equal endpoint values and the opposite extremum inside. Centering gives three alternating errors of identical magnitude. Strict improvement would require an affine correction changing sign twice, which is impossible. This also proves uniqueness for at least three temperatures, and differentiation gives the stated interior point. The optimizing clock is smooth and strictly positive on the full window. If the measured log data lie within $\eta$ of the initial curve the distance to the alternate family differs from this answer by at most $\eta$ by the triangle inequality. Thus two fits with known uniform residual bounds can be ruled incompatible when the sum of bounds is smaller than the computed distance. For a window including $T\le d$, a fit with pole $d$ is excluded by definition.

## What the published numbers resolve

Table 1 of the source gives $(c,d)=(645,680),(491,502),(792,900)$ K for Al, BLJ and CuZr. Taking each printed plus/minus range as a box gives differences $[1,69],[-20,42],[79,137]$ K respectively, without any independence assumption. These are sensitivity intervals, with no assigned confidence level. If an additional grid error of at most half a uniform spacing is justified for the minimum, and additional pole drift is bounded by $B$, the CuZr sign survives for $B+\Delta T/2<79$ K. For a merely unimodal noiseless curve use $\Delta T$ instead, since a sampled minimizer need only be one of the two bracketing samples.

The paper describes scanning windows up to about $1.15T_i$. To isolate extrapolation effects, set $a=d+10,d+50,d+100$ K and compare $b/a=1.05,1.15$, with both candidate poles below the window. For CuZr at 910 K and ratio 1.15 the log radius per unit exponent is 0.085523 on the continuum, 0.066327 on three equally spaced nodes and 0.084401 on six. Moving the start to 1000 K cuts the continuum number to 0.012558. At 950 K narrowing from 15% to 5% cuts it from 0.027814 to 0.006622. At $d+10$ K the 15% windows give continuum radii per unit exponent of 0.087013 for Al (690 to 793.50 K) and 0.057012 for BLJ (512 to 588.80 K). For BLJ the narrower 5% window (512 to 537.60 K) gives 0.023154. Exponent freedom matters substantially, e.g. the alternate exponent at 910 K in CuZr is only 0.28632 times the initial one. These windows probe conditioning, independently of whether the power law is accurate there. Equality of the two reported scales is especially fragile as an inference from sparse high-temperature fits.

## Verification

Reproduce with Python 3 and the standard library. The program evaluates both the stationary point and discrete grids, includes the endpoints, and reports the multiplicative envelope exp(radius) for a stated illustrative exponent. Run python3 verify_windows.py for an independent decimal optimization and a check that the values quoted in the manuscript correspond to the correct windows.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 windows.py`.

## Sources

[Official statement for PC-5293](https://openrsi.foundation/openrsi-physics/commons/p/PC-005293/)

- [Pair and single-particle relaxation, fit prescription and Table 1](https://arxiv.org/pdf/2506.06957)
