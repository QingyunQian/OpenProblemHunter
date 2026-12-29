# Signed energy and information currents with unequal motor steps

## What is fixed

I specify two isothermal, tightly coupled stochastic models. The upstream coordinate $x$ is the motor or the proton-driven rotor. The downstream $y$ is the diffusing cargo or the catalytic rotor. Forward motion is positive for both. Set $k_BT=4.1$ pN nm and write energies below in units of $k_BT$. The force or torque $f_i$ *includes its sign*. Use $z=x-y$ and elastic energy $U=kz^2/2$.

* Kinesin. A forward motor step is 8 nm with ATP work 15. The cargo diffuses at $2\times10^6$ nm²/s against 1 pN. Take $k=0.045$ nm$^{-2}$ and motor attempt frequency $120$ s$^{-1}$. I specify the spring and the clock as model inputs. This is a tightly coupled walking model without separate futile hydrolysis.
* Synthase. Use torque drives $8.3,-7.5$ per radian from the scale estimates of [Leighton and Sivak](https://arxiv.org/pdf/2209.12084). Use eight 45° proton steps and three ATP per turn. In the synthesis direction take 40°, 65°, 15° per catalytic cycle, reversing an idealization of the [bovine hydrolysis dwells](https://pmc.ncbi.nlm.nih.gov/articles/PMC6983367/) at 0°, about 15° and 80°. This imposes a constant opposing chemical torque, distributing the chemical work across substeps. The angular stiffness is $10.8$ rad$^{-2}$ and both attempt frequencies are $8000$ s$^{-1}$ at the reference point. Equal substeps, other stiffnesses and rate ratios are tested separately. No exact mapping of biochemical substeps on reversal is presumed.

## Generator and current derivation

For a forward transition of subsystem $i$ with step $d>0$, set $a=f_i d-\Delta U$. Assign the two rates on *that edge* as
$$
 w_+=c_i/(1+e^{-a}),\qquad w_-=c_i/(1+e^a).
$$
For diffusive cargo jumps instead take $D e^{\pm a/2}/h^2$ on a mesh $h=8/m$ nm. This converges locally to the overdamped drift $D(f_y+kz)$ and diffusion $D$ by Taylor expansion. Both rules have rate ratio $e^a$.

Use reflecting limits on the elastic extension at ±48 nm or ±180°, then double these windows. Take absolute positions on a long common periodic track of length a multiple of the joint repeat, greater than twice the extension width. This is a finite stationary construction. Winding still does work. Translation invariance gives equal probabilities on copies of each relative state. For kinesin the reduced chain has index $j=z/h$, moving by $m$ or $-1$. For the synthase let one tick be 5° and let $s$ be the catalytic dwell index modulo three. Then $j=z/(5^\circ)$ must satisfy $j+b_s=0\bmod 3$ with $b=(0,8,21)$ in ticks. Indeed an upstream position is a multiple of 9 and the downstream position is $24l+b_s$. Their greatest common divisor for the repeat steps is 3. The upstream move adds 9, and a downstream move subtracts $(8,13,3)_s$ and advances $s$. All allowed pairs with the same relative state are related by joint translation through 72 ticks. Thus there is no implicit loss of a nonuniform dwell population. Equal catalytic steps reduce to one chain with moves $+9,-8$ since the dwell index is then determined by the relative position.

Solve $Gp=0$ with $\sum p=1$ on this finite chain, using incoming rates for the row index. Orient each undirected edge once along its coordinate's forward motion. Write $J_e=p_iw_+-p_jw_-$ for edge $e:i\to j$. For upstream edges $E_x$ compute
$$
 W_{x\to y}=\sum_{E_x}J_e\Delta U_e,\qquad
 \dot I_x=\sum_{E_x}J_e\log(p_j/p_i).
$$
The first is the rate at which $x$ puts energy into the spring, equal to extraction by $y$ by stationarity. The second is specifically the signed rate of change of mutual information due to $x$. In the derivative of mutual information the $y$ marginal cancels on every such jump. The $x$ marginal log ratio sums to zero since only $x$-jumps change this stationary marginal. Joint multiplicities cancel by the translation reduction above. In particular the formula does not require uniform catalytic dwell probabilities.

Local detailed balance gives the independent consistency tests
$$
 \dot\Sigma_i=\sum_{E_i}J_e\log\frac{p_i^{\rm tail}w_+}{p_i^{\rm head}w_-}
 = f_i v_i-W_i-\dot I_i\ge0,\qquad
 W_x=-W_y,\quad \dot I_x=-\dot I_y,\quad v_x=v_y.
$$
Here the two probabilities superscripted tail and head are the joint endpoint probabilities in the reduced chain. $W_x=W_{x\to y}$. The downstream available input is $W_x+\dot I_x$ in thermal units. A negative information current therefore *opposes* positive energy transfer. In ordinary units multiply the two currents by $k_BT$ with the information measured in nats.

## Quantitative comparison

| Case | Speed in nm/s or rad/s | Energy in thermal units/s | Information in nats/s | Sum in thermal units/s |
|---|---:|---:|---:|---:|
| Kinesin, $m=16$ | 959.961 | 407.377 | −172.054 | 235.323 |
| Synthase, unequal substeps | 117.648 | 931.485 | +0.965 | 932.451 |
| Synthase, half upstream rate | 79.193 | 625.926 | −7.465 | 618.461 |
| Synthase, equal steps of 40°, same reference stiffness | 254.823 | 2018.650 | −5.290 | 2013.360 |

Energy dominates in each row. At the kinesin point the load power is 234.137 thermal units/s. The difference from 235.323 is positive cargo dissipation, a sensitive sign check. A step into a rapidly equilibrating cargo distribution can put energy into the tether while broadening uncertainty about relative position. As a limiting check, a force-tilted equilibrium Gaussian translated by a state-independent forward step $d$ loses $kd^2/2$ nats per event in this log-ratio average. At 120 steps/s that predicts −172.8, close to the finite-rate calculation. This estimate was not imposed on the solver.

The comparison is sensitive to kinetics. In particular **the sign cannot be inferred even from both mechanical and chemical powers**. Multiply both attempt rates in the third row by the ratio of the second to third speeds. This leaves its stationary law unchanged, scales every current by that ratio, and gives the same speed and chemical powers as row two, yet the negative information term remains negative. All these claims are at the specified drives. Detailed dwell-resolved kinetics would be needed for an unambiguous assignment in a particular preparation.

## Checks and resolution

The [solver](verify.py) computes both sets of edge sums separately. It tests conservation, nonnegative entropy production and equality of two independent generators for equal angular steps. Doubling the extension limits changes the reported reference currents by less than $10^{-4}$ in thermal units/s. Refining the cargo mesh from $m=16$ to 64 changes the information rate by less than 0.001 nats/s. These are deterministic sensitivity checks. The dominant uncertainty is the rate model, as seen by changing the substeps or the mobility. No dwell statistics were inferred from the macroscopic efficiency bounds.

[References and reproducibility](README.md)
