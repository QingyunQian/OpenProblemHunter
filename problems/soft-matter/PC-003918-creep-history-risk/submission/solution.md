# PC-3918 · Critical rupture cascades with an exact out-of-sample lifetime risk and nonvanishing history gain

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Existence of failure-time precursors versus self-organized criticality in random fuse and spring networks](https://openrsi.foundation/openrsi-physics/commons/p/PC-003918/)

**Full solution**

In a two-dimensional strip of breakable springs with rigid grips, the nonterminal avalanche mass is a truncated critical Borel law. I integrate the prediction error over independent unseen disorder exactly. Broken-bond count is sufficient given survival, timing adds nothing at fixed count, and the fractional squared-error gain over load and age alone has a strictly positive explicit scaling limit.

The construction uses a specified correlated threshold ensemble and global redistribution through rigid grips. It answers the model-choice question for this network. It makes no claim of a universal effect in spatially screened networks.

## Network, disorder and loading

Place $N$ identical vertical breakable springs at spacing one between two rigid straight grips in the plane. Each edge spans one lattice spacing. Global redistribution is a boundary condition. Pull at constant total force $F=Nf_0$ with $f_0>0$. A survivor at force $f$ breaks when
$$
t+N(1-f_0/f)\ge X_i .
$$
Time is in fatigue units and the stress contribution is increasing. Equivalently the critical force decays as $Nf_0/(N+t-X_i)$ when the denominator is positive, with no rupture otherwise. For this loading the left side is $t+n$ with $n$ broken bonds. Assign the first $N$ points of a rate-one Poisson process on the positive axis to sites by a uniform random permutation, independently for each specimen. These are correlated thresholds. At time zero every specimen can sustain a strictly larger force almost surely. During a cascade hold time fixed, removing unstable springs until stable or until there is no support.

## Why there is a long scaling range

At a stable observation the unexamined Poisson process above the current coordinate is fresh. This follows by revealing threshold points only as the coordinate advances, including the advance of one per break. Extend the process past its first $N$ points for bookkeeping. The wait for a trigger is exponential of mean one. The trigger opens one unit of fresh threshold space, each discovered point opens another unit. The avalanche therefore has independent Poisson(1) offspring until exhaustion of the remaining springs. Its uncapped size $A$ has generating function $B=z\exp(B-1)$ by branching. Extinction is certain by the fixed point equation. Coefficient inversion gives
$$
b_j=P(A=j)=e^{-j}j^{j-1}/j!\sim (2\pi)^{-1/2}j^{-3/2}.
$$
With $m$ survivors, every $j<m$ has precisely this mass and the rest is final rupture. Conditioning on a nonfinal event changes just the normalization. For instance throughout the first half of the damage process the full range $1\le j<N/2$ is available. The construction realizes scaling in the dynamics without sampling avalanche sizes as material parameters.

## Test on independent unseen specimens

Freeze the predictor at a deterministic age $t$ and score only survivors. Use squared remaining-time loss. Here the independent test distribution can be summed exactly, so there is neither a training split nor a need to reuse disorder for evaluation.

In the uncapped process damage $D_t$ is a compound Poisson sum of the $A$'s. The capped sample survives iff $D_t<N$. Put $p_0=e^{-t}$ and for $j>0$ use
$$
p_j=P(D_t=j)=\frac{t(t+j)^{j-1}e^{-(t+j)}}{j!}
$$
by coefficient inversion of $\exp(t(B-1))$. Test weights are $w_j=p_j/\sum_{i<N}p_i$ for $0\le j<N$. Given the full observed bond and time history up to this age the remaining time has the fresh lifetime law with $m=N-j$ remaining. Labels give no further information by exchangeability. Independent Poisson increments beyond a revealed empty interval prove the same assertion for the elapsed time since the last avalanche.

For $m\ge1$ its mean $u_m$ and second moment $v_m$ obey
$$
u_m=1+\sum_{a<m} b_a u_{m-a},\qquad
v_m=2u_m+\sum_{a<m}b_a v_{m-a},
$$
where sums start at one. This follows by adding the independent exponential wait, including the possibility of final rupture. Thus the count predictor is $u_{N-j}$ and the *optimal* load-and-age baseline is its weighted mean. The exact two test risks are
$$
R_{\rm hist}=\sum w_j(v_{N-j}-u_{N-j}^2),\quad
R_{\rm base}=R_{\rm hist}+\operatorname{Var}_w(u_{N-j}).
$$
For all $N\ge2,t>0$ the gain is strict because $u_m$ strictly increases (couple until exhaustion and allow a unit avalanche). These formulas cover arbitrary finite size. For example $N=2,t=1$ gives $w_1=1/(1+e)$ and additive gain $e^{-2}w_1(1-w_1)$.

## A macroscopic gain in the scaling regime

Take $t=x\sqrt N$ with any fixed $x>0$. Define $U$ by the density proportional on $(0,1)$ to
$$
x y^{-3/2}\exp[-x^2/(2y)].
$$
Then
$$
\lim\frac{R_{\rm base}-R_{\rm hist}}{R_{\rm base}}
=\frac{(2/\pi)\operatorname{Var}\sqrt{1-U}}
{(1-2/\pi)E(1-U)+(2/\pi)\operatorname{Var}\sqrt{1-U}}>0 .
$$
To verify it, $D_t/N$ has Laplace transform $\exp(x\sqrt N[B(e^{-s/N})-1])\to e^{-x\sqrt{2s}}$ by expanding $\log B-B+1$. The latter is the transform of the displayed density on the positive half-line with factor $1/\sqrt{2\pi}$, by Gaussian integration. Truncation to survival gives $U$ since there is no atom at one.

For a fresh $m$-spring sample, with ordered points $X_{(k)}$, failure time is $\max_{k\le m}(X_{(k)}-k+1)$ by the sequential rupture criterion. This is one plus the maximum of a centered unit-variance random walk over steps 1 to $m$. The functional central limit theorem and Brownian reflection give the absolute standard normal limit after division by $\sqrt m$. Fourth moments after scaling are uniformly bounded by the martingale maximal inequality and the fourth moment of a sum of centered exponentials. Thus $u_m/\sqrt m\to\sqrt{2/\pi}$ and $v_m/m\to1$. Applying these bounded scaled estimates under the test weights (the small-$m$ contribution vanishes on division by $N$) gives the formula.

The mechanism is the finite remaining population sampled by a critical cascade. Avalanche timing is useful insofar as it helps reconstruct damage. The result separates scale-free rupture sizes from absence of predictive information.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003918/)

- [Failure precursors](https://arxiv.org/abs/1909.11961)
- [Creep prediction features](https://arxiv.org/abs/2208.06923)

## Prior work on this problem

[#8155](https://github.com/OpenRSI-Foundation/physics-commons/issues/8155) tests features numerically on diamond fuse networks with finite avalanche ranges. I give a different spring geometry with an exact power-law window growing without bound, exact held-out risks, and an asymptotic gain formula.
