# Exact echo cost for a selected cavity clique with one weak atom and arbitrary spectators

Equalizing all pair phases inside one composite collective gate while removing spectator couplings.

For one weak site and $m$ equal strong sites I give the minimum total positive Ising action over all local sign schedules, including a discrete magnetization correction and a constructive schedule. Arbitrarily many spectators add no action in the fast-pulse limit. Cavity realization and verification remain open.

## Model and reduction

Assume a common cavity supplies commuting phase increments $d\tau\sum_{i<j}g_i g_jZ_iZ_j$ with $d\tau\ge0$, integrated into one refocused gate. This is the linear collective-force closed-loop model, up to scalar and removable single-site phases. Require exact integrated angles, with no modular substitutions. Normalize the weak coupling to one and each other selected coupling to $1/b$, $0<b\le1$. Want a complete graph of angle $\phi=\pi/4$, with all other pair angles zero. Its action on plus states is a complete graph state up to local phases. Local complementation of one vertex yields a star, equivalent to GHZ. Equivalently use the stabilizers $X_i\prod_{j\ne i}Z_j$ and rotate the center about X and leaves about Z by opposite quarter turns to remove leaf edges.

Normalize durations to probabilities, fix the weak sign positive by global sign reversal, and average schedules over strong permutations. If $T$ is total action set $t=\phi/T$. The strong signs must have mean $tb$ and distinct-pair moment $tb^2$. Consequently for their average $X$,

$$E X=tb,\qquad E X^2=[1+(m-1)tb^2]/m.$$

Conversely any distribution with these moments on $x_j=-1+2j/m$ works by uniform random permutation (implement all probabilities as deterministic durations).

## Closed cost

The possible moments form the polygon between the piecewise linear interpolation of $x^2$ and the chord at height one. Thus the largest feasible $t$ is the minimum of $1/b$, $1/b^2$ and, over adjacent grid points $x,y$ with positive denominator,

$$\frac{1/m+xy}{b(x+y)-(m-1)b^2/m}.$$

Indeed these are exactly the inequalities from the lower edges and the upper chord. Nonpositive denominators impose no restriction since $1/m+xy\ge0$. At any feasible mean use a mixture of the bracketing grid points and the two endpoints at the same mean to interpolate the desired second moment. The minimum action is $\phi/t_{\max}$. Taking the product schedule with independent unbiased spectator signs cancels every unwanted coupling. Global sign averaging can also cancel static linear terms. Switch by local X echoes, restoring the frame at the end. Nonzero switching times or residual open cavity paths require extra controls.

For three strong sites and $b=1/2$ the continuous variance relaxation allows $t$ up to $(1+\sqrt{13})/3$ while the grid cuts it to $4/3$. With actual measured pair-angle errors $e_{ij}$ on all sites, the pure-state trace distance from the ideal output is at most $\sum |e_{ij}|$ by telescoping commuting unitaries, also after tracing spectators. A target fidelity above one half witnesses genuine multipartite entanglement since across every cut GHZ has equal Schmidt weights. This gives a direct calibration target conditional on the gate model.

## Sources

[Physics Commons PC-10158](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10158) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/4836638b38cae1f5a3b3a03133e96dcbc83e678f/data/commons/p/507.json)

Background abstract — Non-Local Multi-Qubit Quantum Gates via a Driven Cavity (https://arxiv.org/abs/2303.13127)
