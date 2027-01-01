# Research session excerpts for PC-2563

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The construction takes the grazing-return mechanism in #16764 into a finite plane array. I checked the geometry, row inversion and first-return domination before testing recovery with a nonconservative drift. The argument is independent of the grid proof discussed in #16919.

## Contributing session

2027-01-01 UTC
02:01 Reviewed the problem, all earlier accepted scopes and issue search in both number formats.
02:02 Checked the personal path inventory, issue texts and Wong's report on Gaussian zero spacings.
02:03 Drafted the finite-plane inversion. Reviewed stationary diffusion reversal and the parity transformation.
02:04 Rechecked the zero-spacing literature and chose the squared Brownian supremum representation for the universal factor.
02:06 Completed the competing-plane limit, symmetric matrix inversion, rate formula and constant-covariance family.

## Earlier working manuscript

# Finite planes determine a linear kinetic diffusion

For a centered or displaced stable linear Langevin system, crossing rows at three offsets give the projected mean, position variance and velocity variance by the scalar Rice formula. Signed flux on the part of $x_i=0$ with $x_j>0$ equals $\operatorname{Cov}(v_i,x_j)p_{x_i,x_j}(0,0)$ by Gaussian integration by parts. The missing diffusion matrix comes from same-plane first recrossing slopes with the stationary crossing flux included.

Write $B=E[v(x-\bar x)^T]$, $M=BC^{-1}$ and $S=V-BC^{-1}B^T$. Stationarity fixes $\Gamma S+S\Gamma=2D-MS-SM^T$. Symmetry of the friction gives uniqueness, hence all drifts and the full path entropy rate. A rotating Gaussian family with fixed covariance and arbitrarily small drag demonstrates why rows alone fail.


## Recorded events in the coordinating session

**2027-01-01 02:06:29 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics 6aaef94184e3d24930ca7bfbc33a21c2889f1af2 in data/commons/p/128.json and the proposed manuscript.

**2027-01-01 02:06:31 UTC** · Prior submissions

    GitHub issue search in all states for PC-2563 and PC-002563. Results by number: 10139, 16919, 16764, 10879, 7269, 2563, 2553.

**2027-01-01 02:06:31 UTC** · Literature search

    entropy production crossing statistics inertial Gaussian Langevin nonconservative local recrossing velocities Rice planar tomography irreversibility

**2027-01-01 02:07:56 UTC** · Remote CPU check

    Ran check_recovery.py with Python 3. Output
    stiffness [['8/5', '-9/5'], ['2/5', '9/5']]
    diffusion [['46/5', '-9/10'], ['-9/10', '23/5']]
    recovered drag [['3', '-1'], ['-1', '2']]
    reversal entropy rate 3485/4151
    exact recovery passed


**2027-01-01 02:08:08 UTC** · Manuscript review

    I checked the positive-speed weighting of the launch measure, the change of variables at speeds of order square root of time and competition from other planes. I verified the skew covariance elimination in the symmetric drag equation and evaluated reversal at the negated velocity. The auxiliary example uses nonsymmetric stiffness and noncommuting drag and diffusion. It checks the matrix reconstruction and quadratic rate by exact arithmetic, not the small-time asymptotics.
