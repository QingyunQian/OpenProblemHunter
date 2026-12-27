# A conditional radiation criterion for the Past Hypothesis

Low macrovolume and uniformity alone do not imply the retarded approximation. This is an implication question: a single allowed low-entropy macrostate suffices to refute it. I also give a sharp extra condition in a finite-mode class including linear conditioning on the source.

## Reversible dynamics

In a box retain transverse Maxwell oscillators of strictly positive frequencies. Solve the longitudinal constraint with the prescribed charge and compare only the radiative field. With $q_j,p_j$ real canonical coordinates, $\dot q_j=p_j,\ \dot p_j=-\omega_j^2 q_j+j_j(t)$. Choose a compact-in-time transverse drive, e.g. the mode projections of a charge displaced smoothly and then brought to rest. In the interaction picture the energy coordinates $z=(\omega_j q_j,p_j)_j$ undergo a translation. Specifically, with $R(t)$ the free rotation,
$$
y(t)=R(-t)z(t),\quad y_+=y_-+b,\qquad
b=\int R(-t)(0,j(t))\,dt .
$$
This is just the integrated equation of motion over the source interval. Neither endpoint is set to zero. Extending from the two ends gives the retarded particular solution plus $y_-$ and the advanced one plus $y_+$ in the rotating frame. This common description is exact also in a cavity before any recurrence of interest.

## A joint low-entropy macrostate

Prepare $N$ spectator gas molecules all in one half of a box with an ordinary energy constraint. Give the source any small allowed preparatory cell and retain a field energy shell $\|y_-\|^2=D T$ in $D$ real field quadratures. Use uniform Liouville measure conditional on these macroscopic restrictions (the shell is the thin energy interval limit). The linear energy-coordinate Jacobian is constant. Matter and field energies may be specified separately as macroscopic quantities. Compared with unrestricted gas positions the macrovolume fraction is at most $2^{-N}$ even if the radiation is in a thermal band with ordinary nonzero energy per mode. The gas can freely expand. A prescribed source protocol is allowed by the question, so conditioning on that protocol does not select special radiation microstates. This example requires neither low entropy in every sector nor a final radiation condition.

For any unit receiver $e$, $e\cdot y_-$ has variance $T$ and approaches a centered normal with that variance as $D$ grows at fixed $T$. This follows from the Gaussian representation of spherical measure. If $\|b\|=B>0$ stays finite, even the source-matched quadrature has a nonvanishing probability of a background comparable with $B$. For example at $T=B^2$ the probability of exceeding $B/2$ in modulus tends to $2\Phi(-1/2)$. The total free norm is $\sqrt{DT}$ and $\|y_+\|$ differs from it by at most $B$. Neither total is negligible. Yet the cosine with the converging pattern $-b$ has variance $1/D$. Its probability of exceeding any positive fixed cosine in absolute value tends to zero. Improbability of a coordinated wave therefore coexists with failure of a small-background approximation. The argument also works at fixed finite $D$ as $N$ grows.

## What extra input suffices, and when is it necessary?

In a linear oscillator model write the joint initial energy coordinates as a uniform sphere and condition on linear data, e.g. measured source history samples in a linear matter-field model. Orthogonal disintegration gives a uniform sphere of some radius $r$ in a residual subspace $V$ of dimension $d$, shifted by the minimum-norm solution. This follows by decomposing along the row space and kernel of the observation matrix. Any linear receiver on the early homogeneous field, after propagation, therefore returns
$$
Y=m+rA U,\qquad U\ \text{uniform on }S^{d-1},
$$
where $A$ includes projection from $V$, propagation and the receiver. For fixed conditional source signal $s$ in the same output space set $B=\|s\|>0$. Along any sequence of such ensembles,
$$
\|Y\|/B\longrightarrow0\ \text{in probability}
\iff
{\|m\|^2+(r^2/d)\|A\|_F^2\over B^2}\longrightarrow0 .
$$
For a deterministic fiber just omit the random term. Sufficiency follows by Markov. For necessity put $Z=\|Y\|^2$ and $v=r^2\|A\|_F^2/d$. The spherical fourth moment of $rAU$ is
$$
{r^4\over d(d+2)}
\left[(\operatorname{tr}A^TA)^2+2\operatorname{tr}((A^TA)^2)\right]\le3v^2 .
$$
This identity follows by rotational invariance of the fourth moment tensor and contraction using $\|U\|=1$. Minkowski in $L^4$ gives $\mathbb EZ^2\le(1+\sqrt3)^2(\mathbb EZ)^2$. Paley–Zygmund at one half excludes convergence to zero along a subsequence with $\mathbb EZ/B^2$ bounded below. The test is uniform in receiver rank. Moreover if $Y$ passes the criterion, the outgoing free signal $Y+s$ has relative norm tending to one by the reverse triangle inequality. This yields the desired asymmetry at the stated resolution.

The additional input must control **both** conditional coherent bias and incoherent power in the observed band. A no-incoming-wave boundary condition sets both to zero. Alternatively at fixed per-quadrature variance a coherent drive growing in amplitude like $M$ beats a matched rank-$k$ receiver background when $k=o(M^2)$ and the mean is small enough. An absorber would have to suppress the propagated covariance including its own emitted fluctuations, not merely destroy phase alignment. Neither property follows from the total past entropy deficit.

The criterion is exact for spherical conditional ensembles. The counterexample needs no claim about the actual early universe or about nonlinear backreacting charges. See [Hubert and Sebens](https://arxiv.org/abs/2205.14233) for the coordinated-incoming-wave issue.
