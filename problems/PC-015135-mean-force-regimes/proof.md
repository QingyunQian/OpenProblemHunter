# Certified coupling regimes for a finite system in a continuum bath

Use trace distance, $g=\lambda^2$, and the completed square in the question. I give inexpensive input tests with certified errors, and a convergent decision procedure for ambiguous cases. The scale of a *regime* must include an accuracy. Fix $\epsilon>0$. Check bare Gibbs first, then the first normalized Taylor approximation (through $g$), then Gibbs of the block-diagonal Hamiltonian in the coupling basis. Use the first approximation within $\epsilon$, calling the regimes bare, perturbative and ultrastrong respectively, and call the rest intermediate. One can also report all three distances, avoiding any priority choice. Require positivity when using the Taylor approximation as a state. A tolerance band avoids equality decisions on arbitrary real inputs.

## A scalar majorant

Write $X=\sum xP_x$ with distinct eigenvalues, $D=\sum P_x H_S P_x$ and $V=H_S-D$. Subtract a scalar so $D\ge0$. Let $d$ be system dimension, $Z_D=\mathrm{Tr}\,e^{-\beta D}$, $v=\max_x\sum_y\|P_xVP_y\|$ (operator norm), $a=\beta v$. Let $R=\int J(\omega)d\omega/\omega$ be finite and positive, the ordinary finite counterterm hypothesis. No unweighted field variance or infrared displacement norm is needed. The zero-bath and commuting cases give bare Gibbs exactly. Put
$$
 K(t)=\int J(\omega)\frac{e^{-\omega t}+e^{-\omega(\beta-t)}}{1-e^{-\beta\omega}}d\omega,\quad
 k=K(\beta/2),\quad M=\beta R(\max x-\min x)^2/4,\quad
 c=\beta k\min_{x\ne y}|x-y|^2/4 .
$$
At positive temperature $k>0$ and $\int_0^\beta K=2R$. Any positive lower bound for $k$, e.g. from a finite frequency band, suffices.

Denote by $A(g)$ the partial Gibbs trace divided by the free bath partition function. Expand only in the bounded $V$ in imaginary time. In the ordered simplex with $l$ jumps the integrand is the ordered product of $e^{-sD}P_x$ on successive segments of lengths $s$ with a factor $-V$ between neighbors, multiplied by
$$
 e^{-gQ},\qquad Q=\tfrac14\int_0^\beta\!\int_0^\beta
 K(|u-w|)(x(u)-x(w))^2\,du\,dw.
$$
Indeed for a finite bath, diagonal blocks have shifted oscillators. The time-ordered Gaussian exponential with the linear source has log $g\int\int x(u)K(|u-w|)x(w)\,du\,dw/2$ by Wick pairing (the free thermal two-point function of the source is $K$ by the oscillator occupation formula). The counterterm contributes $-gR\int x^2$. This also follows by the periodic Gaussian oscillator path integral for the piecewise constant source. The simplex expansion is valid in trace norm by Schatten Hölder applied to the positive heat factors and bounded insertions. The total integrated system trace-norm majorant at order $l$ is
$$
 B_l=d\,a^l/l!.
$$
Indeed each block product costs at most the rank of its initial projection times the product of transition norms. Row summation gives the stated bound. The term with no jumps is $e^{-\beta D}$. Moreover $\mathrm{Tr}A(g)\ge Z_D$ by averaging the Hamiltonian over block phases and using convexity of the trace exponential. The block shifts do not change oscillator partition functions.

These formulas define the thermodynamic limit independently of approximants converging weakly as finite measures $J\,d\omega/\omega$ on the positive frequency axis. For each fixed path the kernel integrated against the squared difference, with an extra factor $\omega$, is bounded and continuous in frequency by the row integral. Dominated convergence then applies twice, to each simplex and to the series. This covers singular integrable spectra. A divergent counterterm would require a separate renormalization prescription.

## Two endpoint tests

The kernel is positive semidefinite on the time circle (Fourier coefficients proportional to $\omega/(\omega^2+\nu^2)$ at Matsubara frequency $\nu$). Subtract the midpoint of the eigenvalue interval from the path. Dropping the nonnegative kernel quadratic form gives $0\le Q\le M$. Thus
$$
 \|A(g)-A(0)\|_1\le d(e^a-1)(1-e^{-gM}),\qquad
 \|A(g)-A(0)-gA'(0)\|_1\le d(e^a-1)(gM)^2/2 .
$$
For a path with jumps, write $t_x$ for the total duration of each label. The lower bound is
$$
 Q\ge \tfrac14 k\min_{x\ne y}|x-y|^2(\beta^2-\sum_x t_x^2)
 \ge c(\beta-\max_x t_x)\ge c\min(s_0,s_1).
$$
The first two segments have distinct labels. Each simplex segment has density bounded by $l/\beta$ under uniform simplex measure. Bounding the exponential of minus the minimum by the sum of the two exponentials gives the finite-coupling estimate
$$
 \|A(g)-e^{-\beta D}\|_1\le
 d\min\{e^a-1,\;2ae^a/(\beta gc)\}.
$$
Only the finite system and two bath integrals enter. Each endpoint trace-norm bound divided by $Z_D$ bounds trace distance to that endpoint, by adding and subtracting the comparison matrix divided by the true trace. Subtract this error from the distance between endpoints for a lower bound on departure from the other. Degenerate blocks are retained coherently.

For the normalized tangent put $B=A'(0)$, $b=\mathrm{Tr}B$, $T=A(0)/\mathrm{Tr}A(0)$, $U=(B-bT)/\mathrm{Tr}A(0)$. If $r$ is the second remainder above, then
$$
 \mathrm{dist}(\tau_{\rm MF},T+gU)
 \le [r(1+\|T+gU\|_1)+g^2 |b|\,\|U\|_1]/(2Z_D).
$$
Multiply by the true trace and cancel orders zero and one to see this. Subtract the right hand side from $g\|U\|_1/2$ to certify an appreciable bare error. The derivative is a zero-coupling calculation, obtainable with the same simplex formula inserting $-Q$, or directly with one counterterm and two linear insertions in bare imaginary-time perturbation theory.

## Complete refinement without diagonalizing system plus bath

If these cheap inequalities overlap a threshold, use successively more jump orders. For any $g\ge0$ the tail through order $L$ is bounded by $\sum_{l>L}B_l$, and for $B$ by $M$ times that sum. This works uniformly even in the intermediate region. There is a simple validated cubature. If the jump coordinates move by at most $h$, the paths differ on length at most $lh$, so $|\Delta Q|\le R(\max x-\min x)^2 lh$ by the row integral. A telescoping bound for the heat factors costs at most $2lh\|D\|$ times the transition product. Multiply $B_l$ by the sum of this scalar error and $g|\Delta Q|$ for the integrated error bound (for the derivative use $M$ times the heat error plus $|\Delta Q|$). Partition the ordered simplex into sorted time bins with exact volumes, dividing by factorials of repeated occupancies. Kernel integrals on rectangles reduce to scalar frequency integrals, bounded in the discarded frequency tails by the corresponding $M$ for that tail. As usual numerical certificates require integrable input data with controllable quadrature errors.

For a candidate trace-one matrix $P$ and any Hermitian approximation $A_*$ with error $\eta$ in trace norm, let $z=\mathrm{Tr}A_*$, $w=\|A_*-zP\|_1$, $e=\eta(1+\|P\|_1)$. The distance is between
$$
 \frac{(w-e)_+}{2(z+\eta)},\qquad
 \frac{w+e}{2\max(Z_D,z-\eta)} .
$$
These bounds converge together, hence decide every strict comparison. Candidate errors can be added by triangle inequality. This is a fallback, potentially expensive, whereas the first tests need no interacting-state computation.

## Four regimes in one continuum example

Take $\beta=1$, $J(\omega)=\omega$ on $(0,1)$ and zero elsewhere, $X=\sigma_z$, $H_S=-v\sigma_x$, $v=0.15$, and tolerance $0.007$. Here $D=0$, $R=M=1$ and $1.9<K(t)<2.2$ by the extrema of $\omega/\sinh(\omega/2)$ and $\omega\coth(\omega/2)$ at frequency one. By symmetry $A$ has diagonal $a_0$ and off-diagonal $b_0$, sums of nonnegative even and odd path weights respectively. Put $f=b_0/(2a_0)$, the signed off-diagonal of the state. Then $0.074<f(0)<0.076$. On one-jump paths $3.8u(1-u)\le Q\le4.4u(1-u)$.

Writing $s=\sinh v$, $h=\cosh v$, one has $1\le a_0\le h$, $0\le b_0\le s$. First and second absolute derivatives are at most $h-1,s$ respectively for the two entries since $Q\le1$. Consequently
$$
 -f'(0)\ge (3.8v/(6h)-s(h-1))/2>0.045,\qquad
 |f''|\le (s+3s(h-1)+2s(h-1)^2)/2.
$$
The tangent is physical at $g=0.2$ since $|f'(0)|\le(s+s(h-1))/2$. The endpoint bounds certify bare at $g=0.01$ and ultrastrong accuracy at $g=30$ (the bare and tangent errors there exceed tolerance by the slope and endpoint bounds). At $g=0.2$ Taylor error is below $0.002$ and bare error above $0.007$. At $g=2.5$, Jensen on the one-jump integral gives $f\ge v e^{-4.4g/6}/(2h)>0.010$. Convexity on $0\le4u(1-u)\le1$ bounds it above by
$$
 [v(1-\tfrac23(1-e^{-0.95g}))+s-v]/2<0.032 .
$$
Here the tangent has negative off-diagonal, so all three errors exceed tolerance. Thus the intermediate classification can itself be certified from low-order data. The example uses no bath truncation.
