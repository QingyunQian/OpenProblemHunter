# An obstruction at every fixed field in dimensions three and four

The bounds in [bounds.md](bounds.md) leave open a low-temperature region. Here is a separate result that does not restrict the field strength or temperature. It concerns the response of the *Gibbs law* to modifying some field directions, not the residual error in a transverse projection.

Use the same gauge reduction as in [bounds.md](bounds.md). For any fixed array $B$ of bond phases the independent angles $\phi$ give unit field directions $r_i$ with magnitude of field $h>0$. Write $M=N^{-1}\sum_i s_i$. For unit $a$ and real $t$, let $F_t=\beta^{-1}\log Z_t$ be the total free energy with **added** Hamiltonian term $-tN a\cdot M$. Define
$$
 f=\tfrac12(F_t-F_{-t}),\qquad D_i f=f-\mathbb E_{\phi_i}f.
$$
Here the expectation in $D_i$ integrates only angle $i$, keeping all the others. $D_i f$ is measured by changing that one angle in the two probed free energies and centering the difference. All variances and norms below use the product angle law.

**Theorem.** For $d=3,4$ and fixed $\beta,h>0$, along every $t\to0$, $L\to\infty$,
$$
 \sup_{B,a}\frac{\mathbb E_\phi f^2}{N}\longrightarrow0.\tag{1}
$$
Let $\phi'$ be obtained by independently refreshing each angle with probability $\epsilon$, using an independent Haar draw. If the full mean square overlap in PC-90202 fails to go to zero, there is a subsequence and one coordinate $a$ on which, for $t=N^{-1/4}$,
$$
 \liminf \frac1N\sum_i\mathbb E_{B,\phi,\phi'}
 |D_i f(\phi)-D_i f(\phi')|^2\ \ge c>0
 \qquad \text{for every fixed }0<\epsilon<1.\tag{2}
$$
The same $c$ works for arbitrarily small $\epsilon$. In fact one can take a sequence $\epsilon_L\to0$ chosen sufficiently slowly. Thus uniform continuity in mean square of these single-site responses under sparse refresh would suffice for the full conjecture. This continuity is **not assumed to hold** in the proof of the alternative.

## 1. Local projection with exterior angles kept

This step adapts the [spin twist](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/22810929ccd4cb3d39592ef2b541f9dd3ab9a289/xy/torque.md) and the [four-dimensional variance argument](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/22810929ccd4cb3d39592ef2b541f9dd3ab9a289/xy/four.md) of Zhang and Cui. We keep a common exterior throughout a tree of boxes.

For a top cube $P$ of side $R$ let $E_P$ be the exterior of its radius-$R$ enlargement in the periodic sup metric. Use $4R\le L$ and $|t|R^2\le1$. For a descendant cube $C\subseteq P$ of side $l$ let $H_C$ be the part of $\mathbb E[F_t\mid\phi_C,\phi_{E_P}]$ odd under simultaneous addition of $\pi$ on $C$ only. At each fixed exterior,
$$
 \|H_C\|_\infty\le D_d l^{d-2},\qquad D_d=3^d(2d\pi^2+4)/4.\tag{3}
$$

Indeed take $\gamma_x=\pi(1-\operatorname{dist}_\infty(x,C)/l)_+$. Rotate spins and directions by $+\gamma$ or $-\gamma$. The two field terms are unchanged, the summed changes of each bond energy cost at most $\pi^2/l^2$, and the two probe changes cost at most $4|t|$ per site in the support. At most $2d(3l)^d$ edges meet it. Cauchy–Schwarz in the spin integral gives
$$
 F_t(\phi+\gamma)+F_t(\phi-\gamma)\ge2F_t(\phi)-4D_d l^{d-2}.
$$
The exterior stays fixed and both shifts act on $C$ by the same flip. Integrating the other angles, then repeating at the flipped argument, proves (3).

Given any $\delta>0$, one may choose a fixed integer ratio $A=R/l$ independently of $l$, so that for the partition into side-$l$ cubes,
$$
 \sum_{C\text{ bottom}}\mathbb E H_C^2 \le \delta R^d .\tag{4}
$$
For $d=3$ this holds with $A=1$ as long as $l\ge D_3^2/\delta$. In $d=4$ we include the details to make the conditioning precise. Partition recursively by a side ratio $q$ for $k$ levels, $A=q^k$. With the exterior fixed, the child variables $H_J$ are independent and symmetric and their projections satisfy $\mathbb E[H_C\mid\phi_J,\phi_{E_P}]=H_J$ for $J$ a child of $C$. The latter follows since flipping the other angles of $C$ preserves their integrated law. With $S=\sum_{J}H_J$ one has
$$
 \mathbb E H_C^2=\sum_J\mathbb E H_J^2+\mathbb E(H_C-S)^2
$$
conditionally on this exterior.

For any $\eta\in(0,1)$, take $q\ge\sqrt{8/\eta}$ and normalize the sum to $Y=S/(D_4\sqrt{|C|})$. Its independent symmetric summands have magnitude at most $q^{-2}$. If $v=\mathbb E Y^2\ge\eta$, take $\lambda=4/v$. Then $v\le1$ and for each summand $X$, $|\lambda X|\le1/2$. The power series for $\cosh$ gives $\log\mathbb E e^{\lambda X}\ge3\lambda^2\mathbb E X^2/8$ and $\log\mathbb E e^{2\lambda X}\le3\lambda^2\mathbb E X^2$. Thus $\mathbb E e^{\lambda Y}\ge e^{3\lambda/2}$, $\mathbb E e^{2\lambda Y}\le e^{48/v}$. The restriction to $Y\le5/4$ contributes at most half the first lower bound since $\lambda\ge4$. Cauchy–Schwarz gives $\Pr(Y>5/4)\ge e^{-48/\eta}/4$. On that event the residual exceeds $D_4\sqrt{|C|}/4$ in absolute value by (3).

Define $V_j$ as the sum of conditional second moments at height $j$ above the bottom, divided by $D_4^2 |P|$. They increase from $V_0$ to $V_k\le1$. At height $j\ge1$ the average of $v$ over parents is $V_{j-1}$, and the fraction with $v\ge\eta$ is at most $64e^{48/\eta}(V_j-V_{j-1})$. Averaging in $j$ yields $V_0\le\eta+64e^{48/\eta}/k$. Choose $\eta$ small and $k$ large, then integrate over the exterior to obtain (4).

## 2. Collecting the global odd part

Use the product Fourier expansion with integer multi-index $\nu$. Write $S(\nu)=\{i:\nu_i\ne0\}$. By global rotation $F_{-t}(\phi)=F_t(\phi+\pi)$ so $f$ retains exactly the coefficients of $F_t$ with $\sum_i\nu_i$ odd. In particular it has zero mean. Each $H_C$ retains exactly those coefficients of $F_t$ supported in $C\cup E_P$ with $\sum_{i\in C}\nu_i$ odd. In particular a coefficient can be detected even when it involves distant sites outside the entire top box.

Fix an integer $K\ge1$. We show that the total squared mass of the coefficients of $f$ supported on at most $K$ sites is $o(N)$, uniformly. Take $J=2K^2$ scales with pairs $(l_j,R_j=A l_j)$ satisfying (4), chosen so $l_{j+1}>100R_j$. Choose $l_1\ge16$ large enough for the three-dimensional estimate if needed. All these lengths are fixed before taking the joint limit, so eventually $L\ge 8R_J$ and $|t|R_J^2\le1$.

For a given nonzero coefficient with $|S(\nu)|\le K$, call a scale bad if any pair of its sites is at periodic sup distance in $[l_j/8,4R_j]$. These intervals are disjoint. There are at most $\binom K2$ bad scales, leaving at least half the scales good. At a good scale, distance $<l_j/8$ partitions the support into clusters, by the triangle inequality and the gap in distances. Different clusters are at distance $>4R_j$. At least one cluster has odd total frequency. Fix a site in such a cluster.

Sum (4) over all $N$ translates of the top cube at this scale. There are at least $(R_j/2)^d$ placements with the chosen site in the middle portion of a bottom cube at distance at least $l_j/8$ from its complement. Indeed take the offsets in each bottom interval from $\lceil l_j/8\rceil$ through $l_j-1-\lceil l_j/8\rceil$, then allow all $A^d$ positions of the bottom cube within the top one. The whole cluster lies in that bottom cube, and all other clusters lie in $E_P$. Each such placement counts this coefficient by Parseval. This counting avoids any divisibility condition on the torus.

After dividing by $R_j^d$ and averaging the scales, (4) bounds the squared mass on supports of size at most $K$ by $2^{d+1}\delta N$. Sending $\delta$ to zero proves the claim. For the rest, resampling one angle changes either free energy by at most $2h$, so
$$
 \sum_\nu |S(\nu)|\,|\widehat f(\nu)|^2
 =\sum_i\|D_i f\|_2^2\le4h^2 N .
$$
The tail beyond $K$ is bounded by $4h^2N/K$. This proves (1).

## 3. Recovering both components from one-site curves

Fix $B$, all angles except $\phi_i$, and the two probes $\pm t$. Remove only the local field $hr_i$ at $i$ and denote the two resulting single-site distributions by $\nu_\pm$. For a probability $\nu$ on the unit circle put
$$
 Z_\nu(z)=\int e^{z\cdot s}\,d\nu(s),\qquad
 L_\nu(\alpha)=\log Z_\nu(\beta h e^{i\alpha})-\int\log Z_\nu(\beta h e^{i\omega})\,\frac{d\omega}{2\pi}.
$$
The centered difference $L_{\nu_+}-L_{\nu_-}$ is exactly $2\beta D_i f$ as a function of the single angle. The map $\nu\mapsto L_\nu$ into circle $L^2$ is continuous for weak convergence by compactness and boundedness of the kernel. It is injective. Equality of the centered curves forces proportional uncentered partition functions on the circle, and the common angular average $I_0(\beta h)$ fixes the proportionality. Their Fourier coefficients recover all Fourier moments of $\nu$ since $I_{|j|}(\beta h)>0$ for every $j$.

The map sending $\nu$ to the vector curve $\nabla_z\log Z_\nu(\beta h e^{i\alpha})$ is continuous into the uniform norm. Here the gradient is taken in the plane before evaluation on the circle. By compactness of the space of circle probabilities, the vector curve is uniformly continuous as a function of $L_\nu$ on its image. In particular along any sequence,
$$
 \frac1N\sum_i\mathbb E_{B,\phi}|D_i f|^2\to0
 \quad\Longrightarrow\quad
 \frac1N\sum_i\mathbb E_{B,\phi}|\langle s_i\rangle_t-\langle s_i\rangle_{-t}|^2\to0 .\tag{5}
$$
Indeed use the modulus on sites and other angles with single-angle $L^2$ difference below a fixed tolerance, and the bound two on the complement, whose averaged probability tends to zero by Markov. This step would fail if one first averaged the log curves over all the other angles.

Now suppose $\mathbb E|Q_L|^2$ stays bounded below on a subsequence. Pass to a further subsequence with $\mathbb E\langle|a\cdot M|\rangle_0$ bounded below by a positive constant for one fixed coordinate $a$, since $x^2\le|x|$ here. Conditional on $B$, the two free energies $F_{\pm t}$ have identical distributions by rotation and variance at most $4Nh^2$ by independent resampling. For $X=a\cdot M$, Jensen gives
$$
 \beta Nt\langle |X|\rangle_0\le\log 2+\beta(\max(F_t,F_{-t})-F_0)
 \qquad(t>0).
$$
Averaging, bounding the excess of the expected maximum over the common mean by $4h\sqrt N$ and using convexity of $F_t$ yields
$$
 \mathbb E\langle X\rangle_t
 \ge\mathbb E\langle |X|\rangle_0-\frac{\log2}{\beta Nt}-\frac{4h}{t\sqrt N}.
$$
For $t=N^{-1/4}$ the right hand side stays positive. Rotation gives $\mathbb E\langle X\rangle_{-t}=-\mathbb E\langle X\rangle_t$. By (5) and Cauchy–Schwarz, the liminf of the left side of (5) is therefore strictly positive.

## 4. Sparse refresh

For each fixed $B$ and $\epsilon>0$ the sum of cross terms in the left side of (2) is governed by
$$
 \sum_i\mathbb E_{\phi,\phi'}[D_i f(\phi)D_i f(\phi')]
 =\sum_{\nu}|S(\nu)|(1-\epsilon)^{|S(\nu)|}|\widehat f(\nu)|^2
 \le \epsilon^{-1}\mathbb E_\phi f^2 .
$$
This follows directly by conditioning on which coordinates were refreshed. By (1), divided by $N$ this vanishes uniformly in $B$. Both diagonal terms have strictly positive liminf by Section 3. This proves (2), including for any $\epsilon_L$ tending to zero slowly enough that $\sup_B\mathbb E_\phi f^2/(N\epsilon_L)\to0$.

The distinction between (1) and the premise of (5) matters. Fourier coefficients in the latter are weighted by their support sizes. A bound on the unweighted sum alone cannot rule out contributions concentrated on supports growing with volume.
