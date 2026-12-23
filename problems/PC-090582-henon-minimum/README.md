# PC-90582 · The unique minimizing measure for the classical Hénon map

Qingyun Qian and Huai-Ming Yu

We solve both parts of [Yue Ma's question](https://github.com/OpenRSI-Foundation/physics-commons/issues/4201). For $a=7/5$, $b=3/10$, let

$$
H(x,y)=(1-a x^2+y,bx).
$$

On the maximal invariant set $\Lambda$ of Hénon's quadrilateral, the **unique** invariant probability measure minimizing the mean of $x$ is the uniform measure on the specified orbit of least period eight. Define $`c_*`$ exactly as the mean of the isolated root in Section 1 for [seed8](seed8). Then

$$
0.080982337032399370 < c_* < 0.080982337032399372 .
$$

Among distinct orbits of least period at most 30, the next mean is attained by a single orbit of least period **24**, specified by [seed24](seed24). Its mean is in $`(0.084240019920539742,0.084240019920539743)`$. Its difference from $`c_*`$ lies strictly between $0.003257682888140370$ and $0.003257682888140372$. A third orbit, of period 25 with mean in $`(0.084605386133212742,0.084605386133212743)`$, is specified by [seed25](seed25). All others through period 30 have mean above $0.08461$. This gap is for that periodic list only. Convex mixtures alone would rule out a positive gap over all invariant probabilities.

The main certificate is a bounded Borel function $U$ with $`x-c_*+U-U\circ H\ge 0`$ on $\Lambda$, strictly positive off the eight points. A local quadratic cancels the errors that would otherwise accumulate each time the orbit passes through a mesh cell. A finite system of difference inequalities joins these quadratics to the rest of the set. The finite-period calculation in Section 5 is separate.

## Reproduction

Run `python3 -B replay.py` in this directory with standard Python 3.10 or later, assertions enabled. Compare with [results.txt](results.txt). The implementations use unbounded integers and rational arithmetic. They read only the three decimal seed files. No numerical library, external orbit table, solver or network connection is required.

- [verify.py](verify.py) alone proves the all-measures statement.
- [gap.py](gap.py) certifies the first three orbits through period 30.
- [audit.py](audit.py) cross-checks the main inequality with different enclosures and a different mesh. [audit_gap.py](audit_gap.py) cross-checks the periodic exclusion by a secant identity.

The floating-point fits in the [discovery record](trace/events.jsonl) supply candidates only. Every parameter used in the proof is checked anew. There is no official problem checker.

## 1. Isolating the orbits

We use the quadrilateral $R$ in [Hénon, Commun. Math. Phys. 50 (1976), p. 76, Eq. (14)](https://math.stonybrook.edu/~ebedford/PapersForM655/MHenon.pdf), with vertices in order

$$
(-1.33,0.42),\quad(1.32,0.133),\quad(1.245,-0.14),\quad(-1.06,-0.5).
$$

All decimal inputs here are rational. The map is invertible, and we only need that the entire two-sided orbit of every point of $\Lambda$ lies in $R$. The negative fixed point is outside this region. Replacing the region by a large square without any further restriction would change the answer.

Read indices modulo $n$. A cyclic vector $X$ specifies the points $`p_i=(X_i,bX_{i-1})`$ precisely when

$$
F_i(X)=X_{i+1}-1+aX_i^2-bX_{i-1}=0.
$$

For $n=8,24,25$ let $z$ be the corresponding seed. As additional tests for $n=16,24$, repeat the eight entries. With $`C=DF(z)^{-1}`$, $`m=\|C\|_\infty`$ (maximum absolute row sum), $\epsilon=10^{-19}$, the exact tests in `root` are

$$
m(\|F(z)\|_\infty+a\epsilon^2)<\epsilon,\qquad
2am\epsilon<1,\qquad am(1/50+\epsilon)<1.
$$

Indeed $`m<9`$ for the eight-point seed and repetitions and for the primitive 24-point seed, and $`m<27`$ for the 25-point seed. Thus $`u\mapsto-C(F(z)+a u^{\circ 2})`$, with componentwise square, contracts the closed $`\epsilon`$-ball into its interior. Its fixed point gives $X=z+u$. If another root $z+v$ were within $1/50$ of $z$, subtracting the two fixed-point equations gives

$$
\|v-u\|_\infty\le am(1/50+\epsilon)\|v-u\|_\infty,
$$

so the two roots coincide. The repeated roots really are repetitions by uniqueness. The first coordinate of each primitive seed is separated from all its other entries by more than $2\epsilon$. The four signed edge tests on every corner of every point enclosure put the entire orbit strictly inside $R$. This also proves attainment. In particular the phase-zero point is within $10^{-16}$ in each coordinate of the one given in the question.

## 2. Exact cancellation near the orbit

In Sections 2–4 take $n=8$, $`c_*=\sum_i X_i/8`$ and $`J=DF(X)`$. Define

$$
h=-J^{-T}\mathbf{1},\quad s_i=\sum_{k=0}^{i-1}(X_k-c_*),\quad
g_i=(h_{i-1},h_i).
$$

These are exact functions of the root. To enclose $h$, put $h^0=-C^T\mathbf{1}$, $`\alpha=2a\epsilon\|C^T\|_\infty`$. Writing $`h=h^0-C^T(J-DF(z))^Th`$ proves invertibility and $`\|h-h^0\|_\infty<10^{-14}`$ by the two tests on $\alpha$ in `jets`.

For a displacement $`(u,v)`$ from $`p_i`$ put

$$
V_i(p_i+(u,v))=s_i+g_i\cdot(u,v)+q_i(u,v),\qquad
q_i(u,v)=A_i u^2+2B_i uv+D_i v^2.
$$

The rows of `Q` in [verify.py](verify.py) give $`(A_i,B_i,D_i)`$ in hundredths. They were found by targeting $2.7$ times the identity for the quadratic residual and rounding the solution. We now check their adequacy, without assuming the fitted equations hold.

Write $j=i+1$, $`f=-2aX_i`$. The next displacement is $`(fu+v-au^2,bu)`$. In $`x-c_*+V_i-V_j\circ H`$ the constants cancel by the definition of $s$, the $v$ coefficient is zero, and the $u$ coefficient is $`1+h_{i-1}+2aX_i h_i-bh_{i+1}=0`$ by the adjoint equation. The residual equals

$$
q_i(u,v)+a h_i u^2-q_j(fu+v,bu)
+2a u^2[A_j(fu+v)+B_j bu]-a^2 A_j u^4.
$$

Let $`D_{11},D_{12},D_{22}`$ denote the symmetric matrix entries of its quadratic part. On $`|u|,|v|\le\rho=1/10`$, the absolute value of the last two terms is bounded by $Lu^2$, where

$$
L=2a\rho(|A_j f+B_j b|+|A_j|)+a^2\rho^2|A_j|.
$$

Rational intervals give $`D_{11}-|D_{12}|-L>9/10`$ and $`D_{22}-|D_{12}|>9/10`$ for every phase. Since $`2|uv|\le u^2+v^2`$, the residual is at least $`0.9(u^2+v^2)`$. This step works at arbitrarily small displacements. In particular no numerical tolerance is charged at a visit to the orbit.

## 3. A cover valid for every orbit

Set $N=512$. Cell $`(i,j)`$ is defined by $i=\lfloor Nx\rfloor$, $j=\lfloor Ny/b\rfloor$. Use closed boxes for all bounds and the floor convention to assign a unique cell. Since the previous point lies in $R$, both $`|x|`$ and $`|y/b|`$ are below $1.34$. Every vertex of $R$ satisfies $x+0.3y\ge-1.21$. We therefore start with all the corresponding index pairs satisfying

$$
100(i+1)+9(j+1)\ge -121N.
$$

Let $m,M$ be the smaller and larger of $`i^2,(i+1)^2`$. These really are the extremes of the scaled square, since zero is a grid boundary. Every possible image has cell $`(k,i)`$ with

$$
N+\left\lfloor\frac{3jN-14M}{10N}\right\rfloor
\le k \le
N+\left\lfloor\frac{3(j+1)N-14m}{10N}\right\rfloor .
$$

Draw all these directed edges inside the current cover. Intersecting the cover with the set of all such destinations preserves every two-sided orbit by induction. No convergence assumption is needed. The verifier starts with 1,795,915 cells and retains 22,947 cells and 69,935 edges. In particular it never samples a trajectory to decide which cells to include.

## 4. Gluing the local inequalities

Label a cell $P$ with phase $i$ if its whole box lies in the radius-$`\rho`$ square at $`p_i`$, as certified using the root enclosure. At most one phase qualifies, checked explicitly. Let $`V_P=V_i`$ there, and let $`V_P=0`$ on unlabelled cells. With $S=10^9$, take integer bounds $`\ell_P\le S V_P\le r_P`$ by outward rounding on the closed box. The scale affects only these bounds and the graph potentials. It never replaces the exact polynomial inside the function.

For an edge $P\to Q$ from a labelled cell to the next phase set $`d_{PQ}=0`$. There are 12,081 such edges. Otherwise, with $i$ the first cell index of $P$ and $\bar c$ the upper endpoint for $`c_*`$, put

$$
d_{PQ}=\lfloor S i/N\rfloor-\lceil S\bar c\rceil+\ell_P-r_Q-100000 .
$$

The routine `potential` starts with integer heights zero and lowers a destination height whenever $`w_Q>w_P+d_{PQ}`$. The proof uses only the final check of **every** inequality $`w_Q\le w_P+d_{PQ}`$. The search order and iteration cap are immaterial. For $z\in\Lambda$ in cell $P$ define

$$
U(z)=V_P(z)+w_P/S .
$$

This finite piecewise polynomial is bounded and Borel even on all grid lines. On a next-phase edge the inequality of Section 2 survives addition of the heights. On every other edge the residual $`x-c_*+U(z)-U(Hz)`$ is at least $10^{-4}$. Thus the residual is nonnegative everywhere and can vanish only on the specified orbit. Its integral against an invariant probability is exactly the mean of $x$ minus $`c_*`$. The orbit measure gives equality, and any measure giving equality must be supported on those eight points. Invariance forces the eight masses to be equal.

## 5. The gap through period 30

We now give a separate exhaustive exclusion below the rational cutoff $T/10^5$ with $T=8461$. It suffices to isolate every orbit at or below this threshold. We do not need a list of orbits with larger means.

1. **Force a visit.** Let $`i(P)`$ denote the first index and $D$ the set of cells with $`i(P)<-5N/4`$. On the subgraph avoiding $D$ a second checked potential uses edge weight $`10^5 i(P)-TN-1`$. Summing around any cycle gives a strictly larger mean than the cutoff, since $`x\ge i(P)/N`$. A low periodic orbit can therefore be rotated to start in $D$.
2. **Bound every phase.** Give each edge cost $`i(P)`$. Compute by successive minimization the least cost $`f_j(P)`$ from $D$ to $P$ in exactly $j$ steps and $`b_k(P)`$ from $P$ to $D$ in exactly $k$ steps. The finite infinity sentinel can only lower these bounds. For a closed path of length $n$ below or at the cutoff, phase $j$ must satisfy

   ```math
   10^5(f_j(P)+b_{n-j}(P))\le TNn.
   ```

   The two paths may end and start at different cells of $D$, which only enlarges the cover. Enclose the union of the retained $x$ intervals for each phase by its hull. Only lengths $8,9,16,17,24,25,26$ survive.
3. **Contract and bisect.** With $`U_0=10^{10}`$ the integer intervals in `sift` enclose the scaled coordinates $`t_i=U_0 X_i`$. Reject a box if the sum of its lower endpoints exceeds the permitted total. Intersect with the outer bounds from

   ```math
   14 t_i^2=U_0(10U_0+3t_{i-1}-10t_{i+1})
   ```

   and from the same identity solved forward for $`t_{i+1}`$. A negative upper bound on the square excludes the box. Integer square roots round down for the inner forbidden interval, retaining either sign if possible. For the outer endpoint we need an **upper** bound on the real square root. The implementation uses one plus the floor there. All lower endpoints round down and all upper endpoints round up. If a surviving box is not inside a uniqueness ball of Section 1, split a widest interval into two closed halves sharing the splitting point. The code fails on an unresolved box at unit resolution.
4. **Identify the survivors.** Every leaf was excluded or lay within $1/50$ in sup norm of a cyclic shift of the appropriate seed, including repetitions. Multiple leaves can certify the same orbit. This proves that only the three listed orbits of least periods eight, 24 and 25 occur below the cutoff. Subtracting the first two mean enclosures directly gives the interval in the theorem.

## 6. A second check of the global certificate

The audit uses two initial values and the second-order linear recurrence to invert the cyclic derivative by shooting. Both inverse norms (original and transposed) are below 40. With root radius $10^{-18}$ the transpose inverse at the true root has norm below 41 by the geometric series, so the displayed residual tests enclose the rounded adjoint within $10^{-8}$. The quadratic is checked on the axes and their sum. Endpoint interpolation in $f$ for the first diagonal term loses at most $10^{-30}$ by its second derivative bound of 8, leaving a strictly positive margin.

This time we refine meshes from 25 to 400, use the supporting line of $AD$, discard only cells without a predecessor or successor, and evaluate each patch at cell centres. At the centre both coordinate offsets are below $0.09$ in magnitude. Throughout the box the two first derivatives have magnitude below 5. Centre-to-corner variation costs at most $`5(0.5+0.15)/400`$, and shifting the root and adjoint within their enclosures costs less than $10^{-7}$, together below $4/400$. The edge computation rounds the mean strictly upward to $0.08098234$. The resulting 51,475 constraints are checked by raising source heights. This second calculation shares the candidate and proof idea, but does not import the main implementation.

For a second exclusion through period 30, [audit_gap.py](audit_gap.py) uses that 400 mesh and splits paths according to their **minimum** first index. The checked potential forces the index divided by 400 below $-1.24$. It falls into $`[-1.40,-1.27)`$ or $`[-1.27,-1.24)`$. Start at such a minimum, end in the same bin and discard all vertices below the bin. After the path bounds, this implementation uses no square roots. In a sign-definite interval for $t$ with midpoint rounded down to $m$, intersect with the enclosure from $`t=m+(t^2-m^2)/(t+m)`$ using the two neighbors to bound $t^2$. A split covers both children including their common endpoint. The alternative implementation reuses the isolated-root tests. During development an inward rounding bug in the first square-root prototype hid the 24-cycle. This is why the two independent interval reductions are both included. Only the corrected runs in [results.txt](results.txt) support the result.

## Scope and prior work

The [problem page](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90582) and [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/4201) provide the candidate and the numerical comparison. The proposal credits earlier rigorous periodic enumeration to Galias. Neither those tables nor any conjecture about the attractor's hyperbolicity enters our proof. The new statements here are the exact global minimum and uniqueness, and the next two certified orbits and the separation through period 30.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms.
