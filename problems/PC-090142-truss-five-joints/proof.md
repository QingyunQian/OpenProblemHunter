# The five-joint Michell cantilever has a global optimum above the target

I use the definitions and units of [PC-90142, proposal #1774](https://github.com/OpenRSI-Foundation/physics-commons/issues/1774) and its [pinned specification](https://github.com/yuema137/physics-commons-tasks/blob/df5bca211c435c2e3e1af9bd97708b49a1cb4e97/tasks/michell-joint-limited/task.md). Write $V_5$ for minimum volume with real coordinates and at most five joints. Then

$$
43.579105575998854953947811171126
< V_5 <
43.579105575998854953947811171127.
$$

The unrestricted rational infimum is the same. In particular, no valid file can beat the strict target $3483593/80000=43.5449125$. This is a negative result for the five-joint target. It is consistent with the published rounded percentage in [Fairclough and Gilbert, Table 2](https://eprints.whiterose.ac.uk/id/eprint/152827/8/Fairclough-Gilbert2020_Article_LayoutOptimizationOfSimplified.pdf).

## 1. Scope and static duality

Translate vertically by $-5/2$. Label the supports $A=(0,-1)$ and $B=(0,1)$ and the loaded point $C=(5,0)$. Moment balance about either pin requires the other pin. There are at most two further nodes $P=(x,y)$ and $Q=(u,v)$, with $x,u\in[0,5]$ and $y,v\in[-2,2]$. A missing node may be represented by an isolated dummy. Sort by horizontal coordinate to get $x\le u$. By reflecting in the horizontal axis and reversing all force densities, if necessary, take $y\le0$. This operation preserves the prescribed load, volume and intersection counts.

The bar $AB$ has no effect on free equilibrium. Write $m_{ij}$ for the six-component column with the vector $p_j-p_i$ at $i$, its negative at $j$, omitting support entries and using order $C,P,Q$ with horizontal first. Write $l_{ij}=\|p_j-p_i\|^2$ and $b=(0,2,0,0,0,0)^T$. An admissible design satisfies

$$
 \sum_e m_e t_e=b,\qquad V=\sum_e l_e |t_e|,
$$

up to the optional nonnegative volume of $AB$. Any displacement field $U$ with supports fixed and

$$
 |m_e^T U|\le l_e
$$

for the allowed bars proves $V\ge b^TU=2U_{C,y}$ by multiplication and summation. This works also for mechanisms, collinear nodes and redundant members. In particular the global argument never assumes that a layout is statically determinate.

## 2. Global exclusion by a finite cover

Let $c$ be the four rational coordinates

$$
 (2.07860046652308377,-0.89557841887426977,\ 
 3.57569763764422033,0.98527684491225857)
$$

and $K=\{z:\|z-c\|_\infty\le 0.036\}$, with $z=(x,y,u,v)$. Outside $K$ the supplied certificate proves

$$
 V\ge 43.579106. \tag{1}
$$

Each row of [cover.txt](cover.txt) starts with a binary path. Start at $[0,5]\times[-2,2]\times[0,5]\times[-2,2]$, bisect cyclically in $x,y,u,v$, and select the lower closed half for 0 and the upper closed half for 1. There are 12,236 leaves, of depth at most 35. The first verifier traverses this partition recursively and discards only cells disjoint from $x<u,\ y<0$. The closed leaf boxes thus cover the closure $x\le u,\ y\le0$. Only geometric coverage uses this closure step. All inequalities on each included box are verified right up to its boundary.

Each leaf has one of three forms.

- **12,072 leaves with one field.** All nine pairs other than $AB$ are allowed.
- **146 leaves with two fields.** Throughout the box the segments $AQ$ and $BP$ cross strictly in their interiors. The first field permits every edge except $AQ$ and the second every edge except $BP$. If both edges are present, all five nodes are real nodes. In an admissible layout the interior crossing cannot coincide with an existing node, since bars cannot pass through nodes. Hence the crossing would give a sixth joint, even if other bars also crossed there. This proves the required disjunction. If a dummy was used, one edge is already absent.
- **18 leaves without a field.** They lie within 0.035 in maximum norm of $(2.079,-0.896,3.576,0.985)$, hence inside $K$. Section 3 covers the whole cube.

For the two-field case the orientation tests are $x,u>0$, $u(y+1)-x(v+1)<0$ and $x(v-1)-u(y-1)>0$. These say $B,P$ lie on opposite sides of $AQ$ and $A,Q$ on opposite sides of $BP$. Each test is multi-affine in the box coordinates, so all sixteen corner tests suffice.

### The integer field certificate

Normalize each cell affinely to $s\in[-1,1]^4$. A field consists of 25 signed integers in groups of five for $U_{C,x}, U_{P,x},U_{P,y},U_{Q,x},U_{Q,y}$, respectively. Each group gives the coefficients of $1,s_1,s_2,s_3,s_4$ divided by $10^{10}$. Set $U_{C,y}=21.789553$ throughout. The remaining fields at $A,B$ vanish. Thus the work is the right side of (1).

Each $l_e\pm m_e^TU$ has degree at most two in each variable. The Bernstein coefficients of $1,s,s^2$ on $[-1,1]$ at degree two are $(1,1,1),(-1,0,1),(1,-1,1)$. The tensor-product basis is nonnegative and sums to one. At a coefficient index in $\{-1,0,1\}^4$ evaluate the quadratic there but replace each $s_i^2$ for a zero index by $-1$. When the position difference is independent of a variable, the residual is affine in that variable and its endpoints suffice. An identically zero displacement difference automatically satisfies the constraint, including at coincidence.

[verify.py](verify.py) uses these formulas with position scale $2^{16}$, displacement scale $10^{10}$ and exact integer cross-multiplication. [second.py](second.py) instead checks prefix-freeness, integrates the intersection of each box with $x\le u,\ y\le0$, and checks that the sum is exactly 100. Disjoint interiors and full volume imply coverage by the finite closed union. The second implementation samples the two residuals on all $3^4$ tensor points, then applies the univariate transform $(a,b,c)\mapsto(2a,4b-a-c,2c)$ along each dimension to recover twice the Bernstein coefficients per pass. It uses position scale $2^{15}$. Both checks use arbitrary-precision integers. The LP solver that discovered these coefficients is unnecessary for verification.

## 3. Exact local optimization

The local verification in [core.py](core.py) uses rational polynomials. Every decimal in the following proof denotes an exact rational number. For a polynomial expanded as $p(c+h)=\sum_\nu a_\nu h^\nu$, bound its deviation from the constant by

$$
 \sum_{|\nu|>0}|a_\nu|(0.036)^{|\nu|}.
$$

This is the operation called bound in the code. All signs used below are strict, with integer or rational tests.

Use the six edges

$$
 E=(AP,BQ,BP,CP,CQ,PQ)
$$

in this order. The program checks that the whole cube is inside the domain, every orientation of three distinct points has constant nonzero sign, and each pair of disjoint edges of $E$ is separated by a supporting line of one of the two edges. Thus these six bars are admissible throughout the cube.

Let $M$ have columns $m_e$ for $e\in E$. Let $D$ be its determinant with the sign chosen positive at $c$. The code verifies $100<D<130$ throughout $K$. Put $B_0=DM^{-1}$ and $\tau=B_0 b$. The entries of $B_0$ are polynomials and $MB_0=DI$ is checked symbolically. The signs of $\tau$ are

$$
 \eta=(-1,+1,+1,-1,+1,-1)
$$

throughout $K$. With $w_e=\eta_e l_e$ set

$$
 N=w^T\tau,\quad f=N/D,\quad U=B_0^Tw/D .
$$

The solution $t=\tau/D$ has volume $f$. For $e\in E$, $m_e^TU=w_e$. For the omitted edges $AC,BC,AQ$, the polynomial tests give $D l_e\pm m_e^TB_0^Tw>0$. The dual work is $f$. Thus $f$ is the pointwise optimal volume among **all** admissible layouts in this cube, and the strict slacks force the unused bars to carry zero force at equality. The six active densities are unique by invertibility.

### Isolating the minimum

Put $W=f(c)$ and $G=N-WD$. The program checks

$$
 G(c)=0,\qquad \|\nabla G(c)\|_2<2\cdot10^{-15},\qquad \nabla^2G\succeq I \quad\text{on }K .
$$

For the last test write the Hessian as its constant and linear terms about $c$ plus a remainder. The largest absolute row sum of the symmetric remainder is below 12 by the polynomial bound above. At each of the sixteen cube corners the affine part minus $13I$ has all four leading principal minors positive. Sylvester's criterion and convexity extend this positive definiteness to the entire cube. The remainder can lower the smallest eigenvalue by at most 12.

Consequently for $h=z-c$,

$$
 G(z)\ge \nabla G(c)^T h+\tfrac12\|h\|_2^2\ge -\tfrac12\|\nabla G(c)\|_2^2.
$$

Dividing by $D>100$ gives $f(z)>W-2\cdot10^{-32}$. A minimum exists by compactness of the cube. By (1) and $W<43.579106$ it is global. The program compares $W-2\cdot10^{-32}$ and $W$ with the two reported endpoints using exact rationals. In particular, the design at $c$ lies within $2\cdot10^{-32}$ of optimal volume.

For uniqueness, any $f(z)\le W$ forces $\|h\|_2<4\cdot10^{-15}$ by the first quadratic inequality. Thus every minimizer is interior. Let $\lambda$ be the attained minimum. Each entry of $\nabla^2D$ has absolute value below $10^4$ on the cube, as checked in the code. Hence

$$
 \nabla^2(N-\lambda D)=\nabla^2G+(W-\lambda)\nabla^2D\succ0
$$

because $0\le W-\lambda<2\cdot10^{-32}$. Two different zeros of this nonnegative strictly convex function are impossible. This also specifies the exact value implicitly as the unique $\lambda\in[W-2\cdot10^{-32},W]$ for which $N-\lambda D$ has a stationary zero in $K$. Strict convexity holds for each number in this interval. The uniqueness concerns the active design after sorting and reflection, ignoring unused zero-force bars.

The nearby rational points in $K$ give admissible layouts and the formula $\tau/D$ gives rational densities there. Continuity proves equality of the unrestricted rational infimum and the real minimum. No claim of rational attainment is needed. The universal lower bound covers the verifier's finite input budget as well.

## 4. Meaning of the checker output

The example at $c$ in [submission/truss.json](submission/truss.json) uses the original unshifted coordinates. The [proposer's checker](https://github.com/yuema137/physics-commons-tasks/blob/df5bca211c435c2e3e1af9bd97708b49a1cb4e97/tasks/michell-joint-limited/verifier/check.py) reports five nodes, no crossings and a valid design, with the expected false improvement flag. It checks feasibility and volume. The universal exclusion is the separate proof above. The argument does not use a four-joint lower bound or assert anything about attainability of the targets at six through eleven joints.
