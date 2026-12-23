# Linear spectral support with a simultaneous weight floor in monitored Haar chains

[PC-90566](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90566) · [Prior result #4822](https://github.com/OpenRSI-Foundation/physics-commons/issues/4822) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/2071c50f90cda5dd318b3d6e55e7808f1b8e28ce/problems/PC-090566-monitored-cones)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For every fixed q≥2, at any t≥L and sufficiently small fixed measurement rate, with probability 1−exp(−Ω(L)) there are q^Ω(L) eigenvalues at least q^(−O_q(L²)). This holds uniformly in the entering pure state. The bound on individual weights is too small to imply a positive von Neumann entropy density.

## Argument

We keep measurements at positive density and control a different spectral regime from the entropy estimate in [#4822](https://github.com/OpenRSI-Foundation/physics-commons/issues/4822). Exact rank by path routing is familiar from the minimal-cut picture of [random circuits](https://arxiv.org/abs/2207.14280). The point here is a lower floor on exponentially many **normalized** weights under the actual outcome law, independent of how long the chain ran. Use natural logs.

### Routing in the last layers

Use $h=\lfloor L/32\rfloor$ and consider only the last $2h+1$ layers. Gates are vertices, unmeasured qudit wires are unit-capacity edges and a measured wire is broken by a ket and bra. We construct a subnetwork, independent of the input. Place $2h$ consecutive gate vertices in the final layer, h strictly on each side of the center, using the closest such gates and skipping a crossing gate if present. If there is a crossing gate, instead include it as one extra middle vertex with no terminal. Use the same columns every second layer going back to depth $2h$. All sites used are interior. This gives an ordinary rectangular grid of height $h+1$ with top left and right groups of h vertices. Attach one final output wire from each group vertex as terminal. Join the left terminals to one source and the right terminals to one sink.

Each horizontal grid edge between adjacent gate columns runs via the intermediate gate halfway between them one layer **earlier**, using two wires. For the bottom row use the intermediate gate one layer later instead. A vertical grid edge uses the halfway-depth gate one column-site to its right and two wires. All these are unoriented tensor-network paths. Every microscopic wire participates in at most four coarse edges, counting the terminal connections. Declare a coarse edge open if all of its wires avoid measurement. We allow $p\le2^{-80}$.

If the coarse open cut has size below $h/2$, a simple dual path from the gap between terminal fans to the remaining outside boundary has fewer than $h/2$ open crossings. More explicitly, color a minimum-cut partition by source and sink. Through faces connect transitions around their boundaries in pairs. The interface starting in the gap ends on a side or the bottom, since the two constant-color wired arcs are separated by just two outside gaps. Equivalently add an exterior source-sink edge and take a dual separating cycle through that edge, then remove it. Interior faces are squares, fan triangles or the bounded gap face. Such a path crosses at least h edges: the full rectangle has h edge-disjoint left-right paths, dropping the i-th terminal from the center on each side to depth $i-1$ and joining across that row. For length j the number of simple paths is at most $8^{j+1}$ by bounded face size away from the exterior endpoint. At least $j/2$ edges would have to fail, requiring at least $j/8$ different measured wires among at most $2j$ wires. Thus failure probability is bounded by $\sum_{j\ge h}8^{j+1}4^j p^{j/8}$, exponentially small. Each coarse path lifts to a walk. Any microscopic cut cuts at least a quarter of the coarse flow by the congestion bound. Integral max flow gives at least $k=\lfloor h/8\rfloor$ edge-disjoint paths connecting opposite surviving outputs.

### A polynomial witness independent of the past

Condition on any earlier trajectory and on these last masks. Fix any string of the last outcomes. Allow arbitrary complex gate matrices of operator norm at most one for a reference evaluation. Idle boundary wires can be absorbed by using the **first two** layers to reset the state before routing. To avoid using either reset layer in the rectangle, use the last $2h+3$ layers in all that follows. Every site encounters a reset gate. At its first gate project the input onto a chosen computational value, then send a specified basis value to the next wire. Choose all values consistently with the record. If an idle wire is measured repeatedly without a gate, inconsistent labels have probability zero and are ignored. Among the input strings compatible with any leading idle measurements let M be the largest absolute input coefficient. For these records M is positive and every actual probability is at most $q^L M^2$.

At each routing vertex connect paired legs by Kronecker deltas, using two such factors at a double visit. Fix all other legs to consistent basis values. This gives exactly k Bell links times local basis vectors. The resulting local matrix before rescaling has norm at most q by Frobenius norm. Scale every gate by $1/q$ if necessary, with the reset maps chosen as single-entry matrices. Thus for g gates the reference amplitude matrix has Frobenius norm at least $M q^{-g}$, with $r=q^k$ equal squared Schmidt weights after normalization. Set unused external outputs to basis states. No initial entanglement assumption enters.

For the vector F of all order-r minors each gate has holomorphic degree at most r. A tuple of unitaries with at least the reference norm of F exists. Indeed project along this vector, take singular value decompositions of each contraction and apply the maximum principle in its diagonal entries. By the negative moment argument of [#4828](https://github.com/OpenRSI-Foundation/physics-commons/issues/4828),
$$
 \mathbb E_{\rm Haar}\|F\|^{-1/(2r)}
 \le C_q^g(M q^{-g}r^{-1/2})^{-1/2}.
$$
For clarity write each gate as a maximizing unitary times a Haar conjugate of diagonal phases. The Weyl density is at most $2^{d(d-1)}/d!$ relative to independent phases for $d=q^2$. For each phase the negative moment costs at most two by factoring a degree-r polynomial, using Hölder and integrating $|\sin(t/2)|^{-1/2}$. Thus $C_q=2^{d^2}$ suffices.

If the normalized elementary symmetric sum $e_r$ is below $q^{-A rL^2}$ then $\|F\|\le(q^{L/2}M)^r q^{-A r L^2/2}$. By Markov the Haar probability is at most $C_q^g q^{g/2+k/4+L/4-A L^2/4}$. Summing over at most $q^{L^2}$ records, which also bounds the effect of Born weighting, and using $g\le L^2$, take $A=16+8\log_q C_q$. This leaves probability exponentially small in $L^2$. If the eigenvalue of index $\lfloor r/2\rfloor+1$ is below $q^{-(2A+4)L^2}$, the total tail there is at most $q^{L/2-(2A+4)L^2}$. Every product in $e_r$ uses at least half its factors in this tail, giving a contradiction by summing over tail counts. This yields the announced floor. It is a small-weight result, compatible with a nearly pure leading eigenvalue.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
