# The leading constant when the cycle rank grows

We use the notation of the [fixed-rank solution](README.md). Write $m=n+r-1$ and $K=K_E^{\rm nb}$. In the joint limit
$$
r\longrightarrow\infty,\qquad r=o(n),
\qquad \boxed{B_r(n)=(1/4+o(1))mr.}
$$
The upper estimate $B_r(n)/m\le r/4+O(\sqrt r)$ holds uniformly for all admissible orders and ranks $r\ge 2$. The matching lower construction uses a chain of cycles. It addresses the leading coefficient and does not assert exact winners in this limit.

We derive an identity for the score matrix on **every** core and use a small tree connecting sampled terminals. For comparison, [Li, Sun and Yang, Section 4](https://arxiv.org/pdf/2612.12817v1) use a resistance comparison on a graph of directed edges. The network below has one vertex per core vertex and one additional node per core edge. The identity includes a separate term for the orientation of a target.

## 1. Network formula

Retain both incidences of each core edge $e$, including loops. For an incidence at vertex $v$, install a resistor
$$
a_v=\tfrac12-1/d_v\in[1/6,1/2)
$$
from $v$ to a new node $p_e$. Denote effective resistance in this network by $\mathcal R$. For $e=uv$ put $s_e=a_u+a_v$ and $C_e=(s_e-\mathcal R(u,v))/s_e^2$. This gives $C_e=1/s_e$ on loops and zero on bridges. In all cases $0\le C_e\le3$.

**Identity.** The quadratic form of Section 1 of the main proof satisfies
$$
 Q_{ef}=2+2\mathcal R(p_e,p_f)+(C_e+C_f)/2. \tag{1}
$$
Consequently, if $e,f$ are chosen independently with probabilities $x_i/m$ given by the subdivided lengths, then
$$
 (K+1/2)/m=1+\mathbb E\mathcal R(p_e,p_f)+\tfrac12\mathbb E C_e. \tag{2}
$$

### Proof of the identity

For any zero-sum vector $l$ on the arcs let $F=Zl$, so $(I-P)F=l$. At every vertex put $A_v$ equal to the mean of $F$ over its outgoing arcs. On an oriented edge $i:u\to v$ set
$$
y_i=\frac{d_u}{d_u-1}(F_i-A_u).
$$
The outgoing $y_i$ sum to zero at each vertex. With $\bar i$ the reverse arc, $(PF)_i=A_v-y_{\bar i}/d_v$. Thus
$$
y_i+y_{\bar i}=l_i+l_{\bar i},\qquad
A_u-A_v+a_u y_i-a_v y_{\bar i}=(l_i-l_{\bar i})/2.
$$
The energy satisfies
$$
l^\top(Z-I/2)l
=\tfrac12(\|F\|^2-\|PF\|^2)=\sum_{i:u\to v} a_u y_i^2 . \tag{3}
$$
For the last equality the means cancel and the coefficient is $[(1-1/d_u)^2-1/d_u^2]/2$. This derivation allows two different loop incidences at the same vertex.

For reversal-symmetric $l$, interpret $y_i$ as current from $p_e$ into $u$. The potential at $p_e$ equals $A_u+a_u y_i=A_v+a_v y_{\bar i}$. Thus (3) is exactly the electrical energy with injections $l_i+l_{\bar i}$ at the edge nodes and zero at original vertices.

For antisymmetric $l$, choose an orientation of each edge, let $g_e=l_i$ in that orientation and $j_e=y_i=-y_{\bar i}$. Write $D$ for the vertex-edge incidence matrix with positive sign at the tail and zero loop columns, $S=\operatorname{diag}(s_e)$. Then
$$
Dj=0,\qquad Sj=g-D^\top A,\qquad DS^{-1}D^\top A=DS^{-1}g.
$$
For $g$ a coordinate vector at $e=uv$, the dissipated energy is $j^\top S j=g^\top j=1/s_e-\mathcal R(u,v)/s_e^2=C_e$. Indeed the last equation injects $1/s_e$ at $u$ and removes it at $v$ on the series-reduced network, giving voltage difference $\mathcal R(u,v)/s_e$. For a loop the injection is zero. These energy evaluations also follow directly by summing voltage drops times currents.

Now choose $i$ over $e$ and $h$ over $f$ with independent uniform orientations, even for $e=f$. For $l=\delta_i-\delta_h$, the symmetric part injects one unit at $p_e$ and removes it at $p_f$. The antisymmetric part has two independent random signs of amplitude $1/2$ on the corresponding edge coordinates, added if the edges coincide. By linearity, all mixed terms in the expected energy vanish. Thus the orientation average of (3) is $\mathcal R(p_e,p_f)+(C_e+C_f)/4$. In the definition of $Q$ we have $l^\top H l-{\bf1}_{i=h}=l^\top(Z-I/2)l-1$. Summing the four entries gives (1). The score identity $x^\top Qx=2m(K+1/2)$ gives (2).

## 2. Connecting a small set of vertices

For any $b\ge2$ marked vertices of the core, allowing repetitions, there is a tree connecting all marks whose path lengths dominate effective resistance between them and whose total length is at most
$$
(r-1)/2+8b. \tag{4}
$$
To construct it take a tree in the core with the **fewest edges** connecting the distinct marks. If it has one vertex the claim holds. For each tree edge $uv$ give it length $(a_u+a_v)/h_{uv}$ where $h_{uv}$ counts **all** parallel edges of the core between $u$ and $v$. Splitting a unit flow equally between these copies along a tree path gives the stated domination. The electrical flow minimizes energy since its voltage drops sum to zero against any circulation.

Give each core vertex the budget $(d_v-2)/4$, totaling $(r-1)/2$. Charge each incident tree edge's share $a_v/h_{uv}$ to $v$. We bound the excess as follows.

* Call marks and vertices of tree degree at least three special. Every tree leaf is marked, so there are at most $2b$ special vertices with tree degrees summing to at most $5b$. Indeed the total excess above degree two on branch vertices is the number of leaves minus two. Set aside the specials and their neighbors in the tree. The latter add at most $5b$ vertices of degree two. The total charge at all vertices set aside is at most $(5b+10b)/2\le8b$.
* Every remaining tree vertex has tree degree two. At core degree $d_v\ge4$ the charge is at most $2a_v=(d_v-2)/d_v$, within budget. At degree three the charge is at most $1/3$, exceeding budget by at most $1/12$. If either tree edge has multiplicity at least two, the charge is at most $1/6+1/12=1/4$, also within budget.
* In the remaining degree-three case the spare incidence must lead outside the tree. A loop needs two spare incidences, and parallel copies are already handled. For an edge to a nonneighbor in the tree, the first intermediate vertex on the tree path is an unmarked degree-two vertex since the starting vertex was not set aside. Adding the edge and deleting that intermediate vertex and its two tree edges preserves connectivity of all marks with fewer edges, a contradiction. Thus charge the excess $1/12$ to the outside endpoint. An outside vertex can receive at most $d_v/12\le(d_v-2)/4$ in total.

This proves (4) without requiring bounded degrees or a simple core.

## 3. Average resistance and sharpness

Give each edge node $p_e$ an arbitrary fixed original endpoint $v(e)$. Its resistance to that endpoint is below $1/2$. Effective resistance satisfies the triangle inequality. For example, ground the intervening vertex $z$ and write $G$ for the inverse grounded Laplacian. Then $\mathcal R(u,v)=G_{uu}+G_{vv}-2G_{uv}\le G_{uu}+G_{vv}$ since a positive unit injection with return to ground has nonnegative potentials by the minimum principle. Consequently the expected resistance between independently drawn edge nodes exceeds that between their chosen endpoints by at most one.

Take $b$ independent samples of the endpoint distribution. For the realized list, connect it as in (4). Draw two sample indices independently and uniformly with replacement. A tree edge separating proportions $p$ and $1-p$ contributes its length with probability $2p(1-p)\le1/2$. The conditional mean resistance between these samples is therefore at most $(r-1)/4+4b$. Averaging over the list, the two indices are distinct with probability $1-1/b$, and conditional on distinct **indices** the two endpoints have the independent original law. Thus (2) gives the finite bound
$$
\frac{K+1/2}{m}\le\frac72+
 \frac{(r-1)/4+4b}{1-1/b}.
$$
Choosing $b=1+\lceil\sqrt r\rceil$ proves the asserted uniform upper estimate.

For the lower bound, form the core on a path of $r$ vertices with one loop at every vertex. Leave its $r-1$ connecting edges at length one, use triangles at the $r-2$ interior vertices and split $m-4r+7$ as evenly as possible into the two end cycle lengths $A,B$. For $m\ge4r-1$ this gives a simple graph of the required order and minimum degree. In the resistance network, from a terminal loop node to its vertex the two parallel resistors give $1/12$. The two terminal vertices contribute $1/6$ each along the connecting path and each internal vertex contributes $1/2$. Interior loops draw no current. Hence the terminal resistance is
$$
2/12+2/6+(r-2)/2=(r-1)/2.
$$
Keeping only the two ordered terminal pairs in the expectation and using $C_e\ge0$ yields
$$
\frac{B_r(n)+1/2}{m}\ge1+\frac{AB}{m^2}(r-1).
$$
As $r\to\infty$ with $r=o(n)$, $AB/m^2\to1/4$. The upper and lower estimates agree to leading order.

## Exact comparisons

Run **python3 resistance_check.py**. A grounded Laplacian calculation on the resistor network reproduces every entry of the transition-based score matrices for the 3, 15 and 111 cores in ranks two through four. Seven examples are checked directly by first-hitting equations on subdivisions. Five chains through rank twenty test the terminal resistance and the score bound. The code uses exact rational arithmetic and the shared linear solver. See [output](verification_output.txt) and [execution record](trace/revision.jsonl). The comparisons test (1) and examples of the construction. The uniform estimate follows from the tree and sampling arguments.
