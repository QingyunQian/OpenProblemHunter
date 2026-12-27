# Finite copy trees approximate every fixed MAXE or GMAXE proof

Use the polymatroid formulation in [Csirmaz, Problem 7(i)](https://arxiv.org/abs/2509.12439). Write $h$ for the base rank and $N$ for its ground set. The following inclusion concerns the **closure** of the cone of finite Copy certificates. I also give a sufficient criterion for exact conversion.

## Statement

Fix one maximum entropy instance on $M$ with groups $G$, and a homogeneous conclusion $L(h)\ge0$ from its Shannon elimination. Write $P_i=(X_i,Y_i,D_i)$ for separating partitions, and $I_i(g)$ for the corresponding conditional mutual informations. Ignore empty sides. There exist nonnegative weights $a_i$, depending only on the finite proof, such that for every positive integer $t$ a **single prescribed finite Copy program** certifies
$$
 L(h)+\frac{\sum_i a_i}{t}\big[U(h)-h(N)\big]\ge0. \tag{1}
$$
One can take $U$ to be the sum of the singleton ranks on $M$ pulled back to $N$ (including multiplicities). More sharply, order any group cover, with singleton groups added if needed, put $S_j=\bigcup_{\ell<j}G_\ell$, and take
$$
 U=\sum_j [h(\phi(G_j))-h(\phi(G_j\cap S_j))].
$$
Here $\phi$ is the identity for MAXE, the prescribed surjection for GMAXE. Any one such bound can be used. Only the partitions of positive weight are needed. The depth is $t$ generations and the number of main copy steps is at most $m+\cdots+m^t$ for $m$ positive weights. No adaptive oracle, entropy realization assumption or infinite auxiliary rank is required.

In particular a *single* base polymatroid passing all finite Copy tests cannot witness a separation. Nor can a sequence of normalized witnesses violating the fixed maximum entropy conclusion by a uniform positive margin pass the increasing finite tests. A possible exact separation must concern limiting certificate directions.

## Proof

Keep the Shannon constraints on $h,g$ and the prescribed restrictions on $g$, and relax all separating independences. By finite polyhedral duality the original proof gives on this relaxation
$$
 L(h)+\sum_i a_i I_i(g)\ge0 .
$$
Indeed write the equalities as $-I_i\ge0$, since Shannon already gives the opposite inequalities. Move these terms in the dual representation to the left. If all weights vanish, use the initialization below alone. The upper bound $g(M)\le U(h)$ is the chain rule and decreasing conditional rank, since the groups have prescribed restrictions.

Initialize a representative of each base variable on $M$. In GMAXE make additional parallel labels by copying an already conditioned variable deterministically (equivalently identify these coordinates at the root). The root rank is $g_0(B)=h(\phi B)$ and $g_0(M)=h(N)$. In a formalism requiring disjoint copied and conditioning sets, **no parallel Copy step is needed**. Keep a map from node labels to available variables and allow repeated images initially. At a split where the images of $X$ meet those of $D$, reuse those conditioned images. Copy the remaining distinct images of $X$ jointly over the images of $D$, independently of every other old variable given this overlap. Keep $Y,D$ unchanged. Repetition within $X$ reuses a single fresh image. Thus the new image rank agrees on $XD$ and $YD$, and has $I(X;Y\mid D)=0$ even when $X$ previously shared images with $Y$. This is exactly the one-separator operation of Claim 43 with explicit handling of repeated labels.

Every prescribed group lies on one side together with $D$, hence survives. For the child $g_i'$ of a node $g$ one has the exact accounting identity
$$
 g_i'(M)=g(X_iD_i)+g(Y_iD_i)-g(D_i)=g(M)+I_i(g).
$$
Construct all children, always retaining the old variables. Execute the tree breadth first in a fixed order, using independence from the entire old complement at each step. Restriction gives the required independence in each child by the Shannon chain rule. In particular siblings need not be jointly independent given a common separator.

Put $A=\sum a_i>0$. Weight each edge out of a node by $a_i/A$, giving the root weight one and multiplying down each path. Denote by $b_s$ the weighted mean total rank at depth $s$. Summing the relaxed inequality over a level yields
$$
 0\le L(h)+A(b_{s+1}-b_s).
$$
Summing over $s=0,\dots,t-1$ and using $b_t\le U$ proves (1) by a finite nonnegative combination. The same tree, branching on *all* separators uniformly, gives a primal statement. Average all parent profiles over the first $t$ levels with equal level weights. This one feasible relaxed profile has $\sum I_i\le m(U-h(N))/t$. Compactness for fixed $h$ gives an exact simultaneous profile in the limit even if the finite programs have incompatible witnesses.

## When the error term can be removed

A sufficient condition for exact conversion with no branching is that the positive-weight partitions admit the following order. Apply each split just once in this order.
$$
 \text{for each }i<j,\quad D_i\subseteq D_j,\quad
 D_j\subseteq X_iD_i\ \text{or}\ D_j\subseteq Y_iD_i. \tag{2}
$$
Under (2) suppose $D_j\subseteq X_iD_i$. In the child, conditional on $D_j$, the $P,Q$ parts are independent, and inside each the earlier sides are independent by restriction and weak union. Hence $I(X_i;Y_i\mid D_j)=0$. It remains to remove $R'=D_j\setminus D_i$ from the conditioning and return it to the $X_i$ side. This requires $I(R';Y_i\mid D_i)=0$. It holds separately on the $P$ and $Q$ portions by restriction. Conditional on $D_iR'$ those portions of $Y_i$ are independent by the new split. Thus their joint conditional rank given $D_iR'$ is the sum of their conditional ranks given $D_i$, which is at least their joint conditional rank given $D_i$. The reverse inequality is Shannon. This proves the required zero. Exchange the roles of $X_i,Y_i$ for the other containment.

In general the error in (1) tends to zero but may stay positive for every finite tree. Polyhedrality for each fixed tree does not imply that their increasing union is closed. The argument leaves this exact finite issue open.
