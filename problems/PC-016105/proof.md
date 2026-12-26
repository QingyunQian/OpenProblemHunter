# One commuting Hamiltonian against hybrid stabilizer and tensor descriptions

## Result

Fix a family of simple edge expanders on $n$ vertices with maximum degree $d$ and edge expansion $h>0$ for sets of size at most $n/2$. One can take fixed even degree at least four for all sufficiently large $n$ by the standard random regular graph expansion theorem. Put
\[
 |t\rangle=(|0\rangle+e^{i\pi/4}|1\rangle)/\sqrt2,\quad
 U=\prod_{ij\in E}CZ_{ij},\qquad
 H=\frac1n\sum_i U (I-|t\rangle\langle t|)_i U^\dagger .
\]
This has norm one, ground energy zero, locality at most $d+1$ and bounded participation. There exist fixed $\beta,c>0$ with
$\langle v|1_{[0,\beta)}(H)|v\rangle\le 2^{-cn}$
for all large $n$ for the following class.

An atom is a product across **any** partition $S,T$. On $S$ it has a stabilizer state, possibly with arbitrarily long range. On $T$ it has a normalized pure state admitting some cut into parts of size at least $|T|/3$ each with Schmidt rank $2^{o(n)}$ (ignore this requirement for $|T|<2$). Take any normalized coherent sum of such atoms of total absolute coefficient sum $2^{o(n)}$. Cuts, partitions and stabilizers can differ between summands. Uniform little-oh budgets are understood for each sequence.

This includes polynomial-bond MPS in arbitrary orders and binary tree tensor states (a centroid gives a balanced edge), pure stabilizer states in any Clifford frame, products of these families on arbitrary subsets, and their superpositions with the indicated coefficient budget. The bound survives $o(n)$ additional bounded-arity gates anywhere. Indeed expand each gate in the Pauli basis, with bounded sum of absolute coefficients. Pauli strings preserve both factors' defining properties. Convex mixtures inherit the bound. The class used for the estimate can even contain states lacking an efficient evaluation algorithm.

## Two uniform estimates for every eigenbasis vector

An eigenbasis consists of $g_z=UZ^z|t\rangle^{\otimes n}$ with energies $|z|/n$.

1. For every full stabilizer $s$, $|\langle s|g_z\rangle|^2\le 2^{-an}$ where $a=-\log_2((1+1/\sqrt2)/2)>0$. Move the Clifford $UZ^z$ onto the stabilizer. In its projector expansion the unsigned Pauli labels form an isotropic binary space $L$ of dimension $n$. A weight-$w$ term on the product has absolute expectation at most $r^w$ with $r=1/\sqrt2$. Choose $R$ by including sites independently with probability $r$. If $V_R$ is the space of Pauli labels supported on $R$, then
\[
  2^{-n}\sum_{P\in L} r^{\mathrm{wt}(P)}
  = 2^{-n}\mathbb E\,2^{\dim(L\cap V_R)}
  \le 2^{-n}\mathbb E\,2^{|R|}=2^{-an}.
\]
Here the restricted ambient symplectic form on $V_R$ is nondegenerate. If $|T|\le an/2$, expansion of the second factor in its computational basis costs at most $2^{|T|/2}$ in amplitude. This gives squared overlap at most $2^{-an/2}$.

2. Across any cut with smaller side of size $m$, the largest squared Schmidt coefficient of $g_z$ is at most $2^{-hm/(2d^2)}$. Local phases and internal CZ gates drop out. For crossing adjacency $B$, rows of the remaining amplitude matrix are proportional to binary characters $y\mapsto (-1)^{x^TBy}$. There are $2^{\operatorname{rank}_2 B}$ orthogonal characters with equal multiplicities. Each greedy choice of a crossing edge deletes at most $2d^2$ crossing edges incident on neighbors of either endpoint. The chosen edges give an identity submatrix. This proves the bound using at least $hm$ crossing edges.

If $|T|>an/2$, take the promised cut of $T$, placing **all** of $S$ on one side. Then $m\ge an/6$ and the atom has rank $2^{o(n)}$ across that cut. Project onto its Schmidt support on one side to bound squared overlap by $2^{-han/(12d^2)+o(n)}$. This argument never asks for the stabilizer to have small rank.

## From overlap to a band

Write $b=\min(a/2,ha/(12d^2))$. Each squared overlap after the coherent sum is at most $2^{-bn+o(n)}$ by the triangle inequality. Pick $0<\beta<1/2$ with binary entropy $H_2(\beta)<b/2$. There are at most $2^{n H_2(\beta)}$ labels in the band. Sum the squared overlaps and take, for example, $c=b/3$. Degeneracies cause no change.

## Limit of the theorem

The ground state itself is efficiently locally evaluatable. A log-local operator expands into polynomially many Paulis, Clifford conjugation carries each to one Pauli and the remaining expectation factors. Thus extending the conclusion to arbitrary efficiently evaluatable states requires a different Hamiltonian. Even allowing a single unrestricted global Clifford on the **tensor** factor would defeat this example. The two estimates above concern a common spectral projector and coherent hybrids, going beyond a mean-energy exclusion for a single ansatz.
