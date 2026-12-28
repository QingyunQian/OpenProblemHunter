# A sharp weight threshold for the reversal argument and a dynamical onset bound

An exactly reversed product state is cheap to test. For the coherent superposition used in the test the signal depends on the original two amplitudes. The reflection has matrix element of modulus 2√(pᵢpⱼ). Thus reversal alone gives a uniform ε signal at the stated threshold. Result 1 proves that even other small circuits cannot restore this implication for all decompositions below it. This comparison is for the literal unrestricted decomposition and gate proxies of PC-15818.

[Taylor and McCulloch, Appendix B, Eqs. (53)–(56)](https://arxiv.org/pdf/2308.04494) supply the reversal argument. Their Eq. (53) has no explicit weight condition. Here Results 1–2 identify its sharp uniform weight qualification for this test, and Section 4 quantifies the dynamical consequence without ancillas. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9461#issuecomment-8109542115).

Use exactly the gate proxies and the unrestricted existential decomposition in PC-15818. Let $p=p_{\min}$ and $0<\epsilon<1/2$ be fixed as $N$ grows. No ancillas are added to a gate test.

**Results.**

1. If $0<p<\epsilon/2$, then for *every* sufficiently large $N$ and **every** pure $N$-qubit state, the criterion is met even for gaps up to $c(p,\epsilon)2^N/N$. For each prescribed number $l=2,\ldots,\lfloor1/p\rfloor$ there is a decomposition with exactly $l$ components of weight at least $p$ and all pairs good, including the smaller components. Thus the literal onset and all these existential multiplicity times are zero. An initially unbranched state as stipulated in the question does not exist in this regime. The phenomenon persists for a **single** decomposition evolved through polynomial times under ordinary local Hamiltonians.
2. If $p\ge\epsilon/2$, an exactly prepared state with gate cost $s$ has no such decomposition at gap $B>2s+O(N^2)$. In particular for products and superquadratic gaps up to the exponential scale above, the boundary for the universal initial pathology is exactly $\epsilon/2$, with equality on the unbranched side.
3. For $p>\epsilon/2$ I give dynamical lower bounds on the first and every subsequent appreciable onset after a simple preparation. For example, for exponential $B$ there is no such onset during any polynomial relaxation time, whether or not the quench is chaotic. No general positive-time upper bound or particular chaotic-system relaxation time is claimed.

The construction is allowed because the question tests the complexity of **distinguishing and interfering**, with no cost on specifying the individual components.

## 1. A cancelling family

Choose weights $p_i>0$ summing to one with maximum at most $p$. To make exactly $l$ meet the cutoff, use $l$ weights $p$ and split any positive remainder into finitely many pieces strictly below $p$. Denote the resulting count by $r$, independent of $N$. For a given state $|\Psi\rangle$ reserve $r$ of its qubits as labels. For every pair $i<j$ select a unit vector $v_{ij}$ in the subspace with just label bits $i,j$ equal to one. Impose orthogonality to $|\Psi\rangle$. This leaves a space of complex dimension at least $d_*=2^{N-r}-1$. The pair spaces are orthogonal and each $v_{ij}$ is an eigenvector of every label $Z$.

Use the components
\[
 b_i=\sqrt{p_i}\,\Psi+
       \sum_{j>i}\sqrt{p_j}\,v_{ij}
       -\sum_{j<i}\sqrt{p_j}\,v_{ji}.
\]
The row norms are one. For distinct rows, the common pair vector contributes $-\sqrt{p_i p_j}$, cancelling the contribution of $\Psi$. Also $\sum_i\sqrt{p_i}\,b_i=\Psi$. This gives an exact orthogonal decomposition of the original state on its original qubits.

Take $i\ne j$ and write $z=\langle\Psi|Z_i|\Psi\rangle$. Since $Z_i$ acts scalarly on the chosen pair vectors, their cross terms with $\Psi$ vanish. Its expectations in rows $i,j$ respectively are
\[
 -1+p_i+p_i z,\qquad 1-p_j-2p_i+p_j z .
\]
The latter minus the former is at least $2-3p_i-p_j-|p_i-p_j|\ge 2-4p>2(1-\epsilon)$. Hence $C_D=1$ on every pair, with slack.

## 2. Suppressing interference for arbitrary continuous gates

For a fixed constant $\alpha>0$ there is a simultaneous choice of the pair vectors such that for every circuit $U$ of at most $G=\lfloor c2^N/N\rfloor$ gates, every off-diagonal entry of $U$ in the orthonormal list $\{\Psi,v_{12},\ldots\}$ has modulus below $\alpha$. Here $c>0$ can depend on $r,\alpha$.

To see this, draw the vectors independently from their allowed spheres. For fixed $U$ and an ordered off-diagonal pair, condition on the other vector and draw one of the random vectors last. The fixed test vector projected to its allowed space has norm at most one, so by the complex sphere coordinate law the tail at $\alpha/2$ is at most $\exp[-(d_*-1)\alpha^2/4]$. This also applies in the reverse direction by taking the adjoint.

Pad circuits with identities. For a fixed constant $C$ there is an operator-norm $\alpha/2$ net for all such circuits of size at most
\[
 \big[N^2(CG/\alpha)^{32}\big]^G.
\]
Indeed one- and two-qubit gates embed into $U(4)$, with a net from packing in 32 real coordinates at resolution $\alpha/(2G)$, and telescoping controls the product. The logarithm of the net size is $O(c2^N)$ for fixed $\alpha$, and there are at most $(1+\binom r2)^2$ ordered tests per net point. Choosing $c$ small enough makes the union bound less than one. A slightly finer net or strict inequalities away from the zero-probability boundary give the stated strict bound.

In $\langle b_i|U|b_j\rangle$ the diagonal terms in this list are
\[
 \sqrt{p_i p_j}\left(\langle\Psi|U|\Psi\rangle-\langle v_{ij}|U|v_{ij}\rangle\right)
\]
for $i<j$. These have modulus at most $2p$. The remaining terms have total modulus at most $r\alpha$, since each row has at most $r$ entries of squared norm summing to one. This estimate holds in both directions. Choose $\alpha=(\epsilon-2p)/(2r)$. Each modulus is then strictly below $\epsilon$ and the sum is below $2\epsilon$. Hence $C_I>G$ and $C_I-C_D\ge G$. The finitely many possible $l$ allow a common smaller positive constant.

## 3. The matching product-state obstruction

In **any** decomposition, the unitary $W=I-2|\Psi\rangle\langle\Psi|$ has off-diagonal modulus $2\sqrt{p_i p_j}$ between two rows of weights $p_i,p_j$ in either direction. When both weights are at least $p\ge\epsilon/2$ this reaches the required interference threshold. If $V|0^N\rangle=\Psi$, implement $W$ by $V$, the all-zero phase reflection and $V^\dagger$ in the appropriate order. A multi-controlled phase on these qubits costs $O(N^2)$ gates without workspace by the [Barenco et al. construction](https://arxiv.org/abs/quant-ph/9503016). This proves the exact upper bound on the possible gap. In particular the endpoint cannot be included in the first result.

For $p>\epsilon/2$, a circuit preparing a vector within norm $\delta$ up to phase works as well when $2\delta<2p-\epsilon$. Indeed the reflection changes by at most $2\delta$ in operator norm. No approximation margin is assumed at the endpoint.

## 4. Transport, lower bounds and thermalization

Let $W_t$ denote the actual evolution. Suppose $V_t$ approximates it in operator norm within $\delta$ and has gate count $g(t)$. In the small-weight construction put $\gamma=\epsilon-2p>0$ and use $\delta<\gamma/4$. The evolved label test $V_t Z_i V_t^\dagger$ costs $2g(t)+1$ and loses at most $4\delta$ in the expectation difference. Its initial slack was at least $2\gamma$. Conversely any interference candidate $U$ with at most $G-2g(t)$ gates pulls back by $V_t^\dagger U V_t$ to the original net test. Each actual matrix element differs by at most $2\delta$ and remains below $\epsilon$, because the initial bound was $\epsilon-\gamma/2$. Thus the **same** components transported by $W_t$ still have gap at least $G-4g(t)$ whenever this is positive. The net covered every unitary in the cost range, so no union over times is needed.

In the large-weight regime, let the initial state have exact preparation cost $s_0$ and choose $\delta<(2p-\epsilon)/2$. The previous section forbids even two appreciable components whenever
\[
 2s_0+2g(t)+C N^2 < B
 \tag{1}
\]
for an absolute multi-control constant $C$. This also excludes further multiplicities there. The two results use different decompositions only for different requested counts in Section 1. There is no assumed unique genealogy of branches.

For an explicit estimate let $H=\sum_{j=1}^M H_j$ be fixed-locality, $\Lambda=\sum_j\|H_j\|$. For each fixed positive integer $a$, a workspace-free product formula gives
\[
 g(t)\le C_a M\left(1+\Lambda|t|+
 \delta^{-1/(2a)}(\Lambda|t|)^{1+1/(2a)}\right).
 \tag{2}
\]
Here constants may also depend on locality. For clarity, start with the symmetric forward and reverse sequence of half steps. It agrees with the exponential to order two. From a symmetric formula of order $2b$, concatenate steps at fractions $w,w,1-4w,w,w$ where $w=(4-4^{1/(2b+1)})^{-1}$. The leading log error cancels by $4w^{2b+1}+(1-4w)^{2b+1}=0$ and the log has only odd powers by symmetry, proving the order inductively as a Taylor identity near zero. For fixed order the total absolute scaled generator norm per step of length $x$ is at most $c_a\Lambda|x|$. Bounding series tails by the scalar exponential gives error $O_a((\Lambda |x|)^{2a+1})$ when $\Lambda|x|\le1$. Telescope over equal steps and choose their count to make the total at most $\delta$. Each step costs $O_a(M)$ gates since arbitrary fixed-locality unitaries have bounded exact synthesis cost. This proves (2) including non-geometric local interactions.

For example let $\epsilon,p$ be fixed with $p>\epsilon/2$, $B$ large compared with $s_0+N^2+M$, and $\Lambda>0$. For every fixed $a$ we obtain
\[
 t_b\ \ge\ c_{a,p,\epsilon}\Lambda^{-1}(B/M)^{2a/(2a+1)}
\]
for sufficiently large sizes, allowing infinite onset time. The same lower bound applies to any higher multiplicity threshold. For a bounded-strength finite-range spin chain with $M,\Lambda=O(N)$ and a simple preparation, a relaxation time bounded by $O(N^z)$ is strictly earlier asymptotically if $B=N^b$ and $b>\max(2,z+2)$, by choosing $a$ sufficiently large. No assumption about the accuracy threshold or observable enters except through the stated bound on relaxation time. For $p<\epsilon/2$ the opposite timing, zero onset even before relaxation, is forced by the existential definition for polynomial gaps and large size.

These bounds isolate a necessary calibration for a meaningful onset experiment. They do not compute the positive onset at moderate gaps in a selected chaotic quench. The freedom to select complex cancelling components is crucial. A test restricted to projections of a specified history, or requiring an efficient circuit to specify the decomposition, is a different problem.
