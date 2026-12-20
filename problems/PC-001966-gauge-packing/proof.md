# PC-1966 · Surface overhead for a physical electric-basis register

**Result.** For a cubic box of side $L$ and volume $V=L^3$, use ordinary open or periodic boundaries, one staggered fundamental triplet per site and the full gauge-invariant space, without an extra baryon-number projection. Let $D$ be its dimension at link cutoff $p+q\le C$. Write $h=\lceil\log_2(C+2)\rceil$. With a block side $\ell$ there is a computable, fixed-layout data width

$$
\lceil\log_2 D\rceil\le Q\le\lceil\log_2 D\rceil+
 O\big(h[V/\ell+L^2\ell]\big),
\qquad Q_{\rm aux}=O(\ell^3h+\log(V+2)).
\tag{1}
$$

The width is obtained from **local counts**. No oracle for the full dimension or optimization over seam configurations is needed. A table for a block costs $2^{O(h\ell^2)}$ times a polynomial, using a moving two-dimensional frontier. The circuit can use hardwired classical tables with no quantum random-access memory. At fixed cutoff $\ell$ of order $\sqrt{\log V}$ gives $Q+Q_{\rm aux}=\lceil\log_2D\rceil+O(V/\sqrt{\log V})$ with polynomial preprocessing and gate cost for polynomial simulation parameters. The overhead is a vanishing fraction because $D\ge2^V$. We give explicit conservative costs below. There is also a global endpoint with exactly minimal data width and exponential cost.

## 1. Counted basis

Set $K=(C+1)(C+2)/2$ and $d_*=(C+1)^3$. The latter bounds $(p+1)(q+1)(p+q+2)/2$. Use outgoing half-link representations, with dual labels on the two ends of each link. These are two descriptions of one label. At a site take the fermionic exterior powers of the fundamental in order of occupation $0,1,2,3$, i.e. $1,3,\bar3,1$. Reversing matter conventions throughout has the same count. For given incident labels $\lambda_i$ the site choices number

$$
m(\lambda_1,\ldots,\lambda_s)
=\sum_{r=0}^3\dim\operatorname{Inv}
\left[\left(\bigotimes_{i=1}^s V_{\lambda_i}\right)
 \otimes\bigwedge^r\mathbb C^3\right]\le 8d_*^6,\qquad s\le6.
$$

Choose an orthonormal basis separately in each summand. Peter–Weyl orthogonality first fixes the link representations, then the two magnetic ends belong to their respective vertices. Thus the dimension is exactly the sum over link assignments of the product of these site counts. Only link irreps are truncated. Intermediate fusion representations are unrestricted. Vacuum links with independent empty or full sites give the lower bound used in (1).

For a block $B$ of vertices let $D_B(b)$ be the internal count with incident cut half-links fixed to $b$, and $A_B=\sum_b D_B(b)$. Store the rank in this last disjoint union in $\lceil\log_2 A_B\rceil$ bits. A cut link is recorded independently in both adjacent blocks. The valid code is the subspace of in-range ranks with dual endpoints matched. Decoding the ranks and gluing is a bijection to the physical basis. Unused strings are allowed as usual for a qubit embedding. This construction needs no variational projection onto singlets during ideal evolution.

## 2. Why independent block widths are close to optimal

This step is needed because arbitrary maxima of conditional block sizes need not be simultaneously attainable in a general constraint system. Tile a central cube of side
$L_0=2\ell\lfloor(L-2\ell)/(2\ell)\rfloor$
by $M=(L_0/\ell)^3$ identical full cubes, with at least $\ell$ layers of margin on each face. Assume $L\ge4\ell$. Use single-site blocks on the remaining $S=V-L_0^3$ sites. Write $D_*=\max_bD_B(b)$ on one full cube, which has $6\ell^2$ dangling legs. Then

$$
A_B\le K^{6\ell^2}D_*,\qquad D\ge D_*^M .
$$

The first estimate just sums boundary choices. To prove the second, place any maximizing boundary on one tile. Across each neighboring tile reflect the full pattern in the common plane and conjugate all the half-link representations and matter. Conjugate exterior powers are available, and the singlet dimensions are unchanged. Reflection only permutes legs. Along each seam the mirror supplies precisely the dual label. Reflections in different coordinate directions commute in this tiling, and a parity of conjugations is well defined. In every tile choose **any** of its $D_*$ fillings independently.

Close the exposed faces as follows. On each face pair tiles in one tangential direction, using its even tile count. Each pair of matching tangential rows has a reflected sequence of dual labels. For indices $i=0,\ldots,\ell-1$ join stub $i$ to $2\ell-1-i$ outside the face by a U-shaped path of depth $\ell-i$. Travel straight out, across at that depth, then back. The paths are vertex-disjoint since the longer ones pass above the shorter ones. Different rows and tile pairs occupy disjoint strips. Each face uses only the slab over its own face, with all tangential coordinates inside the central cube, so distinct faces use disjoint sites. Continue the irrep along the path with dual incident legs and use the two-leg singlet, vacuum matter and trivial remaining links. Set everything else to the vacuum. This gives legal closures also for periodic boundaries by taking any unused wrapping links trivial. The closure is independent of the chosen interior fillings, proving the dimension bound.

For an explicit width estimate put $w=48h$. A site's full choice with free half-links fits in $w$ bits since $K^6\,8d_*^6\le 2^{30h+3}$. Therefore

$$
Q=\sum_B\lceil\log_2 A_B\rceil
\le \log_2 D+M(6\ell^2\log_2K+1)+wS,
\qquad S<12\ell L^2.
\tag{2}
$$

Ceilings can be computed by integer bit lengths. The algorithm can also take the smaller of this layout and a direct link-plus-site encoding. The proof uses no assumption that different boundary conditions have equal entropy. It applies to products of a fixed number of fundamental species when all occupations are allowed, changing the site bounds. A fixed global filling would require another counting argument.

## 3. Computing and using the ranks

Process a block lexicographically by planes. At each site read the previously specified incident labels and emit all the remaining labels, including outgoing dangling choices (even on negative faces), followed by the occupation and singlet index. The open internal edges across a prefix constitute a frontier of at most $6\ell^2$ labels: along any coordinate line the prefix has at most one transition. For a whole periodic cube processed as one block, include the wrap edges as well, still within this bound. Store the counts of possible suffixes given the site step and frontier. They are obtained by summing the successor counts over allowed local tuples. Only one successor frontier is possible for a given tuple. At the end the empty frontier has count one. This is standard integer dynamic programming, counting each state once. In particular the first count is $A_B$.

For explicit overestimates use

$$
b=\ell^3,\quad W=bw+1,\quad
F=(b+1)K^{6\ell^2}\,2^w,\quad
L_{\rm tab}=O(F W^2),\quad G_{\rm rank}=O(F W^2).
\tag{3}
$$

There are at most $F$ transition records including every local choice and position, with at most $W$-bit counts and cumulative offsets. $L_{\rm tab}$ bounds bit work for the table with direct indexing and simple integer arithmetic, once site lists are known. Ranks use the ordinary cumulative intervals of the successor list. Store identical block tables once classically. Building a separate table per block multiplies the conservative preprocessing bound by at most $V$.

One reversible rank evaluation reads the explicit site record without changing it. Loop over positions, match the current frontier and tuple against the table by exact controls, add the stored offset into an accumulator and erase the predicate. The frontier at any step can be read from fixed positions of the explicit records. To unrank, keep a residual rank, match its interval at each position using the prefix already written, and XOR in the corresponding tuple. Use the tuple to subtract its offset **after** the selection scan. The residual ends at zero on valid inputs. These comparisons, additions and equality controls use $O(W)$ reusable scratch and at most $O(W^2)$ Clifford+$T$ gates per record using reversible binary arithmetic and Toffoli chains. The loop indices of a hardwired circuit need no history stack. Compute/copy/reverse gives an XOR oracle if needed. Unrank into a blank record, then XOR its re-evaluated rank into the original register to clear it. Reverse to repack after a gate. All circuits are permutations on full registers, with the specified clean behavior on valid data. All table entries are constants in a deterministic circuit, so the large table is **classical**, with scan time charged in (3).


## 4. Local matrices with dynamical quarks

Fix orientations of the true links and a fixed order of the three modes at each site, with sites in block-major order. Use explicit records containing the half-link labels at the site and the site index. If an internal link was implicit at its second end in the enumeration, copy the dual label there reversibly from the first. This stays within the stated $w$. The electric energy is diagonal with Casimir
$(p^2+q^2+pq+3p+3q)/3$.
Mass is diagonal in occupation. A plaquette requires four full vertex records. The hopping term $\psi_i^\dagger U_{ij}\psi_j+\mathrm{h.c.}$ needs two. The other incident half-links at these sites are controls held fixed. Any changed link has **both** ends in the updated set. Repeated sites in very small periodic cells can simply be grouped.

For clarity, the local matrices need not be supplied by an oracle. Here is one deliberately costly prescription.

1. Construct $V_{p,q}$ as the traceless mixed symmetric tensors of bidegree $(p,q)$ on $3,\bar3$, using monomials with their factorial metric. Contraction to bidegree $(p-1,q-1)$ has the traceless space as kernel. In the monomial basis the complexified Lie algebra generators are sums of $z_i\partial_j$ and dual actions $-w_j\partial_i$ with the trace removed. The metric is the one induced by symmetric tensors (an overall scalar per space does not matter). Take the kernel of the sums of generators on the incident representations and matter exterior power, and orthonormalize. These are the vertex vectors used above. One can instead take fundamental tensor powers for the exterior factors with antisymmetrization. The bosonic symmetric tensors are stored by occupation, **not** by listing all strings of $p+q$ colors.
2. For a fixed fundamental matrix entry, link multiplication in the normalized basis $\sqrt{d_\lambda}D^\lambda_{mn}$ has coefficient
$$
\sqrt{d_\lambda/d_\nu}\,
 C^{\nu M}_{\lambda m,3a}\,
 \overline{C^{\nu N}_{\lambda n,3b}}
$$
to $\sqrt{d_\nu}D^\nu_{MN}$, with the CG convention given by expansion of the product of matrix entries. This follows by decomposing $D^\lambda\otimes D^3$ on both indices. The allowed outputs before projection are $(p+1,q),(p-1,q+1),(p,q-1)$ when nonnegative. Dualize for the conjugate fundamental, interchanging matrix indices for a dagger. Obtain these multiplicity-free intertwiners from the same linear equations for intertwining the Lie generators and normalize to isometries. Project the final link labels to the cutoff. For an ordinary elementary plaquette each link is used once. If a link occurs repeatedly, multiply before projecting that link. This involves only a fixed number of extra fundamental factors.
3. Form the trace of the four fundamental matrices or the color contraction with the two exterior creation/annihilation maps. Contract incident magnetic ends with the old and new orthonormal site tensors. Spectator vertices cancel by orthogonality. Use canonical two-site Fock ordering for the endpoint matrices. For distinct sites multiply the hopping by $(-1)^{\sum_{i<k<j}r_k}$ for the sites strictly between the endpoints in the chosen order, swapping the ordering labels if necessary. Moving a fermion past an intervening site incurs precisely its occupation parity. The endpoint convention already includes the sign local to the two sites.

These operations have bit cost polynomial in $C+2$ and the requested entry precision in bits, for fixed valence and species. To see the uniformity, the mixed symmetric ambient dimension is at most $(C+3)^4$ per leg. Even tensoring a constant number of such spaces and forming the full linear systems gives polynomial order. Kernels can be taken over rationals before normalization using a rational Cartan and raising/lowering basis. The factorial weights have polynomial bit lengths. Minor bounds for rational elimination and Gram determinants give polynomial bit lengths before the final square roots. A basis can be orthogonalized without normalization until the end. The one-dimensional intertwiner space for each allowed product output only requires an overall norm. Contractions involve polynomially many terms and factors of polynomial bit length, so polynomial guard bits suffice for absolute error. This construction prioritizes a finite bound over small constants.

## 5. Gates, scratch, routing and accuracy

For each Hamiltonian term unpack at most four touched blocks. For a hopping between different blocks, scan each complete intervening block, unpack it, XOR its total parity into one flag and repack it immediately. Compute any intervening sites of the endpoint blocks directly. No spectator occupation changes in that term, so the same computation clears the flag after the update. The case of a single touched block uses only the relevant interior sites. In particular a parity record of length $V$ is unnecessary. Perform the local update on the complete touched site records, preserving the fixed exterior labels and all gluing conditions. Repack. This explains why one can afford auxiliary width $O(W+\log(V+2))$, even for a long Jordan–Wigner string.

Here are conservative fault-tolerant bounds in the logical Clifford+$T$ model. Let $m_H\le 10V$ count grouped terms (one per site mass, link electric, link hopping, and plaquette), and $R=2^{4w+1}$ bound the dimension of a local record space including a sign control. With coefficients multiplying respectively $C_2$, occupation, $\operatorname{ReTr}U_p$, and a hopping plus its adjoint, use
$$
H_*=\max\{ |g_E|C(C+3)/3,\ 3|g_m|,\ 3|g_B|,\ 18|g_F|\}.
$$
Use maxima over sites, absolute coupling phases and remove known scalar offsets. Compression of multiplication by a unitary matrix entry has norm at most one. There are nine hopping products and their adjoints. These bounds also hold in the physical basis.

Split each local matrix into its one-state real diagonals and two-state Hermitian off-diagonal pairs, including both parity cases as controlled alternatives. Use only pairs in the same fixed exterior and compatible-label subspace. This yields at most $m_H R^2$ elementary terms with norm sum at most $\Lambda=m_H R^2 H_*$. They act identically on arbitrary spectators after the parity test. For evolution time $t$ and operator error $0<\varepsilon<1$, use
$$
r=\max(1,\lceil 3t^2\Lambda^2/\varepsilon\rceil),\qquad
N_g=r m_H R^2 .
$$
First-order product formula error is bounded by $t^2\Lambda^2/r$: integrate the pair commutator bound for one step and telescope unitaries. One can group the factors by support and do the block operations once per parent term per step. A conservative bound charging a fresh unpack per elementary term is

$$
G_{\rm all}=O\left(N_g\left[(V+4)G_{\rm rank}
+ W^2+\log^4(2+N_g/\varepsilon)\right]\right),
\qquad
Q_{\rm aux}=O(W+\log(V+2)).
\tag{4}
$$

This counts all logical gates including the $T$ gates and is thus also a $T$-count upper bound. Multi-controls and bit permutations cost at most $O(W^2)$ with linear scratch. Map a two-level pair by a reversible basis permutation to one target and equality controls, apply a controlled special-unitary rotation, and reverse the permutation. A one-state phase can use a controlled determinant-one opposite-phase rotation on a scratch qubit initialized to zero. Synthesize with [Solovay–Kitaev](https://arxiv.org/abs/quant-ph/0505030) to operator accuracy $\varepsilon/(3N_g)$ per elementary factor including constant decompositions. A determinant-one dense library or opposite controlled rotations avoids a branch-dependent uncontrolled global phase. Single-qubit special-unitary gates can be compiled with determinant-one Clifford+$T$ words, since projective density and commutators generate dense special-unitary words. Controls have constant overhead per word gate after computing their conjunction: controlled $T$ uses a scratch AND, and controlled Hadamard is a controlled $Z$ conjugated by a $\pi/4$ rotation about $Y$. Ideal scratch returns to zero. The stated approximation is on the full output isometry, including any small scratch error from synthesis. Telescoping holds even if the approximations give leakage. In the ideal product formula all completed local factors preserve the physical encoding. Intermediate decompression explicitly changes its register layout.

Compute matrix entries and rotation parameters to make each ideal elementary exponential inaccurate by at most another $\varepsilon/(3N_g)$. For example absolute entry error below $\varepsilon/[12 N_g(1+|t|)]$ suffices, with guard bits for the rotation arithmetic. Tiny entries can be dropped within this budget. For computable rational Hamiltonian data of bit size $B_0$, define $p=B_0+\lceil\log_2(2+N_g(1+|t|)(1+H_*)/\varepsilon)\rceil$. A loose classical work bound, including circuit output, is
$$
O(V L_{\rm tab})+\operatorname{poly}(C+2,p)\,m_H R^2+
O(G_{\rm all}\operatorname{poly}(p+\log(V+2))).
$$
The polynomial for local arithmetic is realized by the fixed-valence linear algebra above. The exponential dependencies in the block construction are displayed in (3). There is no uncharged lookup. Diagonal terms can skip the parity scan and electric energies need just a link. Plaquettes also skip the long scan. An independently supplied basis configuration can be ranked with the same tables. No arbitrary-state preparation algorithm is assumed.

On a nearest-neighbor qubit line, swapping inputs together and back multiplies (4) by at most $O(Q+Q_{\rm aux})$, with no new data qubits. This bound includes the loss of spatial locality and deliberately forgoes parallelization. In an all-to-all layout the $V$ in (4) already covers the parity cost. At fixed cutoff the polynomial option in (1) follows directly from (2)–(4), since $K^{6\ell^2}$ is polynomial for $\ell^2 h=O(\log V)$. At varying cutoff the displayed formulas continue to apply, with $\ell=1$ available even when $h>\log V$. With a single global rank, $A_B=D$ and $Q=\lceil\log_2D\rceil$ exactly. Use (3)–(4) at $\ell=L$ for that separate endpoint, with $O(Vh)$ auxiliary width and surface-exponential table cost. It is also possible to compile directly on the global ranks with no decompression, paying up to $D^2$ pair terms per local term instead.



## 6. Reproducible small instance

For the open $2\times2\times2$ cube, $C=1$, with one staggered triplet and all occupations, [the count](verify.py) gives $D=20,899,576$ and hence 25 data qubits. It sums all $3^{12}$ assignments with fundamental and antifundamental fusion and independently checks the contraction of two faces. In this small example:

|Layout|Data bits|
|---|---:|
|Two bits per link, two per occupation, separate uniform multiplicity field|48|
|Two bits per link and a joint site index conditioned on incident links|32|
|Independent single-site ranks with duplicated boundary labels|48|
|Four two-site ranks|40|
|Two four-site face ranks|32|
|Global rank|25|

The site counts above use the worst multiplicities actually present on this degree-three graph. The small patches do not yet provide an advantage over an optimized local encoding. The theorem is asymptotic. [The frontier check](packing.py) ranks and unpacks all 40,114 states of one four-site block, including four free cut labels. All 81 boundary words occur, with maximum conditional count 687. Gluing by duality recovers the same dimension. The tests also check 36,864 Fock signs and boundary path geometry through block side ten. See [count output](check_output.txt) and [frontier output](packing.txt).

[The electric representation with quarks](https://arxiv.org/abs/2607.26445) already describes the singlet encoding and the global/local trade-off. [Pure gauge circuits](https://arxiv.org/abs/2503.08866) and [non-Abelian block encoding](https://arxiv.org/abs/2608.17115) supply related constructions. [Axial-gauge QCD](https://arxiv.org/abs/2608.16783), [trivalent-vertex methods](https://arxiv.org/abs/2512.11796) and [a physicality oracle](https://arxiv.org/abs/2512.13035) use other formulations or settings. The result here is a provable boundary penalty for **independently rankable** electric blocks in three dimensions, together with deterministic table, scratch and simulation bounds. It is not a claim of competitive small-instance gate constants or an optimal time-space frontier.

