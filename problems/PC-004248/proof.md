# What the spectrum reveals without any eigenvectors

For [PC-4248](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4248), write $M$ for the observed correlation matrix, $A$ for adjacency and $d_i$ for the ordinary degrees. Put
\[
 R=\operatorname{tr}((M-I)^2)=\sum_j(\lambda_j(M)-1)^2.
\]
Only this scalar function of the spectrum is needed for both reconstruction results below.

1. On **every** simple graph, depth two determines the degree histogram and the full table of edge counts by the two endpoint degrees, including its diagonal. With longer words one obtains spectra of a multivariate adjacency pencil.
2. For $G(n,1/2)$, with probability $1-O(n^{-2})$, a polynomial list of depth $O(\log n)$ words distinguishes the graph from every nonisomorphic graph of the same order. The angle list is independent of the graph. This also holds conditional on connectivity.

The second method uses the shared control words of [Qian, PC-4246, #9221](https://github.com/QingyunQian/OpenProblemHunter/blob/757f091b3f5140ef9eeaa6905e0c984e82a791a8/problems/PC-004246/proof.md). Energy and Hamming observations are not available here. In particular just squaring the signed edge derivatives would erase the information needed for inversion. We use a mixed response with an unsigned pulse.

## 1. A degree polynomial from two layers

Write $C(\gamma),B(\beta)$ for the specified cost and mixer pulses, respectively. At zero mixer angle the correlation matrix is $I$ since the computational probabilities are uniform. With $x=\cos\gamma$ and $0<\gamma<\pi$, the derivative for the word $B(\beta)C(\gamma)$ at $\beta=0$ is $2\sin\gamma\, W(x)$, where
\[
 W_{ij}(x)= A_{ij}\big(x^{d_i-1}+x^{d_j-1}\big)
\]
on edges and zero elsewhere. Indeed the derivative at distinct sites inserts $2(Y_i Z_j+Z_i Y_j)$. For the first term, conditioning on all spins except $i$ rotates its initial $X$ polarization about $Z$ through $\gamma\sum_{k\sim i}s_k$ with independent uniform $s_k=\pm1$. Averaging $s_j\sin(\gamma\sum_{k\sim i}s_k)$ gives $A_{ij}\sin\gamma\,x^{d_i-1}$ on nonisolated $i$, and zero for an isolated site. The diagonal is constant.

Use the physical two-layer word
\[
 B(\delta) C(\lambda-\gamma) B(\beta) C(\gamma),
 \qquad y=\cos\lambda,\quad 0<\lambda<\pi .
\]
At $\beta=\delta=0$ its $\beta$ tangent is that at $\gamma$, since the extra final diagonal gate does not change probabilities. Its $\delta$ tangent is that at $\lambda$. Thus
\[
 \frac{\partial_\beta\partial_\delta R(0,0)}
 {16\sin\gamma\sin\lambda}
 =\sum_{\{i,j\}\in E}(x^{d_i-1}+x^{d_j-1})(y^{d_i-1}+y^{d_j-1}) .
 \tag{1}
\]
Here $M-I$ vanishes at the base point, so no second derivative of $M$ enters. This polynomial is determined by its values on the open square, or a finite interpolation grid. For distinct positive degrees $r,s$ its coefficient at $(r-1,s-1)$ counts the undirected $r,s$ edges. Its diagonal coefficient at $(r-1,r-1)$ equals four times the internal $r,r$ edge count plus the number of edges from degree $r$ to other degrees. This gives all internal counts, then the positive-degree populations by incidence and the isolated count by subtraction from $n$.

More generally, insert mixers of small angles $\epsilon a_j$ at cumulative cost angles $\gamma_j$. The first-order tangent of $M$ is $\sum_j2a_j\sin\gamma_j W(\cos\gamma_j)$. The ordered eigenvalues of $(M-I)/\epsilon$ as $\epsilon\downarrow0$ determine its spectrum by norm continuity. Polynomial interpolation with at most $n-1$ mixers therefore recovers the spectrum of
\[
 A D+D A,\qquad D_{ii}=t_{d_i},
\]
for arbitrary simultaneous weights on positive degrees. This includes the adjacency spectrum. All identities here include disconnected graphs and isolates.

## 2. Recovering signed information from squared spectra

We recall the control construction to specify the actual angle choices. In binary arithmetic put $L=\mathrm{diag}(d_i\bmod 2)+A$, $d=(d_i\bmod2)_i$ and take labels $l_i$ from the rows of
$[d,P_1(L)d,\ldots,P_{t-1}(L)d]$, where $P_0=0,P_1(z)=z,P_{j+1}=zP_j+P_{j-1}$. A mask $u$ defines signs $\chi_u(i)=(-1)^{u\cdot l_i}$. By Section 1 of [Qian, PC-4246, #9221](https://github.com/QingyunQian/OpenProblemHunter/blob/757f091b3f5140ef9eeaa6905e0c984e82a791a8/problems/PC-004246/proof.md), $Z$ on the negative sites is a word of at most $10t$ global pulses, using opposite powers of the Clifford layer around $C(\pi)$. Two echoes turn this into $X$ on those sites. These are graph-independent words with graph-dependent effects.

Apply the ordinary cost with angle $\phi$ and the cost conjugated by this $X$ mask with angle $\theta$. Use a final global mixer of angle $\pi/16$ plus a mixer signed by a second mask $v$ with angle $\pm\pi/16$. Thus the two choices have local angles
\[
 \beta_i^\pm=\tfrac{\pi}{16}(1\pm \chi_v(i)).
\]
This is at most $60t+12$ ordinary layers including the extra pulses. Write $R_\pm$ for the two responses. At zero costs $M=I$. As in the single-edge commutator calculation of Section 2 in the companion work, the $\phi$ derivative of the $ij$ entry is
$A_{ij}\sin(2\beta_i^\pm+2\beta_j^\pm)$ and the $\theta$ derivative multiplies it by $\chi_u(i)\chi_u(j)$. This also follows by differentiating the two mixed $Z,Y$ terms from the final mixer. Since the angles are either zero or $\pi/8$, the squared sine is $(h_i^\pm+h_j^\pm)/2$ with $h_i^\pm=(1\pm\chi_v(i))/2$. Consequently
\[
 \tfrac12\,\partial_\phi\partial_\theta(R_+-R_-)(0,0)
 =\sum_{i,j} A_{ij}\chi_{u+v}(i)\chi_u(j).
 \tag{2}
\]
The product with the unsigned tangent is essential here. The right side is precisely the two-variable Walsh transform of the ordered edge count table between labels. As $(u,v)$ vary we have every coefficient. Walsh inversion now uses no eigenvectors.

Distinct labels and no isolates imply separation against every competitor on $n$ vertices, since the table has all $n$ labels present. Section 3 of [Qian, PC-4246, #9221](https://github.com/QingyunQian/OpenProblemHunter/blob/757f091b3f5140ef9eeaa6905e0c984e82a791a8/problems/PC-004246/proof.md) proves these hypotheses with probability $1-O(n^{-2})$ at $t=\lceil4\log_2 n\rceil$ by exposing successive powers of the random mod-two Laplacian on $d$.

## 3. Finite sampling

For $K=2\binom n2>0$, $R$ has integer frequencies at most $K$ in either inserted cost angle by the cost spectrum and the square in its definition. A grid of $2K+1$ equally spaced points per variable suffices for Fourier inversion. If (2) differs by at least one, one of the two signs has mixed derivative difference at least one. Some grid point must then have $R$ difference at least $1/[K(K+1)]^2$ by summing absolute frequency products. The total number of words is at most $2\cdot4^t(2K+1)^2$. Repeated eigenvalues cause no differentiability issue since it is the polynomial trace $R$ that is differentiated.

The binary labels are constant on regular graphs, and the degree pencil there reduces to scaled adjacency. These particular tests do not settle the all-depth question, including for regular cospectral pairs.
