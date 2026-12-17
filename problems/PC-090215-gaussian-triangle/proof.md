# A sharp determinant bound for the third genuine multi-entropy

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

For [PC-90215](https://github.com/OpenRSI-Foundation/physics-commons/issues/2241) the answer is **yes**. In fact a squared matrix distance bounds the entropy away from zero. The replica reduction and the final mode construction below use Zhang and Cui's [determinant reduction](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/404ea239f6e0716fec2cd190636223703f476712/triplet/replica.md) and [splitting lemma](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/404ea239f6e0716fec2cd190636223703f476712/triplet/split.md). The main step here is the trace comparison in Section 2.

## 1. Reduction in local Williamson coordinates

Use twice the symmetrized phase-space covariance $V$ with vacuum covariance $I$ and canonical form $J$ in mode pairs. Displacements can be removed locally. Purity gives $VJV=J$, so $V^{-1}=JVJ^T$ and $\det V=1$. Local Gaussian unitaries leave all the overlaps invariant since the same transformation acts on every copy. Use Williamson's theorem separately on the three parties. Write $\mathcal P$ for the operation keeping the three diagonal party blocks and zeroing everything else. In these coordinates
$$
 D=\mathcal P V=\mathcal P V^{-1},\qquad DJ=JD,
 \qquad H=(V+V^{-1})/2\succeq I,\qquad \mathcal P H=D .
$$
In particular $D\succeq I$. For any positive definite matrix in three blocks, three times its block diagonal minus the matrix is positive definite. It is the sum of its conjugates by the first and second powers of the diagonal unitary with phases $1,\omega,\omega^2$ on the parties, where $\omega$ is a primitive cubic root. This applies to both $V$ and $V^{-1}$.

Here are the normalization details. Write $m$ for the phase-space dimension. For two centered pure Gaussian states the squared overlap is $\det((V_1+V_2)/2)^{-1/2}$, by integrating the product of the two Gaussian Wigner functions with trace factor $(2\pi)^{m/2}$. Replica permutations act identically on the two quadratures. Fourier transforming the copy indices of the covariance average gives sectors $(V+U^*VU)/2$ with the three phases of $U$ given by the corresponding character on the three shifts. The trivial sector has determinant one. For two distinct phases the sectors have one exceptional party $i$. Conjugating by party phases turns the incident multipliers into $1/2$ while leaving the other edge unchanged. Write $f_i$ for this determinant. For three distinct phases all three off-diagonal multipliers can be made $-1/2$ by party phases (their cyclic product is $-1/8$), giving $F=\det(3D-V)/2^m$.

In the three-copy purity experiment there are two nontrivial sectors, both with determinant $f_i$. In the nine-copy experiment each $f_i$ and also $F$ occur twice. Thus $p_i^2=f_i^{-1}$ and $Z^2=(F\prod_i f_i)^{-1}$. The Schur complement on party $i$ in $V$ is $(V^{-1}_{ii})^{-1}=D_i^{-1}$, where $V^{-1}_{ii}$ denotes the diagonal block of the inverse. Halving the incident blocks changes this complement to $(3D_i+D_i^{-1})/4$. Taking the ratio of determinants gives $f_i=\det((I+3D_i^2)/4)$. Consequently
$$
 e^{24G}=\frac{F^2}{\prod_i f_i}
 =\frac{\det(3D-V)\det(3D-V^{-1})}{\det(I+3D^2)}. \tag{1}
$$
The second numerator factor equals the first by conjugation with $J$. The use of the full phase-space covariance includes arbitrary complex position kernels.

## 2. A tangent inequality with a block trace correction

Set
$$
 S=(3D)^{-1},\qquad Y=(3H)^{-1},\qquad T(x)=1/3+x^2 .
$$
Both $S,Y$ have spectrum in $(0,1/3]$. Define
$$
 \Phi(X)=\log\det(V-X)+\log\det(V^{-1}-X),\qquad
 \Psi(X)=\operatorname{tr}\log T(X).
$$
For $X=S$ both differences are positive definite by inversion of $3D>V,V^{-1}$. For $X=Y$ this follows from $3H>V,V^{-1}$. Factoring out $3D$ in (1) and using $\det(I-SV)=\det(V^{-1}-S)\det V$ and its inverse counterpart gives
$$
 24G=\Phi(S)-\Psi(S).
$$
At $Y$, all of $Y,H,V,V^{-1}$ commute, and
$$
 (V-Y)(V^{-1}-Y)=I-2HY+Y^2=T(Y).
$$
In particular $\Phi(Y)=\Psi(Y)$.

The concavity of log determinant gives
$$
 \Phi(S)-\Phi(Y)\le
 -\operatorname{tr}\big[(2H-2Y)T(Y)^{-1}(S-Y)\big].
$$
On the scalar interval $[0,1/3]$ the function $b(x)=\log T(x)$ has
$b''(x)=2(1/3-x^2)/(1/3+x^2)^2\ge9/4$. Hence
$$
 \Psi(S)-\Psi(Y)\ge
 \operatorname{tr}\big[2YT(Y)^{-1}(S-Y)\big]+\tfrac98\|S-Y\|_F^2 .
$$
Indeed apply the scalar lower tangent bound to every eigenvalue pair of $S,Y$, multiplying by the squared overlap of the corresponding unit eigenvectors and summing. This proves the trace bound without any operator convexity assumption. Subtraction yields
$$
 24G\le -2\operatorname{tr}\big[HT(Y)^{-1}(S-Y)\big]-\tfrac98\|S-Y\|_F^2 . \tag{2}
$$

The first trace has the required sign even when $D$ and $H$ do not commute. Let $p(x)=1/(1/3+1/(9x^2))$, strictly increasing on $x>0$. Three times the trace is
$$
 \operatorname{tr}\big[p(H)(H-D)D^{-1}\big]
 =\operatorname{tr}\big[(p(H)-p(D))(H-D)D^{-1}\big] .
$$
The removed term is zero by $\mathcal P H=D$ and block diagonality of $D^{-1}p(D)$. Take orthonormal eigenbases $Hu_i=h_i u_i$, $Dv_j=d_j v_j$. The last trace is
$$
 \sum_{i,j}|\langle u_i,v_j\rangle|^2
 \frac{(p(h_i)-p(d_j))(h_i-d_j)}{d_j}\ \ge\ 0.
$$
This expansion uses cyclicity of the trace and commutation of $D^{-1}$ with $p(D)$ only. Therefore
$$
 \boxed{\displaystyle G\le -\frac{1}{192}\|D^{-1}-H^{-1}\|_F^2.} \tag{3}
$$
In particular $G=0$ forces $H=D$, and $H=D$ gives equality at zero by the identity at $Y$.

## 3. The equality state uses the given modes

If $H=D$, then $D$ commutes with $V$. Put $K=V-D$. Its diagonal blocks vanish and
$$
 K^2=D^2-I,\qquad JKJ^T=-K .
$$
The first identity follows by multiplying $V+V^{-1}=2D$ by $V$, and the second by purity. In party $i$ the two ranges $E_{ij}=\operatorname{ran}K_{ij}$ for $j\ne i$ are orthogonal. Indeed $K_{ji}K_{ik}=(K^2)_{jk}=0$ for distinct $i,j,k$, where the three-party hypothesis is used. Each range is invariant under $D_i$ and $J_i$ by $DK=KD$ and $JK=-KJ$. So is its local orthogonal remainder after removing both ranges. Each of these spaces admits an orthonormal canonical basis, by choosing successive unit vectors and their symplectic partners. This is a local symplectic choice of modes, including when some ranges are zero.

The off-diagonal map $K_{ij}$ vanishes on the complement of $E_{ji}$ and maps into $E_{ij}$. Thus $V$ splits into the pair spaces $E_{ij}\oplus E_{ji}$ and the local remainders. The Gaussian characteristic function factors, and purity makes every factor pure. Conversely any such triangle has $G=0$ by multiplicativity of the overlaps. On a single pure pair the relative shift has three cycles of length three, giving $Z=p_i^3$ and $p_i=p_j$ with the remaining purity one. This completes both directions with no extra modes.
