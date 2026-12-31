# PC-91583 · Three consecutive rows rule out a Gaussian stabilizer at every mode count

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Do equally spaced phases give a maximal Gaussian orbit for a two-photon cutoff?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091583/)

**Full solution**

Yes. After a passive change of modes the linear coefficient vector is all ones and the quadratic coefficient matrix has entries $q_{\min(i,j)}$ off its diagonal and $\sqrt2 q_i$ on the diagonal. Any surviving passive generator would give a nonzero Takagi vector orthogonal to the linear term. Its first nonzero coordinate forces two incompatible conditions within the next two rows. Hence the full ket orbit has dimension $2m^2+3m+1$.

This answers the stated cutoff-two Gaussian question. The argument actually permits arbitrary unimodular phases in the reduced matrix with consecutive phases distinct. No projection of the generators to a finite photon sector is used.

## 1. The quadratic polynomial of this particular state

Use the Bargmann convention $a_j^\dagger=z_j$, $a_j=\partial_{z_j}$, so an occupation word contributes $z^{\mathbf n}/\sqrt{\prod n_i!}$. Reverse the mode numbering **after** ordering the words, so new mode 1 varies fastest. Set $T_i=i(i+1)/2$ and $\zeta=e^{2\pi i/J}$. Divide out the common vacuum amplitude. The linear monomial of mode $i$ has phase $\zeta^{T_i}$ and the degree-two monomial with $i\ge j$ has phase $\zeta^{T_i+j}$. Indeed there are $T_i$ words supported on the first $i-1$ new modes. The next block begins with the single photon in mode $i$, followed by the pairs $(i,1),\ldots,(i,i)$.

Substitute $\zeta^{-T_i}z_i$ for $z_i$. This is a passive unitary change of coordinates, preserving the specified class of generators. The resulting polynomial is
$$P=1+\mathbf1^{\mathsf T}z+\tfrac12 z^{\mathsf T}Mz,\qquad
M_{ij}=\begin{cases}q_{\min(i,j)},&i\ne j,\\
\sqrt2 q_i,&i=j,\end{cases}\qquad q_i=\zeta^{-T_{i-1}}.$$
Here $\mathbf1$ is the column of ones. The diagonal factor comes from the normalized two-photon word. We will use only $|q_i|=1$ and $q_{i+1}\ne q_i$, the latter following from $q_{i+1}/q_i=\zeta^{-i}$ and $1\le i<m<J$.

## 2. Reduction to an antilinear eigenvector

Suppose $HP=0$ in the full Bargmann space, denoting the transformed parameters again by $c,A,B,u$. Its degree-four term is the product of $\tfrac12 z^{\mathsf T}Bz$ with the nonzero degree-two part of $P$. The polynomial ring is an integral domain and $B$ is symmetric, so $B=0$. The degree-three term then forces $u=0$ the same way. The constant term forces $c=0$. The linear and quadratic terms are now precisely
$$ A\mathbf1=0,\qquad AM+MA^{\mathsf T}=0.\tag{1}$$
Hermiticity gives $A^{\mathsf T}=\bar A$. Thus the antilinear map $K(v)=M\bar v$ satisfies $KA=-AK$. If $A\ne0$, its complex range is a nonzero $K$-invariant subspace orthogonal to $\mathbf1$. On the underlying real inner product space $K$ is self-adjoint for $\mathrm{Re}(v^\dagger w)$ by symmetry of $M$. Its restriction has a real eigenvalue and a nonzero eigenvector. Multiplying the vector by $i$ reverses the eigenvalue sign if needed. Taking the complex conjugate of the vector gives $x\ne0$ such that
$$ \sum_i x_i=0,\qquad Mx=\lambda\bar x,\quad \lambda\ge0. \tag{2}$$
This step also allows singular $M$ and multiple singular values.

## 3. The row obstruction

Put $s=\sqrt2-1$. Subtract $q_j\sum_i x_i=0$ from row $j$ of (2). The result is
$$\lambda\bar x_j-s q_j x_j=\sum_{i<j}(q_i-q_j)x_i=:E_j. \tag{3}$$
Let $r$ be the first index with $x_r\ne0$. Its row gives $\lambda=s$ by absolute values, then $\bar x_r=q_r x_r$. The zero sum forces $r<m$, covering $m=1$ as well. For $j=r+1$ we have
$$s(\bar x_j-q_jx_j)=E_j=(q_r-q_j)x_r\ne0. \tag{4}$$
If $j=m$, then $x_j=-x_r$ and the left side of (4) is $-s E_j$, impossible.

Otherwise consider $k=j+1$. At $\lambda=s$ every row must obey $E_k+q_k\bar E_k=0$, by the left side of (3). On its right side this says
$$0=\sum_{i<k}(q_i-q_k)(x_i-\bar q_i\bar x_i).$$
All terms before $r$ vanish, and the $r$ term vanishes by its own row. The sole remaining term is $(q_j-q_k)(x_j-\bar q_j\bar x_j)$, nonzero by adjacent phase distinctness and (4). This is the contradiction.

Consequently $A=0$ and all Gaussian parameters vanish. The real infinitesimal action on the ket is injective, of rank $1+m^2+2m+m(m+1)=2m^2+3m+1$. This uses the ordinary smooth Gaussian action on the finite Fock superposition, which is a Schwartz vector. In particular the scalar generator was retained.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091583/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15755)

Eliott Z. Mamon, [Orbit dimensions in linear and Gaussian quantum optics](https://arxiv.org/pdf/2506.07995), Appendix J, Eq. (J29) and Conjecture J1. The present result concerns the Gaussian ket case in the question.
