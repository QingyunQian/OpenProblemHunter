# A radius-1/9 theorem for the three-qubit antipodal problem

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou)

## Statement

Use the standard computational basis indexed by $\mathbb F_2^3$ and
$H_{ij}=(-1)^{i\cdot j}/\sqrt8$. A monomial unitary is a permutation matrix multiplied by a diagonal unitary. All matrix distances below use the operator norm.

**Theorem.** If $U$ is an $8\times8$ unitary and
$$
  \|U-Q_1 H Q_2\|\le 1/9
$$
for some monomial unitaries $Q_1,Q_2$, then multiplying $U$ on the left by a monomial unitary produces an antipodal spectrum, counting multiplicities. For $Q_1=Q_2=I$, **any** of the eight row permutations $j\mapsto j+v$ for $v\in\mathbb F_2^3$ may be specified in advance. For general $Q_1,Q_2$ this gives eight distinct transported permutations. In a fixed chart only four real phase parameters are needed.

This is a partial result on [PC-90129](https://github.com/OpenRSI-Foundation/physics-commons/issues/1725), related to [Kang and Oh, Conjecture 4.11](https://arxiv.org/abs/2611.37362v2). It enlarges the sufficient radius $1/170$ in [Ma's Walsh ball theorem](https://github.com/giugame/qmiep-unitaries/blob/fcc740455176377b66c8f41c4eb807994668d25a/paper/main.tex) by a factor $170/9$. We use that work's skew monomial and replace the local Jacobian estimate with a boundary test for a four-parameter family. The proof is computer assisted. Section 4 specifies the finite certificate.

## 1. Four phases and a symmetry

First take $Q_1=Q_2=I$. Let
$$
 K=\operatorname{diag}(1,1,i,-i)\otimes
 \begin{pmatrix}0&1\\-1&0\end{pmatrix},\quad
 u(t)=\frac{1+it}{1-it},\qquad
 D(x)=\bigoplus_{j=0}^3\operatorname{diag}(u(x_j),\overline{u(x_j)}).
$$
Set $C=[-17/40,17/40]^4$ and $W(x,V)=D(x)KV$. Write
$$
 F(x,V)=(\operatorname{tr} W(x,V),\ \operatorname{tr}(W(x,V)^3))\in\mathbb C^2=\mathbb R^4 .
$$
For a unitary, these traces vanish exactly when the spectrum is antipodal. Indeed Newton's identities give $e_1=e_3=0$ in that case, and $e_{8-j}=\det(W)\overline{e_j}$ gives $e_7=e_5=0$. This makes the characteristic polynomial even. The converse follows by cancellation in pairs.

Since $K^T=-K$ and $K D(x)=D(-x)K$, we have
$$
 W(x,H)^T=-H D(-x)K\ \sim\ -D(-x)KH .
$$
It follows that $F(-x,H)=-F(x,H)$. It also follows that the spectrum at the opposite point is the negative of the original one.

## 2. The boundary estimate

For a complex matrix $A$ write $\operatorname{Re}_H A=(A+A^*)/2$. Suppose at some point of a face there is a complex unit $\eta$ such that $\operatorname{Re}_H(\eta W)$ has at least five strictly positive eigenvalues. An antipodal spectrum is impossible. Indeed, the real parts of the rotated eigenvalues of the unitary are exactly these Hermitian eigenvalues. Opposite pairs give at most four positive entries.

Here is the finite estimate used in the proof. On each of the four faces $x_k=17/40$ split the other three coordinates into closed cubes as specified in §4. For every leaf with center $x^*$ and half-width $h$ in those coordinates, the certificate supplies a nonzero Gaussian integer $c$ such that
$$
 \lambda_5^\downarrow\left(\operatorname{Re}_H\left(
 \frac{c}{|c|} W(x^*,H)\right)\right)>\frac19+2h . \tag{1}
$$
The opposite four faces have the same estimate with the sign of $c$ reversed by §1.

For any $x$ in this leaf and $\|V-H\|\le 1/9$ with $V$ unitary,
$$
 \| W(x,V)-W(x^*,H)\|\le\|V-H\|+\|D(x)-D(x^*)\|\le \frac19+2h,
$$
since $|u'(t)|=2/(1+t^2)$. Taking the Hermitian part after a unit phase is contractive. The five-dimensional positive subspace in (1) stays strictly positive for the perturbed matrix by the Rayleigh quotient. Thus
$$
 F(x,V)\ne0 \quad\text{for all }x\in\partial C,\ \|V-H\|\le1/9,\ V\text{ unitary}. \tag{2}
$$

## 3. Passing from the boundary to a solution

Choose the principal Hermitian logarithm $A$ with $H^*U=e^{iA}$. The path $V_s=H e^{isA}$ for $0\le s\le1$ stays in the ball. In a spectral basis each $|e^{is\alpha}-1|$ increases on this interval for $|\alpha|\le\pi$.

On the boundary of the five-dimensional box $C\times[-1,1]$ define
$$
 G(x,s)=\begin{cases}
 F(x,V_s)&s\ge0,\\
 -F(-x,V_{-s})&s<0.
 \end{cases}
$$
This is continuous across the equator by §1 and odd under $(x,s)\mapsto(-x,-s)$. Radial projection gives an antipode-preserving homeomorphism with $S^4$. The [Borsuk–Ulam theorem](https://www.cs.princeton.edu/courses/archive/spr05/cos598B/lec13.pdf) forces a zero of $G$ because an odd map to $\mathbb R^4$ takes equal values at some antipodal pair. By (2) this zero must be on a cap $s=\pm1$. Taking its antipode if necessary gives $F(x,U)=0$.

Let $e$ denote the least significant basis vector, $R_w$ the translation permutation by $w$, and $S_w$ the diagonal sign matrix with entries $(-1)^{i\cdot w}$. Then $S_w H R_w=H$. The preceding proof applied to $S_w U R_w$ gives antipodal $D(x)K S_w U R_w$. Moving $R_w$ around by similarity gives the left multiplier $R_w D(x)K S_w$, whose permutation is translation by $w+e$. This gives every translation, including the identity. Thus near $H$ row phases alone suffice even with the original ordering.

For general $Q_1,Q_2$ apply the normalized result to $Q_1^*UQ_2^*$. If $M$ is the multiplier found there, $Q_2^* M Q_1^*$ works for $U$ by similarity. The eight permutations stay distinct after fixed left and right compositions. Any overall phase is immaterial, so the first row phase can always be set to one.

## 4. Exact boundary certificate

The [certificate](faces.txt) contains four trees in increasing face index, each in preorder. A star subdivides a cube into its eight children, in lexicographic sign order. A pair of integers represents the real and imaginary parts of $c$ on a leaf. The trees start at half-width $17/40$. At depth $\ell$ set $q=40\cdot 2^\ell$, so $h=17/q$. A center coordinate $p/q$ off the fixed axis has children $(2p\pm17)/(2q)$. The root coordinates off the axis are zero. The verifier generates all child coordinates from the tree and checks that there are no trailing records.

For the center, repeat each numerator with signs $+,-$ to get $p_i$, $0\le i<8$. Define
$$
 Z=\operatorname{diag}(q+ip_i),\quad L=K(\sqrt8\,H),\quad
 b=\left\lfloor 2\sqrt8\,|c|\left(\frac19+\frac{34}q\right)\right\rfloor+1 .
$$
Here $i$ in the imaginary term denotes the imaginary unit. The verifier computes $b$ by integer square root and checks the strict inequality after squaring. With $D=Z(\bar Z)^{-1}$ and $B=\bar Z$, the Gaussian-integer Hermitian matrix
$$
 T=cZLZ+(cZLZ)^*-b Z\bar Z
$$
equals
$$
 2\sqrt8\,|c|\,B\left[\operatorname{Re}_H\left(\frac c{|c|} W(x^*,H)\right)
 -\frac{b}{2\sqrt8\,|c|}I\right]B^* .
$$
Consequently five positive eigenvalues of $T$ imply (1), by invertible congruence. Positive inertia is computed by fraction-free symmetric elimination. At step $k$ the pivot is the next leading principal minor $\Delta_{k+1}$, starting with $\Delta_0=1$. The trailing matrix is updated by
$$
 T'_{ij}=(T_{kk}T_{ij}-T_{ik}\overline{T_{jk}})/\Delta_k .
$$
This is the Schur complement scaled by the new pivot. Inductively the active matrix before a step is $\Delta_k$ times the ordinary Schur complement of the first $k$ original rows and columns, so the ordinary pivot is $\Delta_{k+1}/\Delta_k$. The verifier requires every pivot to be nonzero and real and every Gaussian-integer division to be exact. It counts consecutive minors with the same sign. Thus no tolerance or numerical spectral test enters (1).

The [integer replay](verify.py) checks 834, 834, 3851 and 3851 leaves on the four faces, respectively, a total of 9370 with minimum positive inertia five. Maximum depth is nine. The [output](verification.txt) records the counts. The optional floating-point generator only suggests subdivisions and separating directions. The proof uses the fixed certificate and exact replay.
