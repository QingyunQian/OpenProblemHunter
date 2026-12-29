# A third axis from a layered encoder

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This construction is used for [PC-90195](https://github.com/OpenRSI-Foundation/physics-commons/issues/2001). It is motivated by the recursive linear-size encoders of [Spielman](https://www.cs.yale.edu/homes/spielman/PAPERS/linearTimeIT.pdf). We give the construction and probability estimates in full. Both directions of propagation in the circuit matter for its use as an XYZ axis.

## 1. Required properties

There are fixed positive constants $\Delta,\kappa,c_1$, an unbounded sequence $n$ and binary matrices $H_C$ of size $4s$ by $2(n+2s)$ with $s=\Theta(n)$ such that, for
$$
 C=\begin{pmatrix}0&H_C^{\mathsf T}\\H_C&0\end{pmatrix},
 \qquad r_h(t)=1+t^h,
$$
the following hold.

* The maximum row weight of $C$ is at most $\Delta$. The check Gram matrix $H_C H_C^{\mathsf T}$ is nonsingular. Every nonzero vector of $\ker C$ has weight greater than $\kappa n$.
* There is a power of two $H<\tfrac14\log_2 n$ such that $C r_H(C)=0$. In particular zero is semisimple, the only other possible eigenvalue is one, and $r_H(C)$ projects onto $\ker C$ along $\operatorname{im} C$.
* For each $0\le m\le\kappa n$ there is a power of two $h=h(m)\le c_1\log_2(2+m)$ with the following property, uniform over coordinate sets $T$ of size at most $m$:
$$
 \operatorname{supp}(C^j y)\subseteq T\quad(0\le j\le h+1)
 \quad\Longrightarrow\quad r_h(C)y=0.                         \tag{1}
$$
Equivalently, writing $\pi$ for restriction to $T^c$, there exist linear maps $M_j$ such that
$$
                 r_h(C)=\sum_{j=0}^{h+1} M_j\pi C^j .          \tag{2}
$$
Indeed the kernel of the stacked observations lies in that of $r_h(C)$, so define the induced map on their image and extend it linearly. No sparsity is required of these $M_j$.

Binary weights below count individual bits. Circuit sizes and the intermediate expansion statements in Sections 2–4 count symbols over $\mathbb F_4$.

## 2. Two families of layer maps

Fix $b=2^{128}$, an integer $K=128$ for the output width (unrelated to logical dimension), and $n=n_* b^l$ with $n_*$ a sufficiently large fixed integer. Put $m_i=n/b^i$ for $0\le i\le l$. These constants prioritize simple inequalities. No practical size is claimed.

We use the following elementary fact about rectangular matrices between layers of fixed size ratio. For any sufficiently large integer $a$ and fixed positive integer $b'$ match the sockets of $M$ vertices of degree $a$ uniformly to the sockets of $M/b'$ vertices of degree $a b'$. With probability tending to one as $M$ grows, on either side of the matching any set $X$ of at most $\lambda M$ vertices has at most $2|X|$ repeated hits, for some $\lambda>0$ depending only on $a,b'$. For a set of size $x$ expose all its sockets in order. At each step the conditional probability of hitting a previously reached vertex is at most $C x/M$ for a constant $C$ provided $x\le M/(2b')$, since at least half the sockets are unexposed. The union bound for $2x$ repeated hits at some set of this size is at most
$$
 \binom Mx\binom{a b' x}{2x}(C x/M)^{2x}
 \le (C' x/M)^x .
$$
Sum on both sides up to $\lambda M$ with $C'\lambda<1/2$, using domination by $2^{-x}$ and convergence to zero at each fixed $x$. Give the matched edges arbitrary nonzero field weights, adding parallel contributions. At most $4|X|$ incidences reach nonsingleton targets, so the resulting linear map and its transpose increase every nonzero weight at most $\lambda M$ by a factor of at least $a-4$. This estimate only uses singleton hits.

Take $a=12$ and $b'=b$ to choose sparse downward matrices
$$
 D_i:\mathbb F_4^{m_i}\longrightarrow \mathbb F_4^{m_{i+1}}
$$
with the preceding expansion. Fix a constant $0<\eta<1/8$ at most the resulting $\lambda$. In particular a nonzero $y$ of weight less than $\eta m_i$ has $D_i y\ne0$.

We also choose sparse upward matrices $R_i$ of size $K m_i$ by $K m_{i+1}$ and input matrices $P_i$ of size $K m_i$ by $m_i$. Define the recursion
$$
     y_0=x,\qquad y_{i+1}=D_i y_i,\qquad
     z_l=P_l y_l,\qquad z_i=P_i y_i+R_i z_{i+1}\quad(i<l).
                                                               \tag{3}
$$
It will have the following two properties.

1. For every $i$, every nonzero input $y_i$ gives $|z_i|\ge K m_i/8$ after running the recursion from that layer.
2. Each $R_i$ and its transpose increase every nonzero weight up to $\eta' K m_i$ by a factor at least two for some fixed $\eta'>0$.

Choose $P_l$ using independent uniform entries. Each fixed nonzero input has independent uniform output symbols, so the probability of weight below $K m_l/8$ is at most $\exp(-K m_l/8)$ by the multiplicative Chernoff bound. This suffices after a union bound over $4^{m_l}$ inputs. Its dimensions are constant since $m_l=n_*$.

Now proceed from bottom to top, with the maps below level $i$ fixed. Take $M=K m_i$. Each of $R_i,P_i$ is sampled from the socket construction with $M$ output vertices of degree $a'$ and input vertices of respective degrees $ba',Ka'$. Use independent uniform nonzero edge weights in $\mathbb F_4$ and choose the fixed $a'$ large enough that $a'\eta\ge 4$ and $a'\ge 12$. For any fixed nonzero $y_i$, either $y_i$ has relative weight at least $\eta$ or $D_i y_i\ne0$ and $z_{i+1}$ has relative weight at least $1/8$. Thus in at least one matching the active inputs use at least $\eta a'M$ sockets. The probability of their missing a specified half of the output vertices is at most $2^{-\eta a'M}$ by sampling without replacement. Therefore except with probability at most $2^{M-\eta a'M}$ at least $M/2$ output vertices have an active incidence. Conditional on the matchings, those positions are independently nonzero with probability at least $2/3$, since revealing all but one active weight in a row leaves at most one of its three values causing cancellation. The probability of fewer than $M/8$ nonzero outputs is at most $\exp(-M/16)$ by Chernoff, since the mean is at least $M/3$. The union bound over the at most $4^{m_i}$ possible inputs tends to zero, using $K=128$. By the socket estimate the required two-sided expansion of $R_i$ also holds with probability tending to one. Choose $n_*$ large enough for the existence of good choices at every possible layer size. This argument chooses one layer at a time and does not require independence of the final choices.

## 3. Circuit equations and the symmetric adjacency

Let $w$ be the $s$ circuit symbols consisting of $y_1,\ldots,y_l$ followed by $z_l,\ldots,z_0$ in that order. The total
$$
               s=\sum_{i=1}^l m_i+K\sum_{i=0}^l m_i
$$
is $\Theta(n)$. Write (3) as $w=L w+P x$, where $L$ is strictly block lower triangular, and put $M=I+L$. The only connections from the first chain into the second are the $P_i$ shortcuts. There are no connections back. All matrices have bounded row and column weight, uniformly in $l$. Each directed path uses at most $2l+1$ circuit layers. In particular $L^{2l+1}=0$ for $l\ge1$.

Use $s$ extra symbols $v$ and take
$$
 H_0=\begin{pmatrix}P&M&0\\0&0&I_s\end{pmatrix},
 \qquad U=\begin{pmatrix}I&0\\I&I\end{pmatrix},
 \qquad \widehat H=U H_0\,\operatorname{diag}(I_n,U).
$$
Both changes of basis are local and involutory. The kernel of $\widehat H$ consists of $(x,w,w)$ with $M w=P x$. Its distance is at least $K n/8$ by the final $z_0$ layer in (3).

Set $B_0=P P^{\mathsf T}+M M^{\mathsf T}$. Since
$$
 U U^{\mathsf T}=\begin{pmatrix}I&I\\I&0\end{pmatrix},\qquad
 U^{\mathsf T}U=\begin{pmatrix}0&I\\I&I\end{pmatrix},
$$
the Gram matrix $\widehat H\widehat H^{\mathsf T}$ is similar, by conjugation with $U^{\mathsf T}$, to
$$
 U^{\mathsf T}U\begin{pmatrix}B_0&M\\ M^{\mathsf T}&0\end{pmatrix}
 =\begin{pmatrix}M^{\mathsf T}&0\\ B_0+M^{\mathsf T}&M\end{pmatrix}.
                                                               \tag{4}
$$
It is nonsingular and its difference from the identity is nilpotent, of index at most $2(2l+1)$ by the triangular form.

Replace $\mathbb F_4$ entries by binary multiplication matrices, using $1\mapsto I_2$ and a root of $t^2+t+1$ mapped to $\left(\begin{smallmatrix}0&1\\1&1\end{smallmatrix}\right)$. These matrices are symmetric and respect addition and multiplication. The replacement commutes with transpose, and one symbol is nonzero exactly when at least one of its two binary components is nonzero. This gives the asserted matrix $H_C$, the weight bound, and the distance statement for any fixed $0<\kappa<K/8$ since full row rank makes the check part of $\ker C$ zero.

Let $J=I+H_C H_C^{\mathsf T}$. For $k\ge0$ and any bit and check parts $(v_b,v_c)$,
$$
 C(I+C^2)^k(v_b,v_c)
    =(H_C^{\mathsf T}J^k v_c,\ J^k H_C v_b).                   \tag{5}
$$
Choose the least power of two $H\ge4(2l+1)$. Equation (4) implies $J^{H/2}=0$. Since $(1+t^2)^{H/2}=1+t^H$ in characteristic two, (5) proves $C r_H(C)=0$. Also $H<8(2l+1)<\tfrac14\log_2 n$ for all sufficiently large $l$. On the kernel $r_H(C)$ is the identity and on the image it vanishes, proving the projection assertion.

## 4. The local height estimate

First consider just one of the two directed chains of $L$, or the reverse chain with its maps transposed. Denote its shift operator by $D$. There is a function $a(m)=O(\log_2(2+m))$, uniform in $n$, such that
$$
 |D^j v|\le m\quad(0\le j\le a(m))\quad\Longrightarrow\quad D^{a(m)}v=0.
                                                               \tag{6}
$$
Indeed the layers have distinct geometrically spaced widths within a chain. Start with any one component surviving through all the steps. Its successive images have weight between $1$ and $m$, since distinct starting layers move to distinct layers for as long as they survive. For every transition whose larger layer width exceeds $m/\min(\eta,\eta')$ the weight at least doubles by Section 2. There are only $O(\log_2(2+m))$ other transitions and they form a single consecutive interval, at an end of the path, since the widths vary monotonically. Each consecutive run of doubling transitions has length at most $\log_2 m$. This bounds the length of any surviving path and proves (6) on increasing the constant. For $m=0$ take $a(0)=1$.

The same conclusion for $L$ and $L^{\mathsf T}$ follows with height $2a(m)$. Kill the first diagonal chain before applying (6) to the other one. Once the first chain is zero it stays zero and the off-diagonal connections make no further contribution. The order reverses for the transpose. Applying this argument again to the two blocks in (4) gives the following implication: if $J^j v$ has binary weight at most $m$ for $0\le j\le4a(2m)$, then $J^{4a(2m)}v=0$. The factor two allows for the local conjugation $U^{\mathsf T}$ and each binary support bounds its number of nonzero field symbols.

Choose $h$ the least power of two at least $8a(2m)$. Under the hypothesis of (1), for $0\le j\le h/2$ both $J^j v_c$ and $J^j H_C v_b$ have binary weight at most $m$. These vectors are check parts of $(I+C^2)^j y$ and $(I+C^2)^j C y$, hence supported on the same prescribed $T$. The preceding implication and (5) now give $C r_h(C)y=0$. But $r_h(C)y$ is itself supported on $T$ and the kernel distance exceeds $m$. It must vanish. This proves (1) and completes the construction.
