# Simultaneous separability of the boundary family

The [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9629#issuecomment-8111532454) proposed the three ingredients of this proof. Here I give constants, the uniform exceptional set and the product decomposition. This strengthens and supersedes the finite extension bound in [the original calculation](proof.md).

Let $n\ge m\ge480$, $N=mn$ and draw an ordered Haar orthonormal basis of $\mathbb C^m\otimes\mathbb C^n$. Let $P$ be its first ray and let $Y$ be diagonal in this basis with $3/m\ge x_1\ge\cdots\ge x_N\ge0$. Simultaneously for all such choices and $0\le\gamma\le 2$, $I+Y+\gamma P$ is separable outside a set of probability at most
$$
N m(m-1)\,9^{4n}e^{-12.96(N-2)/m}
+9^{2(m+n)}e^{-12(N-1)/m}.
$$
Both terms decay exponentially in n uniformly for the indicated dimensions, since $4\log 9<8.79$ and the prefactor is at most $n^4$.

## Uniform block bound

For each prefix projector $Q_h=UD_hU^*$, fix distinct A indices i,j and unit B vectors a,b. Then $u=U^*(e_i\otimes a)$ and $v=U^*(e_j\otimes b)$ are a uniform orthonormal pair. Conditional on u, v is uniform in its orthogonal complement. The component of $D_hu$ there has length $\sqrt{t(1-t)}\le1/2$, where $t=u^*D_hu$. A squared coordinate on a complex unit sphere of dimension d has tail $(1-z)^{d-1}$ for $0\le z\le1$, by normalizing d independent exponential squared moduli of complex Gaussian entries. Thus
$$
\Pr\{|u^*D_hv|>1.8/\sqrt m\}\le \exp[-4(1.8)^2(N-2)/m].
$$
Use Euclidean quarter-nets on the two complex unit spheres of dimension n, each of size at most $9^{2n}$ by packing disjoint radius-1/8 balls. A union bound gives the first exceptional probability. Approximating both maximizing vectors loses at most half the operator norm, hence $\|(Q_h)_{ij}\|\le3.6/\sqrt m$ simultaneously. With $x_{N+1}=0$, Abel summation gives $Y=\sum_h(x_h-x_{h+1})Q_h$. Every off-diagonal row sum in block norm is bounded by $(m-1)3.6x_1/\sqrt m\le10.8/\sqrt m<1/2$.

## Splitting the background

For each i < j with $r=\|Y_{ij}\|>0$ allocate the two-index block
$$
r\begin{pmatrix}I&C\\C^*&I\end{pmatrix},\qquad C=Y_{ij}/r .
$$
If $C=VSW^*$ is a singular value decomposition, it is the average of the unitaries $V(S\pm i\sqrt{I-S^2})W^*$. For either unitary, diagonalize on B. Each spectral projection of phase z is tensored with the positive two-by-two matrix with diagonal 1 and upper entry z on the corresponding A pair. This gives a separable sum. The remainder from $I/2+Y$ has only diagonal blocks $Y_{ii}+(1/2-\sum_{j\ne i}\|Y_{ij}\|)I\ge0$, so is separable as well.

## Splitting the spike

For any fixed product unit vector, the first Haar ray has squared overlap exceeding $12/m$ with probability at most $e^{-12(N-1)/m}$. Quarter-nets now in dimensions m and n, and the same bilinear estimate, give largest Schmidt coefficient squared $s_1^2\le48/m$ outside the second exceptional set. Hence $\gamma s_1s_2\le96/m\le1/5$.

In Schmidt bases let the first vector be $\sum_i s_i|ii\rangle$. Average the unnormalized product projectors formed from
$$
\left(\sum_i\sqrt{s_i}z_i|i\rangle\right)\otimes
\left(\sum_i\sqrt{s_i}\bar z_i|i\rangle\right)
$$
over independent uniform cube roots of unity. A term $|ij\rangle\langle kl|$ survives exactly when the multisets $\{i,l\}$ and $\{j,k\}$ coincide, since every exponent is between −2 and 2. The average is $P+\sum_{i\ne j}s_i s_j|ij\rangle\langle ij|$. Multiply by γ and add the remaining nonnegative diagonal product terms to obtain $I/2+\gamma P$. Adding the background proves the claim.

After normalization a mixture of products extends to every level by tensoring each conditional B state with itself k times, preserving positivity under every subsystem transpose. This excludes almost all ordered eigenbases for the specified spectra from a search for entangled APPT states. The exceptional bases and the worst-case problem remain open.
