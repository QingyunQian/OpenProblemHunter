# Positive-width interval below full filling

Here $k<m$ with $k$ tending to infinity. Keep the notation of the [proof](proof.md), put $b_0=m-k$, and consider $n=2s$. The symbol for the input now uses $t=|\sum_{i\le k}v_i^2|^2/Y^2$ and $Y=\sum_{i\le k}|v_i|^2$. These are independent beta variables with respective parameters $(1,(k-1)/2)$ and $(k,b_0)$ by Gaussian normalization. The density symbol is proportional to $t^sY^{2s}$.

For each $l$ write $J_l(t)$ for the shifted Jacobi polynomial of the full filling proof in dimension $k$. At bidegree $j=2l+h$ take the orthogonal functions
$$
 J_l(t)Y^{2l}P_h^{(b_0-1,k+4l-1)}(2Y-1).
$$
Indeed the balanced invariant polynomials under $O(k)\times U(m-k)$ on the sphere are polynomials in $Y$ and $Y^2t$ of weighted degrees one and two respectively. This follows by the same Gram contractions as before. Averaging any lower-degree test over these symmetries shows orthogonality also against non-invariant tests. The scalar products factor by first integrating $t$, then using the Jacobi weight with its first beta parameter shifted by $4l$.

Let $G_l$ denote $\|g_{2l}\|^2$ for full filling on $k$ modes at total $n$. The contribution of $(l,h)$ to $\|g_j\|^2$ in dimension $m$ is exactly
$$
 G_l
 \left[\frac{(k+n)_{2l}}{(m+n)_{2l}}\right]^2
 \frac{(m)_{4l}}{(k)_{4l}}
 \left[\frac{(n-2l)^{\underline h}}{(m+n+2l)_h}\right]^2
 \frac{(b_0)_h(m+4l)_h}{h!(k+4l)_h}
 \frac{m+4l+2h-1}{m+4l+h-1}.
$$
For verification, put $K=k+4l$. Under $\mathrm{Beta}(K,b_0)$, integrating the radial polynomial against $Y^{n-2l}$ and dividing by the mean of that power gives
$\binom{b_0+h-1}{h}(n-2l)^{\underline h}/(K+b_0+n-2l)_h$
by Rodrigues integration by parts. Its squared norm is
$(K)_h(b_0)_h(K+b_0-1)/(h!(K+b_0-1)_h(K+b_0+2h-1))$.
The two other radial factors come from the ratio of moments of $Y^{n+2l}$ and $Y^n$ and the inverse moment of $Y^{4l}$.

Divide by $\lambda_{m,n,j}(D_j(m)+D_{j-1}(m))$. The two falling-factorial factors cancel against the corresponding factors of $\lambda$. More precisely, after taking out $G_l/\lambda_{k,n,2l}$, the residual factors from the square brackets and eigenvalues are
$$
 \frac{(k+n)_{2l}}{(m+n)_{2l}}\,
 \lambda_{m+4l,n-2l,h}\le1.
$$
The full-filling estimate gives $G_l/\lambda_{k,n,2l}\le(1+2j)(1+j)D_{2l}(k)$. Combining dimensions and rising factorials gives
$$
 \frac{D_{2l}(k)}{D_j(m)}
 \frac{(m)_{4l}}{(k)_{4l}}\,
 \frac{(b_0)_h(m+4l)_h}{h!(k+4l)_h}
 =
 \binom jh\frac{(m+2l)_j}{(k+2l)_j}
 \frac{(b_0)_h}{(m+2l)_h}.
$$
The last norm factor in the preceding display for $\|g_j\|^2$ is bounded by $1+2j$. Overcount all $0\le h\le j$. For $j\le n\le Bm$ with $B<1$ we obtain
$$
 W_j\le(1+2j)^3 (m/k)^j
 \sum_{h=0}^j\binom jh (b_0)_h/m^h
 \le (1+2j)^3 (m/k)^j (1-j/m)^{-b_0}.
$$
In particular the exponential growth rate is at most
$\log(1/\alpha)+(1-\alpha)/(1-B)$ since $k=\lceil\alpha m\rceil$.

When $0<\sinh^2r<1$, take $a=\sinh^2r/3$ and $B=(1+\sinh^2r)/2$. These work uniformly for $1/2\le\alpha\le1$. The contraction constant $c$ in (2) depends only on these endpoints and stays positive. Choose $\xi>0$ sufficiently small that $\log(1/(1-\xi))+\xi/(1-B)<c$. This proves the asserted interval by summability in (1). It is a sufficient interval and no transition at its endpoint is inferred.
