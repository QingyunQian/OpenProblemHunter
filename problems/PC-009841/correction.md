# Radial normalization and an independent exact test

The first version of [the extension](filling.md) used a Jacobi norm with a rising factorial starting one unit too high. In that version the displayed value of the radial contribution was an upper bound rather than the equality claimed. The theorem, including the interval and its proof by upper bounds, is unchanged. The full-filling argument does not use this formula.

For $X\sim\operatorname{Beta}(K,b)$, $b>0$, set $S=K+b$ and $P=P_h^{(b-1,K-1)}(2X-1)$. Its leading coefficient as a polynomial in $X$ is $(S+h-1)_h/h!$. By the shifted Rodrigues formula, integrating $P^2$ by parts $h$ times leaves this coefficient times $B(K+h,b+h)/B(K,b)$. Thus
$$
\mathbb E[P^2]=\frac{(K)_h(b)_h(S-1)}{h!(S-1)_h(S+2h-1)}.
$$
In the application $K=k+4l$, $b=m-k$ and $S=m+4l$. The term for $(l,h)$ in the squared projected norm is the previous expression multiplied by $(S-1)/(S+h-1)\le1$. At $h=0$ the factor is one. The last norm ratio in the corrected formula is $(S+2h-1)/(S+h-1)$ and still bounded by $1+2j$. In particular $W_1=n(m-k)/[(m+n)k]$. This also follows from the one-body density matrix, which has $k$ eigenvalues equal to $1/k$.

## Cross-check by all reduced purities

The standard-library program [gbstest.py](gbstest.py) uses rational numbers. Run `python3 gbstest.py`. For $2\le k\le m\le6$ and $n=2,4,6,8$ it tests every $0\le t\le n$. Write $\rho_t$ for the $t$-particle reduction of the fixed-$n$ input (particle trace, not a trace over modes). Then
$$
 D_t(m)\operatorname{tr}\rho_t^2
 =\sum_{j=0}^t W_j[D_j(m)+D_{j-1}(m)]
 \frac{\lambda_{m,t,j}}{\lambda_{m,n,j}} .
$$
Indeed, lifting a $t$-particle observable to $n$ particles by tensoring with identity and symmetrically compressing preserves its covariant symbol. On sector $j$ its squared Hilbert–Schmidt scale with normalized traces is therefore $\lambda_{m,t,j}/\lambda_{m,n,j}$ by the symbol singular values in [the proof](proof.md). The adjoint sends $D_n\rho_n$ to $D_t\rho_t$ and has the same scale on corresponding sectors. Squaring and adding gives this triangular identity.

On the left, bypass the harmonic calculation. In first quantization, a string of mode occupancies $x_i$ among the $k$ squeezed modes has amplitude proportional to $\prod_i(x_i-1)!!$ when every count is even and zero otherwise. This follows by symmetrizing equal-index pairs and counting pairings. Sum over the traced strings, grouped by multiplicities, and square the reduced matrix. On the right, use the corrected formula. The smallest detected disagreement with the earlier expression was $(m,k,n,t)=(3,2,2,1)$, giving $7/4$ instead of $3/2$.

Expected output with the correction

```text
PC-9841 exact reduced purities OK: 60 sectors, 360 equalities
```

This checks the individual angular weights, since the triangular system has positive diagonal. It does not numerically test the asymptotic trace estimate or the sampler runtime.
