# NP-hard sign optimization with classically tractable Gibbs queries

**Result.** Even on connected positive semidefinite graph Laplacians with $O(n)$ Pauli strings and every bit active, estimating the value in PC-2927 to inverse-polynomial additive accuracy is NP-hard. The same family admits a classical polynomial-time Gibbs routine for **every** diagonal dual parameter in the problem. Using the standard bounded-degree MaxCut gap also gives hardness for a small constant additive accuracy.

## Construction

Take a MaxCut instance on a simple graph $G$ with $v\ge2$ vertices and maximum degree three. Write $k$ for its maximum number of cut edges. Pad by isolated vertices up to $N=2^l$, $v\le N<2v$. Join the components of the padded graph in a path by adding a bridge between successive chosen representatives, giving $G'$ with $b$ added bridges and maximum degree at most five. All bridges can be cut simultaneously by flipping whole components, so the new maximum is $k+b$.

Let $m=N^2$, $n=l+m$, $D=N2^m$. Output the succinct matrix and bound
\[
 C=L(G')\otimes I_{2^m}+I_N\otimes\frac1m\sum_{j=1}^m(I-X_j),
 \qquad B=12.
\]
This is the Laplacian of a connected weighted Cartesian product. The norm lies in $[2,12]$ by positivity, the top eigenvalue two of the second factor, and the bound twice the maximum degree on the first. No idle bit occurs: cube flips are present, and a connected base crosses each bit cut. Expand the first factor on $l$ qubits using $N^{-1}\mathrm{Tr}(P L(G'))$. Odd numbers of $Y$ give zero, all remaining coefficients are rational of polynomial bit length. At most $N^2+m+1$ Pauli terms result, constructible in deterministic polynomial time. Every generated Pauli is identity or $X$ on each cube bit, so diagonal elements are confined to the $l$-bit base register. There are at most $N$ up to phase, at most $4N$ including phases. The diagonal subgroup can be obtained by binary elimination on Pauli labels.

## Exact integral optimum

For any sign vector group its entries by the cube label. In each layer the Laplacian quadratic form is four times the number of cut edges, at most $4(k+b)$. For each cube bond the squared sign difference is at most four, and the weighted cube contribution is at most $2D$. Take one optimal base cut $z$ and set $x_{i,y}=z_i(-1)^{|y|}$. This simultaneously maximizes every layer and every cube edge. Thus
\[
 \max_x \frac{x^TCx}{DB}=\frac{4(k+b)/N+2}{12}.
\]
Successive possible cut values differ by $1/(3N)$. An estimator of error $1/(12N)$ recovers $k$ by subtracting the known offset and rounding. Equivalently the two cases $k\ge K$ and $k\le K-1$ give a many-one promise gap $1/(3N)$. This is already the requested hardness.

For the stronger error claim use cubic graphs. Their optimum is at least $3v/4$ by a random cut. An additive $\eta$ error in the normalized value gives at most $3N\eta<6v\eta$ error in $k$. Hence any fixed linear-in-$v$ gap for cubic MaxCut is preserved up to a constant factor. Here the only external hardness input is the standard bounded-degree MaxCut hardness result, e.g. Alimonti and Kann, *Some APX-completeness results for cubic graphs*, Theor. Comput. Sci. 237 (2000), 123–134. For a direct gap version see also [Berman and Karpinski](https://www.cs.umd.edu/~gasarch/TOPICS/pcp/BK99.pdf) on 3-Max-Cut. The gap transfer inherits the source reduction convention. The deterministic inverse-polynomial reduction above needs only exact decision hardness.

## Why the full Gibbs promise survives

Let $Z_s$ be the generated Hermitian diagonal strings on the base. For arbitrary specified dual parameters the exponent splits as a Kronecker sum with base
\[
 A=\lambda_0 L(G')/12+\sum_s\lambda_s Z_s
\]
and single-bit cube exponents $u(I-X)$ with $u=\lambda_0/(12m)$. The normalized Gibbs state factors, with base $e^A/\mathrm{Tr}(e^A)$ and $m$ copies of $(I-\tanh(u)X)/2$. All diagonal queries are base traces. The cost expectation is the base Laplacian expectation plus $1+\tanh u$, divided by twelve for the normalized cost. In particular the queried base matrices need not commute.

For numerical precision one may diagonalize the polynomial-size Hermitian base to small backward error, subtract the largest computed eigenvalue before exponentiating and discard underflowed terms below the requested tolerance divided by a polynomial in $N$. No eigenvalue separation is needed. Perturbing the exponent by $E$ changes its normalized Gibbs state in trace norm by at most $2\|E\|$: differentiate along the line and apply Schatten Hölder to $\rho^t E\rho^{1-t}$, then bound the normalization derivative. Thus polynomial bit complexity suffices even for large polynomial-bit parameters. The construction supplies the promised routine without knowing a cut.

## Interpretation

Hardness here concerns the discrete value. For the SDP with unit diagonal the same layer calculation on unit vectors gives the analogous formula with the base vector relaxation, by alternating the signs of a base vector solution. There is therefore no contradiction with efficient SDP estimation. The reduction embeds a polynomial-size hard base into an exponentially large connected graph and does not claim hardness exponential in $n$.
