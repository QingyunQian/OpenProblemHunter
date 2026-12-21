# A transfer theorem for correlated errors

Use the construction and notation of [Sections 1–4](README.md). The same decoder can be used even when the physical error at one qubit is correlated with errors on distant qubits. This extension also gives a finite-size sufficient condition.

**Theorem.** Write $E$ for a random physical Pauli. Suppose that for every set $F$ of physical qubits
$$
\Pr[F\subseteq\operatorname{supp} E]\le p^{|F|}.
\tag{2}
$$
This is the local stochastic noise model. The Pauli types can be arbitrary. Let $D$ bound the number of incidences per data site, $W=\lceil\log_2(N+2)\rceil$, $B=2W+2$, $\lambda=6\sqrt p<1$. After the face corrections and gauge reduction, the effective data Pauli $E_0$ satisfies (2) on the data qubits with parameter at most
$$
\beta=p+\frac{2D}{3}\left(\frac{2\lambda^2}{(1-\lambda)^2}
+\frac{NB\lambda^{W+1}}{1-\lambda}\right).
\tag{3}
$$
For $N\ge128$ and $p\le1/576$, this is at most $(1+96D)p$. In particular, when $d_0\ge\delta N$ and
$$
p\le\min\left\{\frac1{576},\frac{\delta}{4e(1+96D)}\right\},
$$
the probability of failure of the entire block is at most $2^{-\lceil\delta N/2\rceil}$.

### Joint witnesses

Fix a set $U$ of data sites. If all are in the support of $E_0$, each has at least one witness from the following list.

* Its own data qubit has a physical fault.
* One of its at most $2D$ rectangles has wrong terminal parity. By the deterministic argument of Section 3, there is a simple path of length $\ell$ from a bottom stub to another side in the dual, together with $\lceil\ell/2\rceil$ distinct crossed edges all bearing X or Y errors. Ties in the face correction cause no difficulty since flipping a zero-syndrome path cannot lower its weight.

For every specific choice of witnesses at all sites in $U$, the required physical fault sets are **disjoint**. A common root or elbow carries no qubit. A geometric crossing or overlap identifies no edges. A site's two rectangles per incidence are assigned to that site alone. Thus (2) applied once to the union bounds the probability by the product of the factors $p$ for data witnesses and $p^{\lceil\ell/2\rceil}$ for path witnesses. This product bounds a joint event even when the actual probabilities do not factor.

Sum over choices. Per bottom start there are at most $3^{\ell-1}$ paths since the first edge is fixed. Each has at most $2^\ell$ choices of faulty subset. Their total cost at length $\ell$ per start is at most $\lambda^\ell/3$. For paths to a vertical side at most $2(\ell-1)$ starts can contribute. To reach the top requires $\ell\ge W+1$, with at most $NB$ starts. Summing gives the parenthesis in (3) divided by three for each rectangle. The sum over witness choices at the different sites now factors algebraically, giving
$$
\Pr[U\subseteq\operatorname{supp} E_0]\le\beta^{|U|}.
$$
This is an unconditional bound. No bound after conditioning on a particular observed syndrome is needed.

### Constants and block recovery

For $\lambda\le1/4$ and $W\ge8$, using $N\le2^W$ gives
$$
\frac{NB\lambda^{W-1}}{1-\lambda}\le
\frac{32(W+1)}{3\cdot2^W}\le\frac38 .
$$
The last expression decreases with $W$. Since $32/9+3/8<4$, each rectangle costs at most $4\lambda^2/3=48p$. This proves the linear transfer bound. Section 4 shows that the known corrections give precisely the updated syndrome of $E_0$. For minimum-weight outer recovery a failure requires at least $h=\lceil\delta N/2\rceil$ erroneous data sites. Taking a union over their $h$-subsets yields
$$
\Pr[\text{block failure}]\le {N\choose h}\beta^h
 \le (2e\beta/\delta)^h\le 2^{-h}.
$$
The transfer estimate itself allows any outer decoder with a guarantee under local stochastic Pauli errors. It uses only perfect center measurements. It makes no assertion about faulty measurements, coherent errors or the cost of optimal outer decoding.

### Finite check with identical failure indicators

Run **python3 correlated_check.py** alongside **verify.py**. The two $2\times1$ rectangles have separate qubits. For each of seven corresponding pairs, independently put X on both members with probability $p^2$, with $p=1/1024$. Every prescribed set meeting $a$ pairs has inclusion probability $p^{2a}$, which satisfies (2). The script checks all $2^{14}$ prescribed sets, computes both terminal failures on all $2^7$ noise outcomes and verifies their joint bound with exact rational arithmetic. The two failures are identical events of probability strictly between zero and one. Multiplying their marginal probabilities would underestimate the joint probability. This control tests the small-rectangle witness bound before the asymptotic layout estimates.
