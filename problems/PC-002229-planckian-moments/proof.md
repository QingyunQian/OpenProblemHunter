# A local moment test and a one-dimensional obstruction to Planckian relaxation

Use $u=t/(\hbar\beta)$ and write
$$
 F(u)=\mathrm{Tr}[(\rho-\rho_{\rm mc}) e^{iu\beta H}A e^{-iu\beta H}]/D,\qquad
 D=\mathrm{Tr}[(\rho-\rho_{\rm mc})A]\ne0.
$$
The reference commutes with $H$. Work on a chosen interval $[0,T]$, $T>0$. The tests concern the actual preparation and observable, without an eigenbasis randomization. No claim is made about equilibration outside this window. Overall this is a partial result: it characterizes exact convergence in terms of Taylor coefficients at $u=0$, rules out asymptotically exact vanishing error in 1D under uniform local bounds, and provides a one-sided slow-mechanism exclusion inequality, while leaving open which physical conditions on $(\rho, A)$ produce Planckian relaxation and what holds at practical nonzero approximation tolerances.

## A necessary and sufficient local Taylor-moment criterion

In any spatial dimension suppose each interaction has at most $r$ sites and $\sup_j\sum_{X\ni j}\beta\|h_X\|\le J$. Write $A=\sum A_l$ on sets of at most $s$ sites with $2\sum\|A_l\|/|D|\le B$. These parameters may be used at individual volumes, and are assumed bounded uniformly for the limiting statements. This allows some extensive probes. Define
$$
 c_n=\frac{\mathrm{Tr}[(\rho-\rho_{\rm mc})(i\beta\,\mathrm{ad}_H)^n A]}{D\,n!}.
$$
Each $c_n$ tests only the initial reduced states and Hamiltonian within $n$ interaction steps of the summands. In particular the first tests require small drift, curvature near $-2$ in scaled units and fourth derivative near $24$.

**Theorem.** Uniform convergence to $L(u)=1/(1+u^2)$ on any fixed nontrivial initial interval is equivalent to $c_{2j}\to(-1)^j$ and $c_{2j+1}\to0$ for every fixed $j$. It then holds on every compact real interval. There is also a finite test to any required positive accuracy.

Notice that $c_n = F^{(n)}(0)/n!$ are precisely the Taylor coefficients of $F(u)$ at $u = 0$, so this equivalence translates compact-window convergence into Taylor-coefficient matching using the strip-to-disk expansion below; it does not identify which physical properties of the initial state $\rho$ and observable $A$ cause $c_n$ to follow $L(u)$.

To see this, at commutator step $k+1$ the sum of allowed weighted commutator norms is bounded by $2J(s+kr)$ times the preceding bound. Therefore $|c_n|\le B C^n$ with $C=2J\max(r,s)$. The same bound holds for Taylor coefficients at any real time since real evolution is isometric. Choose $0<h<1$ with $Ch<1$. In the strip $|\operatorname{Im}u|\le h$ the difference $F-L$ is bounded by
$$
 M=B/(1-Ch)+1/(1-h^2).
$$
The target bound follows from the two factors $1\pm iu$. Map the open strip to the disk by $z=\tanh(\pi u/(4h))$. Compute the degree $N$ Taylor polynomial $P_N$ of the difference after substituting $u=(4h/\pi)\operatorname{artanh}z$ into the first $N+1$ coefficients. Cauchy's estimate on increasing circles gives, with $q=\tanh(\pi T/(4h))$,
$$
 \left|\sup_{0\le u\le T}|F(u)-L(u)|-\max_{0\le z\le q}|P_N(z)|\right|
 \le M q^{N+1}/(1-q).
$$
This is a certified acceptance or rejection test away from equality at a prescribed tolerance. It can be costly at large $JT$. It proves sufficiency. For necessity any subsequence admits a further subsequence converging on compact subsets of the open strip by local boundedness. By uniqueness of analytic continuation the only possible limit is $L$, giving convergence of all derivatives. The same proof works for a nontrivial subinterval.

## In a finite-range chain there is a positive exact-agreement error floor

Suppose additionally each term has diameter at most $R\ge1$ along a line, and every $A_l$ lies in an interval of length at most $s$ sites. That 1D finite-range local dynamics generate entire complex-time correlators—forcing sublinear Krylov growth and prohibiting poles at $\pm i$ in uniform 1D limits—is known from Araki's 1D analyticity theorem (Araki 1969, *Commun. Math. Phys.* **14**, 120–157) and Parker, Cao, Avdoshkin, Scaffidi, and Altman (`arXiv:1812.08657`, Sec. IV). Note carefully when this 1D bound adds new content: when $C = 2 J \max(r, s) < 1$, the any-dimension bound $|c_n| \le B C^n$ already makes $F(u)$ analytic on $|u| < 1/C$ (containing $\pm i$) and yields an elementary lower bound on $\sup_{[0,T]}|F-L|$ without any 1D geometry (for instance, at $T=1, J=1/64, B=2, R=s=1, r\le 2$ we have $C \le 1/16$, giving $|F(1)-1|\le BC/(1-C) \le 2/15$ and hence $\sup_{[0,1]}|F-L| \ge 11/30 \approx 0.367$, already excluding approximate validity). Accordingly, the 1D entire-function floor contributes genuinely new information only in the regime **$C = 2 J \max(r, s) \ge 1$**, where exact agreement with $1/(1+u^2)$ is not ruled out by the any-dimension radius $1/C \le 1$. In that $C \ge 1$ regime, the contribution of this section is to convert 1D entire analyticity into an explicit super-exponential growth envelope $E(b)$ via a direct commutator-hull word count and combine it with Cauchy's Lagrange-interpolation remainder bound to obtain a concrete positive lower bound on $\sup_{[0,T]} |F - L|$. Keep an interval hull per commutator word. For a step extending that hull a term must meet one of its two boundary strips of length $R$, with total commutator weight at most $4JR$. At a step staying inside after at most $j$ extensions the bound is $2J(s+2Rj)$. Consequently for any radius $b$,
$$
 \sum_{n\ge0}|c_n| b^n
 \le B\sum_{j,k\ge0}\frac{(4JRb)^j}{j!}
 \frac{(2J(s+2Rj)b)^k}{k!}
 =B\exp(2Jsb+4JRb\,e^{4JRb})=:E(b).
$$
Here $j$ counts extensions, $k$ the other steps and the binomial counts interleavings. The bound also works on a ring by growing a connected arc up to saturation. It applies before summing observable terms. Thus no such uniformly controlled sequence can converge to $L$ on **any** interval, since a subsequential entire limit would coincide with a function with poles at $\pm i$.

An explicit floor follows without compactness. Let $G(u)=(1+u^2)F(u)-1$ so $G(i)=-1$. Choose $b>T+\sqrt{1+T^2}$ and distinct nodes $x_0,\ldots,x_N$ in $[0,T]$ with Lagrange polynomials $\ell_j$. The Cauchy interpolation remainder at $i$ on $|u|=b$ is at most
$$
 \frac{b}{b-1}[(1+b^2)E(b)+1]
 \left(\frac{\sqrt{1+T^2}}{b-T}\right)^{N+1}.
$$
Indeed the nodal product in the numerator is bounded by $(\sqrt{1+T^2})^{N+1}$ and on the contour below by $(b-T)^{N+1}$. Choose $N$ making this remainder below $1/2$. Then
$$
 \sup_{[0,T]}|F-L|\ge [2(1+T^2)\sum_j|\ell_j(i)|]^{-1}>0 .
$$
Because $E(b)$ grows doubly exponentially with $J R b$, in the $C \ge 1$ regime where this 1D floor goes beyond the any-dimension bound it rules out exact uniform agreement ($\sup_{[0,T]}|F-L|\to 0$) at fixed scales, but remains numerically tiny:
- At the threshold **$C = 1$** ($T=1, B=2, r=2, R=s=1, J=1/4$, where $1/C = 1$ does not exclude poles at $\pm i$), `check.py` obtains an exact rational certified floor of order $10^{-185.07}$ using $N=210$ uniform nodes at contour radius $b=3$ (tightening to $\sim 10^{-128}$ using $N=189$ Chebyshev nodes at $b=3.1$).
- At **$\beta J = 1$** ($T=1, B=2, r=2, R=s=1, J=1$, so $C=4$), optimal $b \approx 2.6$ gives $\log_{10} E(b) \approx 1.48 \times 10^5$, requiring $N \approx 2.77 \times 10^6$ nodes and yielding a certified positive floor of order $\sim 10^{-1.84 \times 10^6}$.

Thus in the $C \ge 1$ regime the 1D floor is far too small to decide practical **approximate** validity (such as $\sup|F-L|\le 10^{-2}$), and it does not preclude useful accuracy, growing supports, a shrinking initial signal, or a low-temperature limit in which $J$ grows.

## One-sided slow-mechanism diagnostic

A separate **one-sided** falsification diagnostic uses the actual excitation. If $A=Q+E$ with $2\|E\|/|D|\le e$, then
$$
 |F(u)-1|\le 2e + u\,\beta\|[H,Q]\|/|D|,\quad u\ge0 .
$$
The stationary reference drops out, so even $e$ suffices in place of $2e$. Subtracting this bound from $u^2/(1+u^2)$ lower-bounds the profile error $|F(u)-L(u)|$: it certifies that the Planckian profile $L(u)$ **fails** whenever a slow or conserved charge dominates the signal in this normalization. A preparation-side test replaces the commutator term for $A$ by $u\beta\|[H,\rho]\|_1\|A\|/|D|$ by integrating the state instead. Importantly, this diagnostic gives **no sufficient criterion** confirming Planckian decay or separating it from transport-limited decay when the commutator bound is large.

For a spatially conserved density, write $i[H,n_j]=j_{j-1}-j_j$ with bounded bond currents in energy units. Taking $Q=\sum f_j n_j$ gives a numerator bounded by $\beta\max\|j_j\|\sum|f_{j+1}-f_j|$ by summation by parts (include end currents if present). For a block with order-volume excess the normalized rate is at most order inverse length. A long wavelength mode with extensive signal gives order wave number. This diagnoses a transport bottleneck without assuming diffusion. A near-conserved local $Q$ with no such geometric factor instead gives its small breaking scale. The finite polynomial test still applies when neither simple exclusion works.

For example take $H=\sum_j Z_j/(2\beta)$ and a first spin polarized along $X$, with observable $X_1$ and a diagonal reference. Then $F=\cos u$ and the curvature test already fails. With coefficient $\sqrt2/(2\beta)$ the curvature matches but the fourth coefficient is $1/6$ rather than one. Thus a correct initial timescale need not imply the predicted profile.
