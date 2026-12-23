# PC-13048 | A future subtraction and a particle-state obstruction

There are two distinct finiteness tests. Here is a negative result for **regular perturbative transitions on the free asymptotic particle space**. In particular, even after subtracting the future endpoint, every nonzero scalar potential monomial of degree at least three made of strictly complementary fields fails a one-particle test. This failure persists if disconnected vacuum production is discarded. We also give a subtraction criterion for individual elements, for which the answer is different.

By a regular perturbative transition we require the first variation of the outgoing state of a fixed smooth packet to be a Hilbert vector in each particle-number sector. Equivalently the order-two transition probability into that sector must be finite, with the usual free resolution of identity. Allow boundary counterterms local in spatial position with finitely many derivatives at each order, including local functions of both asymptotic canonical data. Coefficients may depend on the regulator and subtraction scale. Nonlocal changes of particle states, finite observation intervals and nonperturbative changes of representation are outside this test. Use time-independent covariant bulk couplings and the BD free mode convention. The motivation is the light-field question after (74) in [2309.07092](https://arxiv.org/pdf/2309.07092). The [equal-time renormalization problem](https://arxiv.org/pdf/2312.17316) has a different final-state sum.

## 1. What can be subtracted

Set $H=1$, $h=d/2$, $\nu_i=\sqrt{h^2-m_i^2}$, $\Delta_i=h-\nu_i$, with $0<\nu_i<h$. For $u=-\eta$ each external mode has two Frobenius series of weights $\Delta_i$ and $d-\Delta_i$ in increasing even steps, with logs in resonant cases. Their coefficients are local spatial derivatives of the slow and fast canonical boundary fields. For a contact potential put $\alpha=\sum\Delta_i-d$. The unmodified integral converges at zero for $\alpha>0$, and generically fails otherwise. More precisely every term has measure

$$
u^{b-1}(\log u)^jdu,\qquad
b=\alpha+2a+2\sum_{i\in F}\nu_i ,
$$

where $F$ selects fast legs and $a\ge0$. For local derivative vertices use the actual weight of each term after contraction, counting a physical spatial derivative as one power and $u\partial_u$ as weight zero. Combine cancellations first. The necessary and sufficient contact endpoint test is absence of nonzero terms with $\Re b\le0$, with purely oscillatory endpoints interpreted according to the prescribed limiting convention.

For a cutoff $\epsilon$, add the lower primitive $\partial_b^j(\epsilon^b/b)$ for $b<0$ and $\log^{j+1}\epsilon/(j+1)$ for zero, times the local coefficient, with the integration oriented from $\epsilon$ upward. Only finitely many terms contribute. This constructs the fixed-momentum finite part. At finite mode cutoff one can implement a real boundary generator to first order by symmetric ordering. If one insists on a phase in the slow field alone, divergent terms involving the independent fast field are an additional obstruction. These observations concern boundary divergences, with conventional bulk ultraviolet renormalization understood.

## 2. A connected test for every complementary scalar potential

Take a nonzero monomial of degree $n\ge3$ with one leg $i$ of **largest** $\Delta_i$ incoming. Keep its momentum $\mathbf k$ in a compact set away from zero. Let the $r=n-1$ outgoing momenta sum to $\mathbf k$, and take their relative scale $K\to\infty$ with magnitudes $Kq_j$ in a compact shape patch bounded away from zero. Use independent relative momenta and impose the last by momentum conservation. For two outgoing particles the limiting magnitudes agree. This still leaves an open set of directions and an unbounded radial integral.

The leading incoming slow mode is proportional to $k^{-\nu_i}u^{\Delta_i}$. Rotate the outgoing modes to decaying $K_{\nu_j}$ Bessel functions. This rotation is legal at large $K$ because the sum of outgoing magnitudes exceeds $k$ strictly. The incoming growing exponential after rotation is then dominated. Scaling the integration variable by $K$ gives the following hard contribution up to a nonzero constant phase and normalization:

$$
k^{-\nu_i}K^{\nu_i-h(n-2)}
\operatorname{FP}\int_0^\infty dz\,z^{\beta-1}
\prod_{j\ne i} K_{\nu_j}(q_jz),\qquad
\beta=\Delta_i+(r-2)h .
\tag{1}
$$

Here $\beta-\sum_{j\ne i}\nu_j=\alpha$. At logarithmic resonances (1) includes a polynomial in $\log K$ as specified below. One can justify the expansion first in a Mellin regulator on the vertex measure by dominated convergence at infinity and a finite Frobenius subtraction on $(0,1)$. Incoming descendants or the incoming fast mode are smaller by positive powers of $K$ up to logs. The estimates hold uniformly on a smaller hard shape patch. This order of limits takes the renormalized amplitude at every finite momentum first.

**Nonvanishing lemma.** Use

$$
K_\nu(x)=2^{\nu-1}x^{-\nu}
\int_0^\infty da\, a^{\nu-1}e^{-a-x^2/(4a)} .
$$

The meromorphically continued integral in (1) equals

$$
\frac12\prod_{j\ne i}(2^{\nu_j-1}q_j^{-\nu_j}\Gamma(\nu_j))
\ \Gamma(\alpha/2)\ \mathbb E
\left[\left(\sum_{j\ne i}\frac{q_j^2}{4A_j}\right)^{-\alpha/2}\right],
\tag{2}
$$

where the $A_j$ are independent unit-rate gamma variables of shapes $\nu_j$. The identity follows first for positive regulator-shifted $\alpha$. At the physical point the expectation is finite, strictly positive and analytic in a strip about that point. For $\alpha<0$ the required inverse moments exist since for **every outgoing** $j$

$$
\alpha+2\nu_j=\sum_{\ell\ne j}\Delta_\ell-\Delta_j>0 .
$$

This is why the choice of incoming species matters. For $\alpha\ge0$ ordinary gamma moments suffice. Thus (2) is nonzero unless it has a pole at $\alpha=0,-2,-4,\ldots$. At such a pole the residue is nonzero. Multiplication by $K^{-\epsilon}$ in a measure regulator $u^\epsilon$ gives an unavoidable $-\operatorname{Res}\log K$ term at that same power. Rotating the cutoff changes local finite terms only.

**Local scheme independence.** Strip the product of outgoing slow coefficients, proportional to $K^{-\sum_{j\ne i}\nu_j}$. The hard term has remaining degree $-\alpha$. A local boundary vertex built on outgoing slow fields is a polynomial in momenta. At fixed incoming momentum its expansion on a scaled, momentum-conserving family has integer powers. In the scalar rotation-invariant parity-even part, its leading nonvanishing hard polynomial of odd degree changes sign under reversal of all hard relative vectors. The Bessel coefficient is even under that reversal. Thus an odd degree cannot cancel it on the full patch and its reverse. At a nonnegative even degree the nonzero logarithm distinguishes it. Negative and noninteger degrees cannot supply the leading polynomial. A fast outgoing field adds $2\nu_j>-\alpha$ when $\alpha\le0$ and positive degree when $\alpha>0$. In an independent basis of boundary jets, eliminate identities such as total derivatives before counting. More explicitly a local term with fast set $F$ is a polynomial times $\prod_{j\in F}|p_j|^{2\nu_j}$, possibly with logarithms for integer indices. One must account for potential cancellations of their leading hard symbols.

For this last point one can avoid all large-symbol cancellation issues by extracting the **incoming slow coefficient** as $k/K\to0$ at fixed total scaling degree. Scale all momenta, including $k$, first. Relative to all slow legs a local term has degree $a+2\sum_{j\in F}\nu_j$ for an integer derivative degree $a\ge0$. Every outgoing fast term is above the target degree. To see that different homogeneous degrees cannot conspire in the packet test, use an open interval of incoming magnitudes. At any fixed hard exponent $b$ the coefficient of a homogeneous degree $D$ has incoming homogeneity $D-b$ (after stripping the slow coefficients), up to powers of logarithms. This follows by scaling the independent momenta and then Taylor expanding in $k/K$ away from hard zeros. Distinct degrees are independent on that interval. At the target hard degree $b=-\alpha$ and incoming degree zero only slow legs without incoming suppression can contribute. A fast incoming leg carries a strictly positive power of $k$ and cannot contribute there. Thus the only competing term is the polynomial already treated. Faster growing boundary terms, if left uncanceled, themselves fail the norm test.

**The norm.** After smearing the incoming packet the spatial delta function sets its argument to total outgoing momentum. The volume of each dyadic hard shell in the other momenta scales as $K^{d(n-2)}$. The square of (1) gives an integrated contribution of order

$$
K^{d(n-2)}K^{2\nu_i-2h(n-2)}=K^{2\nu_i}
$$

on an open set where the coefficient survives, with additional squared logs in the resonant minimal scheme. Local scheme changes cannot make the leading surviving shell sum finite by the preceding independence argument. Choose the packet nonzero on the required incoming interval. This proves failure of regular perturbative unitarity already in the connected $1\to n-1$ sector. The ordinary vacuum-volume divergence played no role.

## 3. Scope beyond the monomial

For a polynomial potential, combine identical monomials in mass eigenfields first and normal order at the order being tested. At the first nonzero order the external species and multiplicity isolate a vertex. Thus **all** nonzero such purely complementary potentials, including those satisfying $\alpha>0$, fail the free-state test. The positive switch-off criterion controls fixed momenta only.

For a more general local vertex the same shell argument supplies a direct further test. Strip the common dilation scaling $K^{-h(n-2)}$ and expand its stripped incoming soft ratios. A surviving power $(k/K)^\lambda\log^p(k/K)$ with $\Re\lambda\le0$ and nonnegative integer $p$ obstructs the norm on that shape patch. Strictly positive exponents suffice for that hard region, without making any statement about other corners. Operators proportional to free equations of motion or total derivatives require removal of their pure boundary terms first. A full classification of all derivative cancellations, other asymptotic representations and nonperturbative resummation is not inferred from the potential theorem.

## 4. Check in four spacetime dimensions

For equal fields and a cubic, $q_1=q_2=1$, $\beta=3/2-\nu$. The independent square integral is

$$
2^{\beta-3}\Gamma(\beta/2)^2
\Gamma(\beta/2+\nu)\Gamma(\beta/2-\nu)/\Gamma(\beta).
$$

At $\nu=1/2$ the integrand is $\pi e^{-2z}/(2z)$ and the log coefficient is nonzero. The finite part is $-\pi(\gamma_E+\log2)/2$. Direct endpoint-subtracted quadrature is recorded in the log. These checks concern (1) and do not replace the state-space argument.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
