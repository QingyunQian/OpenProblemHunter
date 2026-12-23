# PC-14085 | Incompatibility of the universal XXZ rate laws and an unconditional quadratic bound

Let $x=\gamma/\pi\in(0,1)$, $\Delta=\cos(\pi x)$, $F_x(t)=-\log|A_x(t)|$, with $+\infty$ at a zero. All coefficients below refer to the **amplitude**. See [Stéphan, §§3–4, especially (29)](https://arxiv.org/pdf/1707.06625) and the [later time-evolution formulas](https://arxiv.org/abs/2112.12092).

1. **The two universal laws in the question cannot hold together.** Even positive quadratic lower rates on a dense set force a dense $G_\delta$ of irrational angles to exceed any preassigned continuous positive $g(t)=o(t^2)$ on arbitrarily late windows $[T,mT]$ of arbitrarily large relative length, by arbitrarily large factors. This includes $g=t\log t$ at large $t$. If the proposed rational coefficients hold, such angles can also have windows of uniformly arbitrarily small $F_x(t)/t^2$. Conversely, if all irrationals obey even $O(t)$, a dense open family of intervals has locally uniform $O(t)$ bounds **including its rationals**.
2. **Without either prediction**, put $a=|\Delta|$, $\theta=\arccos a$ and

$$
 I(a)=\int_0^\infty\frac{dp}{(\cosh p-a)^2}
 =\frac{\sin\theta+(\pi-\theta)\cos\theta}{\sin^3\theta}.
$$

Then

$$
 0\le \liminf_{t\to\infty}\frac{F_x(t)}{t^2}\le \frac1{8I(a)} .
$$

This bounds any putative quadratic leading rate, is sharp at the free point, and is asymptotic on the upper side to $\theta^3/(8\pi)$ near either isotropic endpoint. It is a liminf bound, allowing isolated real zeros.

The category statement concerns the simultaneous quantifiers in the question. It does not establish the rational asymptotics, identify the rate at a prescribed irrational angle or give a Lebesgue-almost-everywhere conclusion.

## 1. Domain-wall dynamics and regularity

Label up spins from right to left, with initial positions $1-j$ for $j\ge1$. Their rightward displacements form a partition $\lambda$ after finitely many exchanges, and every partition is reached by adding boxes. Let $N$ count boxes, $U$ add a box in all possible ways, $D=U^\dagger$, $K=(U+D)/2$, and $B$ be diagonal with half the number of incident edges in Young's lattice. If there are $k$ distinct positive row lengths, the numbers of removable and addable boxes are $k$ and $k+1$, respectively. These are precisely the possible oriented exchanges. The shifted spin Hamiltonian and initial vector are

$$
 H_\Delta=K-\Delta B,\qquad \Omega=|\varnothing\rangle .
$$

Each unlike bond has diagonal energy $-\Delta/2$ and off-diagonal exchange $1/2$. In particular $B=k+1/2\le 2\sqrt{N+1}$ since $k(k+1)/2\le N$.

We use $DU-UD=1$ on finite vectors, the [Young lattice identity](https://math.mit.edu/~apost/courses/18.217_2022/Lectures_13_15.pdf). The diagonal difference is one, and for different diagrams at a common level the common predecessor and successor counts agree by intersection and union. Inductively $\|U|_{N=n}\|\le\sqrt{n+1}$ by $\|Uu\|^2=\|Du\|^2+\|u\|^2$. Also $K\le B$ as quadratic forms by the graph Laplacian.

Compress first to levels $N\le M$, retaining the original diagonal. These estimates persist. On levels up to $n$ the Hamiltonian has norm as a map to levels up to $n+1$ at most $C\sqrt{n+1}$, uniformly for $|\Delta|\le1$. Thus $\|H^j\Omega\|\le C^j\sqrt{j!}$ and analogously for any finite vector starting at a fixed level. Finite vectors are analytic, giving the self-adjoint closure. Truncated series converge locally uniformly in complex time by stabilization of each fixed power and the majorant $\sum_j(C|t|)^j/\sqrt{j!}\le\sqrt2\exp(C^2|t|^2)$ by Cauchy–Schwarz. The same vacuum series is obtained by taking open chains out to infinity, since each fixed path stays near the initial wall and removing exchanges at the ends only decreases the level estimates. This proves joint finite-time continuity and an entire extension of finite quadratic type.

One can quantify continuity. Along a real-time normalized orbit, the commutator with $N$ gives $|d\langle N\rangle/dt|\le\sqrt{\langle N+1\rangle}$. Hence $\|B\psi(t)\|\le2+|t|$. Duhamel in the truncations and then passage to the limit give

$$
 |A_\Delta(t)-A_{\Delta'}(t)|\le|\Delta-\Delta'|(2|t|+t^2/2).
$$

Here subscripts denote anisotropies. Conjugation by $(-1)^N$ gives $H_\Delta\mapsto-H_{-\Delta}$, so the modulus is even in $\Delta$.

## 2. Relative windows and the universal claims

Suppose on a dense set $S$ each $x$ has $\liminf F_x(t)/t^2>0$. Fix integers $m\ge2$, $j\ge1$, and $n\ge2$. The union over integers $T\ge n$ of the conditions

$$
 \max_{T\le t\le mT}|A_x(t)|\exp(jg(t))<1
$$

is open by compact-interval continuity and dense since it contains $S$. Intersect over $m,j,n$ and remove the rationals. Baire's theorem gives the claimed residual set. In particular if the rational conjecture holds, a universal irrational linear law is impossible. The same intersection can accommodate any countable prescribed list of subquadratic scales.

For the second type of window the proposed rational coefficient is

$$
 c(p/q)=\sin^2(\pi p/q)\big[(q/(q-1))^2-1\big]/24 .
$$

Rationals with $c<1/(2j)$ are dense. If their predicted limits hold, the union over $T\ge n$ of $\min_{[T,mT]} |A_x(t)|\exp(t^2/j)>1$ is open dense too. Intersecting gives both behaviors at the same irrational parameters. If the proposed positive linear coefficient holds even on a dense set, impose in addition the open window conditions $|F_x(t)/t-\sin(\pi x)/2|<1/j$ throughout the window. These are again dense after union over starting times because they contain that dense set. This gives alternating linear and superlinear windows under the two dense-set assumptions.

Conversely put $C_j=\{x: |A_x(t)|\ge e^{-jt}\ \text{for every }t\ge j\}$. These sets are closed relative to $(0,1)$. If every irrational has $F_x(t)=O_x(t)$, their union covers the irrationals. Every nonempty open interval is then covered by the closed sets and the countably many rational singletons. Some $C_j$ has relative interior there. The union of the interiors is the required dense open set. These arguments use no time-asymptotic interchange of rational approximants.

## 3. A weighted imaginary-time estimate

By the symmetry take $\Delta=a\ge0$. Work in the level truncation. For $\psi(s)=e^{sH_a}\Omega$, $u=e^{pN}\psi(s)$ and $p\ge0$ define

$$
 G(s,p)=\log\|u\|^2+2p .
$$

Use normalized expectations in $u$. Conjugating $U,D$ multiplies them by $e^p,e^{-p}$, so

$$
 G_s=2\langle\cosh(p)K-aB\rangle
 \le 2(\cosh p-a)\langle K\rangle
 \le 2(\cosh p-a)\sqrt{\langle N+1\rangle},
 \qquad G_p=2\langle N+1\rangle .
$$

The crucial first inequality uses $K\le B$. Along a decreasing path $p(s)$ from $P>0$ to zero in time $T$, completing the square yields

$$
 \frac{dG}{ds}\le\sqrt2(\cosh p-a)\sqrt{G_p}-|p'|G_p
 \le \frac{(\cosh p-a)^2}{2|p'|}.
$$

Choose $ds/dp=-T/[I_P(\cosh p-a)^2]$ with $I_P$ the integral defining $I$ cut at $P$. Integrating gives

$$
 \log\langle\Omega,e^{2TH_a}\Omega\rangle\le 2P+\frac{T^2}{2I_P}.
$$

Pass to the infinite volume by the series estimate. First let $T\to\infty$, then $P\to\infty$. Thus $\limsup_{\tau\to\infty}\tau^{-2}\log A_a(i\tau)\le b:=1/(8I(a))$. The integral follows by differentiating $\int_0^\infty(\cosh p-a)^{-1}dp=(\pi-\theta)/\sin\theta$, evaluated by $u=\tanh(p/2)$.

## 4. Returning to real time

For $z=re^{i\phi}$ in the upper half-plane the spectral measure gives $|A_a(z)|\le A_a(i r\sin\phi)$. Suppose the real liminf of $F/t^2$ exceeds $b$. Choose $d>b'>b$ with $F(t)\ge dt^2$ eventually. For any fixed $0<\alpha<\pi/2$, sector comparison for $\log|A_a|$ gives, for $0\le\phi\le\alpha$,

$$
 \log|A_a(re^{i\phi})|
 \le C_\alpha+r^2
 \frac{-d\sin(2(\alpha-\phi))+b'\sin(2\phi)}{\sin(2\alpha)} .
$$

Indeed this harmonic majorant holds on the boundary rays after adding a constant, by the real and imaginary estimates. Add $\varepsilon r^\rho\cos(\rho(\phi-\alpha/2))$ with $2<\rho<\pi/\alpha$. It dominates on large circular arcs by finite quadratic type and is positive on both rays. Apply the maximum principle and send $\varepsilon$ to zero.

As $\alpha\uparrow\pi/2$ the displayed quadratic coefficient tends uniformly to $-\infty$ on $[\pi/6,\pi/3]$. Choose one fixed $\alpha$ so its negative contribution there outweighs the global quadratic growth bound on the rest of a circle. For large $r$ the circular average of $\log|A_a|$ would then be negative, contradicting subharmonicity and $A_a(0)=1$. This proves the real-time bound.

At zero anisotropy the commutator and $D\Omega=0$ give $e^{sK}\Omega=e^{s^2/8}e^{sU/2}\Omega$ directly by differentiation. Hence $A_0(t)=e^{-t^2/8}$ and $I(0)=1$, checking sharpness and the amplitude convention.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
