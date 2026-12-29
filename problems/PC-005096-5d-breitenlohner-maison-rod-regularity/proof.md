# PC-5096 · A conditional principal-minor balance test for simple rod poles

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11251#issuecomment-8150365175) · [Reproduction and references](README.md)

[Sakamoto and Tomizawa, arXiv:2612.14969v1](https://arxiv.org/abs/2612.14969v1) already obtain the monodromy residues from rod data, establish the congruence to the Lucietti–Tomlinson boundary formulation (§V B), and treat Myers–Perry including the singly rotating limit (§VI B). I withdraw the priority claim for both the residue conversion and the single-spin reconstruction. I retain them as checks of conventions.

I address a local balance diagnostic with supplied boundary moduli. The example checks the known single-spin metric. Global existence, uniqueness, determination of all compatible moduli and general smoothness are outside this result.

The known geometry and its factorization are due to earlier work. In particular [Sakamoto and Tomizawa, §III, (36)–(41)](https://arxiv.org/pdf/2510.02093#page=10) give the solution, charges and Weyl map and [their (64)–(68)](https://arxiv.org/pdf/2510.02093#page=14) complete the inverse calculation. The steps here link boundary data to the minimal vacuum block, give a determinant test and check the continuation explicitly. Equation numbers (1.7) and (2.7) below refer to the submission. Reference numbers use the linked PDFs.

## 1. Corrected left-axis integration

Use $m_1=\partial_{\tilde\phi}$ and $m_2=\partial_{\tilde\psi}$ with periods $2\pi$, $\partial_\psi=(m_1-m_2)/2$, $\partial_\phi=(m_1+m_2)/2$ and $(\rho_L,z_L)=2(\rho,z)$. In the basis $(\partial_t,\partial_\psi,\partial_\phi)$ write the Killing matrix as
$$
g=\begin{pmatrix} H&HA\\ A^TH&A^THA-\rho^2/\det H\end{pmatrix}.
$$
Here $A=(\hat A^0_\phi,\omega_{3,\phi})^T$. The term $\zeta^0\omega_{3,\phi}$ already enters through $H$. Write $b=\zeta^0$, $\tau=\tilde\zeta_0$, $U_*=e^{2U}$, $\eta=\mathrm{diag}(-1,1,-1)$. Where the reduction is defined,
$$
H=\begin{pmatrix}-y^2&-y^2b\\-y^2b&U_*/y-y^2b^2\end{pmatrix},\quad
S=\eta M=\begin{pmatrix}H^{-1}&H^{-1}\Phi\\ \Phi^TH^{-1}&\det H+\Phi^TH^{-1}\Phi\end{pmatrix}.
$$
Multiplying the upper right column $(\tau/y^2-yb(b\tau-\sigma)/(2U_*),y(b\tau-\sigma)/(2U_*))^T$ of $S$ by $H$ corrects (1.7) to
$$
\Phi=(-\tau,-(\sigma+b\tau)/2)^T .
$$
In particular $d\Phi_1=-U_*^2\star_3 d\omega_3-b\,d\tau$ from the original (1.3), indexing from zero. Since $d\Phi_0=y^3U_*\star_3(d\hat A^0+b\,d\omega_3)$, the coefficient matrix on these two curvatures is $(\det H)H$. With $\star_3(d\rho\wedge d\phi)=dz/\rho$ this gives
$$
d\Phi=\frac{\det H}{\rho}H(A_\rho\,dz-A_z\,d\rho).
\tag{1}
$$

Let $h$ be the left-axis $(t,m_1)$ block, $h_*=\det h$, and $B=(B_0,B_1)^T$ its Ernst potentials, zero at left infinity. By [Lucietti and Tomlinson, (20)–(21)](https://arxiv.org/pdf/2008.12761#page=11) and [(47)–(48)](https://arxiv.org/pdf/2008.12761#page=15), the mixed entries with $m_2$ are $4\rho^2 W/h_*+O(\rho^4)$, its square is $-4\rho^2/h_*+O(\rho^4)$ and $2W=dB/dz_L$. Assume smooth even expansions along this open axis. Put $P=\mathrm{diag}(1,2)$, $e=(0,1)^T$. Then $H_0=P^{-1}hP^{-1}$ and, since $\partial_\phi-\partial_\psi=m_2$,
$$
H(A-e)=\frac{4\rho^2}{h_*}\binom{W_0}{(W_1+1)/2}+O(\rho^4).
$$
Equation (1) and $\det H_0=h_*/4$ give $\partial_z\Phi=(2W_0,W_1+1)^T$. Thus
$$
\Phi(0,z)=\binom{B_0(2z)/2}{z+c+B_1(2z)/4}.
$$
In particular the sign in the second component is **positive after integration**.

Supply a symmetric rational transfer matrix $F$ in this same gauge, meaning that on the left axis
$$
-F^{-1}=\begin{pmatrix}I&0\\-B^T&1\end{pmatrix}
 \mathrm{diag}(h^{-1},h_*)\begin{pmatrix}I&-B\\0&1\end{pmatrix}.
$$
The upper right column of the last triangular factor times $G$ is $P\Phi$. Hence the analytic continuation of the axis matrix satisfies exactly
$$
\eta\mathcal M(w)=G^T[-F(2w)^{-1}]G,\qquad
G=\begin{pmatrix}1&0&0\\0&2&2(w+c)\\0&0&-1/2\end{pmatrix}.
\tag{2.7}
$$
We require the gauge $\mathcal M(\infty)=Y=\left(\begin{smallmatrix}1&0&0\\0&0&-1\\0&1&0\end{smallmatrix}\right)$. With $h_{00}(2w)=-1+O(w^{-1})$, $h_{11}(2w)=-4w+O(1)$, $h_{01},B=O(w^{-1})$, increasing $c$ by $\delta$ changes the limiting bottom right entry of $\eta\mathcal M$ by $-2\delta$. This fixes only a shift.

If $F$ and $F^{-1}$ have at most simple poles at $2w_i$, their residues give
$$
A_i=\tfrac12\eta G_i^T\mathrm{Res}_{2w_i}(-F^{-1})G_i,\qquad
B_i'=\tfrac12 G_i^{-1}\mathrm{Res}_{2w_i}(F)G_i^{-T}\eta,\qquad G_i=G(w_i).
$$
Here $\mathcal M=Y+\sum A_i/(w-w_i)$ and $\mathcal M^{-1}=Y^{-1}-\sum B_i'/(w-w_i)$. A zero residue is possible. This requires the actual moduli or their transfer matrix. Symmetry alone in the earlier (2.3) supplies no selection rule here.

## 2. Factorization and local test

Take real ordered poles with nonzero rank-one pairs $A_i=\alpha_i a_i a_i^T\eta$, $B_i'=\beta_i\eta b_i b_i^T$, $\det\mathcal M=1$. The double and simple pole coefficients in the inverse identity give $a_i^Tb_i=0$ and $\mathcal M_{\rm reg}(w_i)\eta b_i=\gamma_i\alpha_i a_i$. Put
$$
R_i=\sqrt{(z-w_i)^2+\rho^2},\quad t_i=(z-w_i+R_i)/\rho,\quad \nu_i=-1/R_i,
$$
$$
K_{ii}=-\gamma_i,\quad K_{ij}=\frac{a_i^Tb_j}{w_j-w_i},\qquad
\Gamma_{ii}=\frac{\gamma_i}{t_i\nu_i},\quad \Gamma_{ij}=\frac{a_i^Tb_j}{t_i-t_j}\quad(i\ne j\ \text{off diagonal}).
$$
Where $\rho>0$ and $\Gamma$ is invertible, the bulk matrix is
$$
M=Y\left[I+\sum_{ij}\eta b_i\,t_i^{-1}(\Gamma^{-1})_{ij}a_j^T\eta\right].
\tag{2}
$$
Indeed set $w=z+\rho(\lambda^{-1}-\lambda)/2$, $s_i=-1/t_i$, $T=\mathrm{diag}(t_i)$, $\widehat\Gamma=T\Gamma T$. Define $Z=I+\sum_i\lambda\eta b_i C_i/(\lambda-s_i)$ where the row vectors solve $\sum_j\widehat\Gamma_{ij} C_j=-a_i^T\eta/s_i$. The product $\mathcal M Z$ is regular at $s_i$. Its double pole vanishes by orthogonality, and its simple pole vanishes by this row equation since $1/w'(s_i)=-s_i\nu_i$, $\widehat\Gamma_{ii}=-\gamma_i/(s_i\nu_i)$ and $\widehat\Gamma_{ij}=a_i^Tb_j/(s_i-s_j)$ off diagonal. Consequently $\det Z=1$ by regularity and $Z(0)=I$. For $X^\sharp=\eta X^T\eta$, the product $Z^\sharp(-1/\lambda)\mathcal M Z$ is regular at the $s_i$ and by symmetry also at the $t_i$. It is constant and equals $Y Z(\infty)$, giving (2).

Use the signed determinant expression $E=\det\Gamma\prod_i(-t_i\nu_i)/\det K$ with $\det K\ne0$. Its geometric interpretation for the local test assumes $E=-(\det H)e^{2\nu_5}$ with $e^{2\nu_5}$ the coefficient of $d\rho^2+dz^2$. Write $\theta_i=\arctan t_i$ and $D_i=\sqrt{-t_i\nu_i}$. Since $\Gamma=\rho(K+T^{-1}KT^{-1})/2$,
$$
D_i\Gamma_{ij}D_j=K_{ij}\cos(\theta_i-\theta_j).
$$
The sign convention is such that a balanced primitive axis has squared conical parameter one. This gives $E\to1$ at infinity. At a fixed point of $(w_{m-1},w_m)$ the two angle groups tend to $\pi/2,0$ respectively. Within each group the cosine differs from one by $O(\rho^2)$ and every mixed permutation uses at least two $O(\rho)$ factors. Therefore
$$
E=\mathcal R_m+O(\rho^2),\qquad
\mathcal R_m=\frac{\det K_{<m,<m}\det K_{\ge m,\ge m}}{\det K}.
$$
Empty determinants are one. The estimate includes singular principal blocks. Rescaling $a_i,b_i$ rescales the corresponding row and column of $K$, leaving the ratio unchanged.

Assume independently that $g=g_0+O(\rho^2)$ has the stated one-dimensional limiting kernel, that $e^{2\nu_5}$ has positive finite limit and that the reduction is valid nearby. For kernel vector $V$ with nonzero $\partial_\phi$ coefficient $l$, the determinant in the basis $(\partial_t,\partial_\psi,V)$ is $-l^2\rho^2$. The other entries in the last column are $O(\rho^2)$, and $H_0$ is nonsingular since this basis complements the kernel. Thus $g(V,V)=-l^2\rho^2/\det H_0+O(\rho^4)$. For a primitive axis $(p,q)$ this gives the squared conical parameter $\lim_{\rho\to0}\rho^2e^{2\nu_5}/g(V,V)=\mathcal R_m/(p+q)^2$ when $p+q\ne0$. For a regular horizon with $g(V,V)\sim-\kappa^2\rho^2 e^{2\nu_5}$ it gives $\mathcal R_m=-(\Omega_1+\Omega_2)^2/\kappa^2$ when the sum is nonzero. If $l=0$, $\det H_0=0$ and $E\to0$ gives no such test. These statements cannot establish the kernels or the smoothness assumptions.

### Sensitivity of the local diagnostic

Let $d$ be the size of $K$, $M\ge\|K\|_2$ and $\|\delta K\|_2\le\epsilon$. Put $B=d\epsilon(M+\epsilon)^{d-1}$. Both the denominator and the numerator of $\mathcal R_m$ change by at most $B$. For the numerator use the determinant of the block diagonal compression of $K$ onto the two groups, whose norm and perturbation norm do not increase. For either determinant, replace columns one at a time and apply Hadamard's bound to each difference. Consequently if $B<|\det K|$,
$$
|\mathcal R_m(K+\delta K)-\mathcal R_m(K)|
\le \frac{B(1+|\mathcal R_m(K)|)}{|\det K|-B}.
$$
This is uniform in the choice of split and remains valid when a principal block is singular. For fixed primitive kernel and the same geometric hypotheses, a distance of $\mathcal R_m$ from $(p+q)^2$ exceeding this bound excludes local balance throughout the error ball. This calculation holds in a fixed normalization of the data.

## 3. Known single-spin family as a consistency check

In units $G_5=1$ take $\mu>a^2$, $d=\mu-a^2$, $w_{1,2}=\mp d/8$. The rods are $m_2$, $\xi=\partial_t+(a/\mu)m_1$, $m_1$. Use unit asymptotic time and nonrotating angles. The requested charges for this branch are
$$
M_{\rm ADM}=3\pi\mu/8,\qquad J_1=\pi a\mu/4,\qquad J_2=0.
$$
Equivalently set $\mu=8M_{\rm ADM}/(3\pi)$, $a=4J_1/(\pi\mu)$ and require the displayed endpoints after centering. The branch uses exterior Ernst endpoint values $(0,0),(-a,0)$, respectively, vanishing potentials at their own infinities and horizon twist jump $(a\mu,0)$. Its explicitly chosen transfer is
$$
F=-\eta Q^T,\quad Q=
\mathrm{diag}\left(-1,-1,\frac1{2(k+d/4)}\right)
\left(I+\frac{L C L^{-1}}{k-d/4}\right)
\begin{pmatrix}-1&-a&0\\0&2(k-d/4)&0\\0&0&-1\end{pmatrix},
$$
$$
L=\begin{pmatrix}-a/\mu&0&1\\1&0&0\\0&1&0\end{pmatrix},\qquad
C=\begin{pmatrix}0&0&-a\mu/2\\0&0&0\\0&0&d/2\end{pmatrix}.
$$
The first factor is the inverse left endpoint matrix. The second is the product of the lower horizon matrix and the inverse upper one in the adapted basis, and the last is the right endpoint matrix. Multiplication gives $F^T=F$, $\det F=-1$. With $c=-a^2/8$ in (2.7), taking residues gives
$$
\begin{array}{c|c|c|c|c}
i&a_i^T&\alpha_i&b_i^T&\beta_i\\\hline
1&(\mu,-2a,-a\mu/4)&1/(4d)&(0,-\mu/8,1)&-1\\
2&(-a/2,1,(2a^2-\mu)/8)&-\mu/d&(1,a/2,0)&\mu/4
\end{array}
$$
with constant term $Y$ and $K=\left(\begin{smallmatrix}-2a&4\\1&-2a/\mu\end{smallmatrix}\right)$, $\det K=-4d/\mu$. Thus the three ratios are $1,-a^2/d,1$.

Set $x=r^2>d$, $u=\sin^2\theta$, $v=1-u$, $0<u<1$. Write
$$
X=x(x-d),\quad \Sigma=x+a^2v,\quad D=X-a^2d\,uv,\quad N=(x-du)(x-dv).
$$
The Weyl coordinates are $\rho=\sqrt{Xuv}/2$, $z=(2x-d)(1-2u)/8$. They cover the open half-plane since $R_1+R_2=(2x-d)/4$ and $R_1-R_2=d(1-2u)/4$. Directly,
$$
(R_1,R_2)=\tfrac14(x-du,x-dv),\quad
(\rho t_1,\rho t_2)=\tfrac v2(x,x-d),\quad
d\rho^2+dz^2=\frac N{16}\left(\frac{dx^2}{X}+\frac{du^2}{uv}\right).
$$
Substitute these pairs in (2), using $\det(\Gamma/\rho)=-dD/(\mu X v^2)$. With $S=\eta M$ one obtains
$$
H=(S_{0:2,0:2})^{-1}=
\begin{pmatrix}
-1+\mu/\Sigma&-a\mu u/(2\Sigma)\\
-a\mu u/(2\Sigma)&(x+a^2u+a^2\mu u^2/\Sigma)/4
\end{pmatrix},\quad
\det H=-\frac{D}{4\Sigma},\quad E=\frac D N ,
$$
$$
\Phi=H S_{0:2,2}=\binom{-a\mu v/(2\Sigma)}
{z-a^2/8-v[2x\Sigma-\mu(x+a^2)]/(4\Sigma)} .
$$
Here $0:2$ means the first two indices. In particular $\Phi$ matches the left-axis constants. A primitive for (1) is
$$
A=\binom{a\mu xuv/D}{1-2xv(\Sigma-\mu)/D}.
$$
Indeed the transformed equations are $\Phi_x=2(\det H)H A_u/X$ and $\Phi_u=-2(\det H)H A_x/(uv)$, verified by differentiating these fractions. On the left $A=(0,1)^T$. This fixes the additive constants on the exterior side of $D=0$. The same rational primitive gives its meromorphic continuation, with no independent constants on the inner side. In particular the integral of the derivative along any complex detour avoiding the poles equals the endpoint difference. The primitive itself can diverge.

On either side of $D=0$, substitution in $g$ cancels all $D$ denominators. Also $-E/\det H=4\Sigma/N$. Returning to the original angles gives precisely
$$
ds^2=-dt^2+\frac{\mu}{\Sigma}(dt-au\,d\tilde\phi)^2
 +(x+a^2)u\,d\tilde\phi^2+xv\,d\tilde\psi^2
 +\Sigma\left(\frac{dr^2}{x-d}+d\theta^2\right).
\tag{3}
$$
This is the known vacuum metric (36) linked above. Since $\Sigma,N>0$ throughout the open exterior, these identities prove smooth matching of the five-dimensional metric and orbit factor. The inverse reduction need not exist on the dividing surface itself. In the open exterior $g^{tt}=-1-\mu(x+a^2)/(\Sigma(x-d))<0$, so $t$ is a time function. The left mixed entries with $m_2$ vanish identically. On the right the expansion of (3) gives $W_0=\mu a/(x+a^2)^2$, $W_1=0$, $dz_L=dx/2$, hence $B_0^R=-\mu a/(x+a^2)$ as required. The Komar twist jump is $4(J_1,J_2)/\pi$ by [Lucietti and Tomlinson, (13)](https://arxiv.org/pdf/2008.12761#page=8).

Finally put $dV=dt+(x+a^2)dr/(x-d)$, $d\varphi=d\tilde\phi+a\,dr/(x-d)$. Equation (3) becomes its time and angular part with $(dt,d\tilde\phi)$ replaced by $(dV,d\varphi)$, plus $\Sigma d\theta^2+2(dV-au\,d\varphi)dr$. At $x=d$ the Killing block has kernel $\xi$ in the open angular interval. There $\xi^\flat=(1-a^2u/\mu)dr$ and $\partial_r g(\xi,\xi)=-2\sqrt d(1-a^2u/\mu)/\mu$, so $\kappa=\sqrt d/\mu>0$. The ingoing determinant is $-x\Sigma^2uv$ away from the axes. At $u=0$ the shrinking field is $m_1$ and at $v=0$ it is $m_2$. The squared angular coefficients divided by $u$ and $v$ respectively approach $\Sigma$ on their own axes. In polar radii $\sqrt u$ or $\sqrt v$ the radial coefficient is even and has the same limit, and every mixed term with the shrinking angle carries the radius squared. Cartesian polar coordinates thus remove each axial degeneracy with period $2\pi$, also at $x=d$ where the remaining determinant after removing the polar Jacobian is nonzero. This covers both rod junctions and gives a smooth spherical horizon section. There is no axis-axis junction in this family.

## Reproduction

Run **python3 verify_all.py** with SymPy. The exact rational checks in **verification_output.txt** include the two twist signs, transfer, poles, normalized determinant, metric entries, both first-order equations and the ingoing change of coordinates. In the script $m=\mu$. Smooth continuation follows from the displayed denominators and charts. Historical sample grids and complex quadratures play no part in that inference.
