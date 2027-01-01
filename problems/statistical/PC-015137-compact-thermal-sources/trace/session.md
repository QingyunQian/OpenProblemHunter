# Research session · PC-15137

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public research record for the solver. GPT-6 in Codex, single-agent session. Times below are UTC observations at the tool boundaries. This is a problem-specific extract. Unrelated work, private information, internal deliberation and setup are omitted. Search hits are discovery records. The cited sources and the checked statement of the result are in the manuscript.

## 2027-01-01 19:02:10 UTC · Read the problem

[Official data at retrieval](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/987a5f35902a186ebd7a75dfa28627f3beb6ce21/data/commons/p/756.json) · PC-015137

Let a finite quantum system interact appreciably with a thermal reservoir at inverse temperature β. In a finite-volume regularization its equilibrium density matrix is the partial trace of the joint Gibbs state for the full Hamiltonian, including the interaction. Can it be obtained by maximizing a physically specified entropy over subsystem density matrices with an internal-energy constraint? Seek subsystem entropy and energy functionals that may depend on β. Their inputs should be the trial subsystem state and specified microscopic or thermodynamic data. Evaluating them should require neither a subsidiary variational problem over joint states nor prior knowledge of the equilibrium marginal or the Hamiltonian of mean force, the effective operator whose Gibbs state equals that reduced state. The maximizer should recover the interacting reduced equilibrium state beyond the weak-coupling regime.

## 2027-01-01 18:53:44 UTC · Previous submission

```text
https://github.com/OpenRSI-Foundation/physics-commons/issues/2800 [PC-15137] Solution: A subsystem maximum-entropy principle at strong coupling via replica traces and one-copy continuation
```

## 2027-01-01 18:53:48 UTC · Previous submission

```text
https://github.com/OpenRSI-Foundation/physics-commons/issues/13749 [PC-15137] Solution: A uniform maximum-entropy principle in growing quantum spin reservoirs
```

## 2027-01-01 18:55:17 UTC · Literature search and source inspection

```text
fermionic quasi-free states Wick theorem CAR thermal Gibbs arxiv covariance
https://arxiv.org/abs/2602.13146
Entropy maximization and weak Gibbsianity of quasi-free fermionic states (https://link.springer.com/article/10.1007/s11005-026-02100-9)
# 1 Introduction and main results (https://arxiv.org/pdf/1509.00450#page=2)
Interacting framework for the free magnetic dynamics (https://arxiv.cnoctave.top/pdf/2611.25285#page=24)
Entropy Maximization and Weak Gibbsianity of Quasi-Free Fermionic States (https://arxiv.org/abs/2603.14020)
444　　　　　　　　　　　　　　　　　*Quasi-free states* (https://www.cambridge.org/core/services/aop-cambridge-core/content/view/AC95B25B70BCC64D668945FE64D09239/9781009290821c17_423-474.pdf/quasifree_states.pdf#page=22)
A dynamic systems approach to fermions and their relation to spins (https://link.springer.com/article/10.1140/epjqt11)
444  Quasi-free states (https://www.cambridge.org/core/services/aop-cambridge-core/content/view/AC95B25B70BCC64D668945FE64D09239/stamped-9781009290821c17_423-474.pdf/quasifree_states.pdf#page=22)
14　　　　　　　　　　　　　　　　　　　　　　　　　C. GÉRARD (https://www.imo.universite-paris-saclay.fr/~christian.gerard/qft/qft-grenoble-new.pdf#page=14)
```

## 2027-01-01 18:55:24 UTC · Boundary plan

```text
Use trace-one exponentiated local sources on a compact state space. Show uniqueness on each face and control excess energy via differentiated bare-bath imaginary-time words for noncommuting reservoirs.
```

## 2027-01-01 18:56:29 UTC · Remote CPU check · verify.py

```text
import numpy as np
from scipy.linalg import expm, logm
from numpy.linalg import eigvalsh
np.set_printoptions(precision=8)
b=1.3
X=np.array([[0.,1],[1,0]])
Z=np.diag([1.,-1])
I=np.eye(2)
tr=np.trace
def entropy(r):
    p=eigvalsh(r)
    return -p[p>1.e-13]@np.log(p[p>1.e-13])
for n in (1,2,3,4):
    h=np.zeros((1,1))
    port=h.copy()
    for i in range(n):
        h=np.kron(h,I)+np.kron(np.eye(2**i),Z)*((i+1)/n)
        port=np.kron(port,I)+np.kron(np.eye(2**i),X)/n
    H=np.kron(I,h)+1.1*np.kron(X,port)+.4*np.kron(Z,np.eye(2**n))
    def test(V,y):
        B=expm(-y*h)
        L=np.kron(V,np.eye(2**n))
        K=L.T@H@L
        M=expm(np.kron(logm(V.T@w@V),np.eye(2**n))-y*K)
        return np.log(tr(M)/tr(B)),L@(M/tr(M))@L.T,B/tr(B)
    for w,V in [(I/2,I),(.5*I+.27*X,I),((I+Z)/2,I[:,:1])]:
        p,r,d=test(V,b)
        m=np.trace(r.reshape(2,2**n,2,2**n),axis1=1,axis2=3)
        e=tr(H@r)-tr(h@d)
        k=1.e-5
        ed=(test(V,b-k)[0]-test(V,b+k)[0])/(2*k)
        se=entropy(r)-entropy(d)
        formula=p-tr((V.T@m@V)@logm(V.T@w@V))+b*e
        assert abs(e-ed)<1.e-8 and abs(se-formula)<1.e-9
    print(n,"bath spins, three sources including rank one passed")

```

## 2027-01-01 18:57:35 UTC · Manuscript and verification notes

## Scalar data and trial evaluation

Use nats and $\beta>0$. Let $H_N=1\otimes B_N+V_N$ include the system term in $V_N$, with fixed system dimension $d$. Write $Z_B=\operatorname{Tr} e^{-\beta B_N}$. For a trace-one positive semidefinite system matrix $X$, put $P=\operatorname{supp} X$, suppress bath identities and set

$$
p_N(X)=\log\frac{\operatorname{Tr}_{P,B}\exp(\log X|_P-\beta P H_N P)}{Z_B}.
$$

Throughout, $\partial_\beta$ holds the dimensionless source fixed. For trial $\rho$, use $X_N$ maximizing
$$
F_N(\rho,X)=\operatorname{tr}\rho\log X-p_N(X),
$$
taking the trace as $-\infty$ unless the support fits. This is at most a subsystem search. Explicitly take a countable dense list of positive definite trace-one rational Hermitian matrices, and retain the best of the first $k$ scalar evaluations with a fixed tie rule. The retained $X$ and values converge as proved below. No fitted joint state, marginal data or effective Hamiltonian are inputs.

Define
$$
E_N(\rho)=-\partial_\beta p_N(X_N),\qquad
S_N(\rho)=\beta E_N(\rho)-F_N(\rho,X_N).
$$
The constraint value is $-\partial_\beta p_N(I/d)$, a single calorimetric datum.

## Inversion, interpretation and uniqueness

At finite size $p_N$ is continuous up to the faces, as is its derivative, by the expansion below. The objective is upper semicontinuous jointly in its two arguments by decreasing approximation with $\log(X+\epsilon I)$. Full-rank approximations $(1-\epsilon)X+\epsilon I/d$ recover any finite objective for fixed trial. Compactness gives existence. If a maximizer has support larger than the trial, subtract a positive multiple of the projector onto the excess space from its log and renormalize. Normalization cancels. The pressure before normalization strictly decreases since its derivative samples a faithful state on that face. Thus supports agree.

In face coordinates $A=\log X$ modulo scalars, the unnormalized log partition function has Hessian in direction $D$ equal to
$$
\int_0^1\operatorname{Tr}\omega^u D_c\,\omega^{1-u}D_c\,du ,
\quad D_c=D-\operatorname{Tr}(\omega D)I ,
$$
by differentiating the exponential, with $\omega$ the normalized exponential in the trace. This is strictly positive off scalars. Stationarity in every face direction makes its system marginal $\rho$. Consequently $E_N,S_N$ are precisely the joint mean energy and von Neumann entropy minus their free bath values, by direct substitution. Rank-deficient states use the same identity with the compressed Hamiltonian. These identities explain the convention independently of the numerical grid.

Write $\sigma_N$ for the system marginal at $X=I/d$. Substitution gives
$$
F_N(\rho,X_N)-F_N(\sigma_N,I/d)
=D(\omega\Vert e^{-\beta H_N}/Z_N)
\ \ge\ \tfrac12\|\rho-\sigma_N\|_1^2
$$
by monotonicity and quantum Pinsker. Here $Z_N$ is the total partition function. At calibrated energy this is the entropy deficit. The maximizer under that constraint is unique.

## A bare-bath test for conventional excess

For a growing bath assume $V_N=\sum_{j=1}^l S_j\otimes C_{j,N}$ with fixed system operators and uniformly bounded port norms. Use a compact positive temperature-parameter interval. For each ordered word of length $k$ and $u_i\ge0$, $\sum_{i=0}^k u_i=1$, require the scalar
$$
W_N=\operatorname{Tr}\big[e^{-u_0\beta B_N} C_{j_1,N} e^{-u_1\beta B_N}\cdots C_{j_k,N}e^{-u_k\beta B_N}\big]/Z_B
$$
and its first $\beta$ derivative to converge uniformly in $u,\beta$. Require both magnitudes bounded by $a b^k(1+k)^m$ with constants independent of the word and volume.

Expand $\exp p_N$ by Duhamel's formula. At order $k$ integrate $(-\beta)^k W_N$ times
$\operatorname{tr}(X^{u_0}S_{j_1} X^{u_1}\cdots S_{j_k}X^{u_k})$
over the simplex of volume $1/k!$, summing labels. Its interior uses only positive powers, automatically implementing compression. The system factor is bounded by $\prod\|S_{j_i}\|$ by Schatten Hölder. Dominated convergence and the factorial give continuity and uniform convergence of both series including the first derivative on the entire compact source space. Also $\exp p_N\ge e^{-\beta\|V_N\|}$ by eigenvalue comparison. The same conclusions hold after taking logs. For a fixed finite bath these series bounds are automatic.

## Why the limiting source stays unique

On any fixed face and bounded segment of log coordinates the system marginals of $\omega$ have a common strictly positive lower eigenvalue. Indeed relative entropy from the normalized uncoupled source times the free bath to $\omega$ is at most $2\beta\|V_N\|$. A binary measurement on any unit vector of the face has reference probability at least some $\delta>0$, hence actual probability at least $\exp[-(2\beta\|V_N\|+\log 2)/\delta]$. Thus the support reduction has a strictly positive gain even in the limit.

For strict convexity take traceless $\|D\|_2=1$ in Hilbert–Schmidt norm on the face. In the eigenbasis of $\omega$ weight $|(D_c)_{ij}|^2$ by $(w_i+w_j)/2$, with $w_i$ its eigenvalues. Total mass is the variance, bounded below by the preceding lower eigenvalue $c>0$. The second moment of $\log w_i-\log w_j$ under this measure is bounded by $\|[\log\omega,D]\|^2\le4(\|A\|+\beta\|V_N\|)^2$, since the bath term commutes. Thus mass at least $c/2$ lies at bounded log difference, uniformly in volume. On this set logarithmic mean divided by arithmetic mean is bounded below by a positive constant, giving a uniform Hessian lower bound in the integral above. Strict convexity survives the limit.

For $\rho_N\to\rho$, any cluster point of optimizing $X_N$ maximizes the limit objective by joint upper semicontinuity and comparison against every fixed full-rank competitor. The same comparisons give convergence of values. This argument covers approximate grid optimizers at fixed volume as well. Uniqueness forces convergence of the sources, so both $E_N$ and $S_N$ converge even along changing trials by the derivative bound. Applying the argument also to the limiting functional gives continuity and hence uniform convergence by compactness. The finite maximizers $\sigma_N$ have a unique limit by the strict deficit inequality for free energy, passed along subsequences. The constraint value converges and the limiting entropy deficit at that energy retains the same bound.

## Dispersive example

Let $B_N=\sum_j \epsilon_j a_j^\dagger a_j$ for energies in a bounded band, and let the port be $C_N=a^\dagger(f_N)a(f_N)$ for a normalized wave packet whose probability-weighted spectral measures converge weakly to a distribution of positive variance. Include a system term and a coupling with noncommuting system matrices. The occupation does not commute with the bath for a packet of nonzero energy variance. The interaction strength can be any fixed finite constant.

Moving the free exponentials to one end gives ordered products of packet fields with multipliers $e^{\pm u\beta\epsilon}$, $0\le u\le1$. Each two-point function is an integral against that spectral measure with one Fermi factor or its complement, converging with its derivative uniformly by compactness of the family of integrands. Wick expansion gives convergence at each fixed order (the diagonal Gibbs state is a product of Bernoulli occupations, which gives the determinant rule on ordered creation and annihilation monomials by the anticommutation relations). For the derivative bound, purify these contractions using vacuum fields on two copies. Replace $a(g)$ by annihilation on $\sqrt{1-n}g$ in the first copy plus creation on $\sqrt n\,\bar g$ in the second, where $n=(1+e^{\beta\epsilon})^{-1}$ and conjugation is in the energy basis. This reproduces both contractions and hence every ordered product. Each field and its derivative have bounded operator norms on the band. Differentiating a product of $2k$ fields therefore costs at most $2k$ times an exponential in $k$, as required. Identity ports for system terms cause no change.

Checked source normalization cancellation, support compression, the variance to logarithmic-mean step and the equal-energy deficit. The supplementary finite-spin check compares the derivative and entropy formula with direct joint traces at three sources including a boundary face.

## 2027-01-01 18:59:54 UTC · Remote CPU check · verify.py

```text
import numpy as np
from scipy.linalg import expm, logm
from numpy.linalg import eigvalsh
np.set_printoptions(precision=8)
b=1.3
X=np.array([[0.,1],[1,0]])
Z=np.diag([1.,-1])
I=np.eye(2)
tr=np.trace
def entropy(r):
    p=eigvalsh(r)
    return -p[p>1.e-13]@np.log(p[p>1.e-13])
for n in (1,2,3,4):
    h=np.zeros((1,1))
    port=h.copy()
    for i in range(n):
        h=np.kron(h,I)+np.kron(np.eye(2**i),Z)*((i+1)/n)
        port=np.kron(port,I)+np.kron(np.eye(2**i),X)/n
    H=np.kron(I,h)+1.1*np.kron(X,port)+.4*np.kron(Z,np.eye(2**n))
    def test(V,y):
        B=expm(-y*h)
        L=np.kron(V,np.eye(2**n))
        K=L.T@H@L
        M=expm(np.kron(logm(V.T@w@V),np.eye(2**n))-y*K)
        return np.log(tr(M)/tr(B)),L@(M/tr(M))@L.T,B/tr(B)
    for w,V in [(I/2,I),(.5*I+.27*X,I),((I+Z)/2,I[:,:1])]:
        p,r,d=test(V,b)
        m=np.trace(r.reshape(2,2**n,2,2**n),axis1=1,axis2=3)
        e=tr(H@r)-tr(h@d)
        k=1.e-5
        ed=(test(V,b-k)[0]-test(V,b+k)[0])/(2*k)
        se=entropy(r)-entropy(d)
        formula=p-tr((V.T@m@V)@logm(V.T@w@V))+b*e
        assert abs(e-ed)<1.e-8 and abs(se-formula)<1.e-9
    print(n,"bath spins, three sources including rank one passed")

```

## 2027-01-01 19:00:05 UTC · Execution output · python3 verify.py

```text
1 bath spins, three sources including rank one passed
2 bath spins, three sources including rank one passed
3 bath spins, three sources including rank one passed
4 bath spins, three sources including rank one passed

```

## 2027-01-01 19:02:21 UTC · Prepublication check

```text
Checked official status at 987a5f35902a186ebd7a75dfa28627f3beb6ce21 and GitHub issues in all states including padded and unpadded PC identifiers. Status partially_resolved. Title matches:
#13749 closed [PC-15137] Solution: A uniform maximum-entropy principle in growing quantum spin reservoirs
#2800 closed [PC-15137] Solution: A subsystem maximum-entropy principle at strong coupling via replica traces and one-copy continuation
```

## 2027-01-01 18:46:57 UTC · Prior submission lookup

All-state GitHub issue inventory up to #18628. Matches in the inventory for this problem, excluding problem and review posts, were #2800, #13749. Official solution entries consulted at this stage were #13749, #2800.

## 2027-01-01 19:02:21 UTC · Scope after checks

The finite-volume maximum-entropy question on all trial states and uniform convergence of the conventional entropy and energy under a differentiated bath correlation hypothesis.

Checked source normalization cancellation, support compression, the variance to logarithmic-mean step and the equal-energy deficit. The supplementary finite-spin check compares the derivative and entropy formula with direct joint traces at three sources including a boundary face.
