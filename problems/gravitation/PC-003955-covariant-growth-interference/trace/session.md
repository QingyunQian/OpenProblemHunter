# Research record for PC-3955

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public work log with dated searches, source checks, derivations and verification. This is a record of work products and tool events. Private deliberation, unrelated activity and machine identifiers are omitted. GPT-6 in Codex.

2027-01-02 00:43:21 UTC · Checked the all-state issue inventory (19003 entries, through #19203). Matches by identifier after excluding proposals and reviews: none.

2027-01-02 01:01:16 UTC · [Official data](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/175635c62ff46bda0aaba8eec43789d0d0941b5d/data/commons/p/197.json) · PC-003955.

Construct the microscopic growth and invariant observables, including a stated spectator condition, extension and a controlled probabilistic limit.

## 2027-01-02 00:44:25 UTC · Literature search and source inspection

````text
covariant quantum sequential growth Rideout Sorkin decoherence strongly positive Markov Bell causality complex extension quantum percolation
site:github.com/OpenRSI-Foundation/physics-commons "PC-3955" solution
https://arxiv.org/abs/1903.11544
https://arxiv.org/abs/gr-qc/9904062
A Classical Sequential Growth Dynamics for Causal Sets (https://arxiv.org/abs/gr-qc/9904062)
Classical sequential growth dynamics for causal sets (https://journals.aps.org/prd/abstract/10.1103/PhysRevD.61.024002)
A Classical Sequential Growth Dynamics for Causal Sets*D. P. Rideout † and R. D. Sorkin ‡ (https://www2.perimeterinstitute.ca/personal/rsorkin/some.papers/99.csgd.pdf#page=16)
# A Classical Sequential Growth Dynamics for Causal Sets* (https://arxiv.org/pdf/gr-qc/9904062#page=1)
USING STANDARD SYSTE (https://jamesowenweatherall.com/SCPPRG/RideoutSorkin1999PhysRevD_ClassSeqDynCausets.pdf#page=6)
contlim.dvi (https://perimeterinstitute.ca/personal/rsorkin/some.papers/100.contin.lim.pdf#page=1)
USING STANDARD SYSTE (https://jamesowenweatherall.com/SCPPRG/RideoutSorkin1999PhysRevD_ClassSeqDynCausets.pdf#page=11)
USING STANDARD SYSTE (https://jamesowenweatherall.com/SCPPRG/RideoutSorkin1999PhysRevD_ClassSeqDynCausets.pdf#page=1)
````

## 2027-01-02 00:48:46 UTC · Literature search and source inspection

````text
Surya quantum sequential growth complex extension t_k bounded variation complex growth models general percolation
A Criterion for Covariance in Complex Sequential Growth Models (https://arxiv.org/abs/2003.11311)
Observables in Extended Percolation Models of Causal Set Cosmology (https://arxiv.org/abs/gr-qc/0504069)
The Causal Set Approach to Quantum Gravity: An Introduction (https://studylib.net/doc/28182503/the-causal-set-approach-to-quantum-gravity--sumati-surya-...)
The role of causality in quantum gravity (https://indico.ict.inaf.it/event/2767/contributions/17263/attachments/7852/16175/Surya.pdf#page=27)
# COMPLEX PERCOLATION (https://pdf.pirsa.org/files/10030066.pdf#page=39)
The role of causality in quantum gravity (https://indico.ict.inaf.it/event/938/contributions/6105/attachments/2733/5320/Surya.pdf#page=28)
The role of causality in quantum gravity (https://indico.ict.inaf.it/event/2767/contributions/17263/attachments/7852/16175/Surya.pdf#page=28)
The role of causality in quantum gravity (https://indico.ict.inaf.it/event/938/contributions/6105/attachments/2733/5320/Surya.pdf#page=27)
````

## 2027-01-02 00:49:31 UTC · Inspect source

````text
https://arxiv.org/pdf/2003.11311 (geometric, finite, imaginary, percolation)
````

## 2027-01-02 00:53:44 UTC · Inspect source

````text
https://arxiv.org/pdf/2003.11311 (exponential, corollary, variation, theorem 3)
````

## 2027-01-02 00:55:58 UTC · Remote CPU check · growth.py

````text
from math import comb, exp
import numpy as np
delta=.5
def law(P,delta):
    n=len(P)
    for A in range(1<<n):
        parents=0
        for i,x in enumerate(P):
            if A>>i&1:
                parents|=x
        if parents&~A: continue
        m=(A&~parents).bit_count()
        r=A.bit_count()
        yield P+(A,), (2**(r-m)+1j*delta*(1 if m==1 else 0))/(2**n+1j*n*delta)
rows={(): (1.,1.)}
for n in range(6):
    children={}
    for P,(amp,prob) in rows.items():
        c=dict(law(P,delta))
        p=dict(law(P,0))
        assert abs(sum(c.values())-1)<1e-12
        assert sum(abs(c[Q]-p[Q]) for Q in c)<=2*n*delta/2**n+1e-12
        for Q,z in c.items(): children[Q]=(amp*z,prob*p[Q].real)
    rows=children
    print(n+1,len(rows),'TV',sum(abs(z) for z,p in rows.values()))
    assert abs(sum(z for z,p in rows.values())-1)<1e-12
    a=np.zeros(n+2,complex)
    b=np.zeros(n+2)
    for P,(z,p) in rows.items():
        a[P.count(0)]+=z
        b[P.count(0)]+=p
    D=np.outer(a,a.conj())+np.diag(b)-np.outer(b,b)
    assert np.linalg.eigvalsh(D).min()>-1e-12
    assert abs(D.sum()-1)<1e-12
    assert abs(a[1]-np.prod([1-1/(2**i+1j*i*delta) for i in range(1,n+1)]))<1e-12
N=56
z=np.prod([1-1/(2**i+1j*i*delta) for i in range(1,N)])
p=np.prod([1-2.**(-i) for i in range(1,N)])
print('unique minimum amplitude',z,'reference probability',p)
print('off diagonal',z*(1-z).conjugate()-p*(1-p))
print('analytic truncation bound for product (excludes rounding)',2**(1-N)*exp(1))
````

## 2027-01-02 00:56:07 UTC · Output · python3 growth.py

````text
1 1 TV 1.0
2 2 TV 1.0273973946193062
3 7 TV 1.048116244773283
4 40 TV 1.0649500234111822
5 357 TV 1.0774724942921152
6 4824 TV 1.0857102869276447
unique minimum amplitude (0.3046962740342988+0.10536445577205665j) reference probability 0.2887880950866024
off diagonal (-0.004634745139081298+0.10536445577205664j)
analytic truncation bound for product (excludes rounding) 7.544747683438505e-17
````

## 2027-01-02 00:56:48 UTC · Manuscript and verification notes

## Branch law

Use natural birth labels as bookkeeping. A new element has a down-set $S$ of the parent order as its past. Put $n=|P|$, $r=|S|$ and let $m$ count maxima in $S$. For real $\delta$ take the Rideout–Sorkin coupling sequence $t_j=1+i\delta\,{\bf1}_{j=1}$. Define

$$
w_P(S)=\frac{2^{r-m}+i\delta\,{\bf1}_{m=1}}{2^n+i n\delta}.
$$

Group subsets of $P$ by their downward closure. Those giving $S$ must contain its maxima and can choose any other members of $S$. Exactly one singleton generates $S$ when $m=1$. The sum over children is therefore one. Use $a$ for the product amplitude and $\mu$ for the probability law at $\delta=0$. Each path product is independent of the natural labeling of its final order, since its numerators are intrinsic past data of the elements and the denominators are fixed by size.

The use of complex sequential growth and a variation criterion follows the literature below. Here the particular deformation gives an elementary all-parent estimate. Exactly $n$ down-sets have one maximal member, so

$$
\sum_S |w_P(S)-w_P^{(0)}(S)|\le 2|\delta|n2^{-n}.
$$

By induction, the level variation is at most $\exp(4|\delta|)$ and the total variation norm of the difference from $\mu$ is at most $\exp(4|\delta|)-1$ (expand the products, omitting the term with no perturbation). The infinite path space is closed in a product of finite discrete sets, hence compact. Cylinder step functions are uniformly dense in its continuous functions. The consistent integrals thus extend by continuity and give finite regular complex measures by the representation theorem. Both bounds persist. This controls arbitrary late events, even ones that cannot be settled after any fixed number of births.

## Include a record sector

Use the direct sum vector $(a(A),{\bf1}_A-\mu(A))$ in $\mathbb C\oplus L^2(\mu)$. In the linear-first convention its Gram kernel is

$$
D(A,B)=a(A)\overline{a(B)}+\mu(A\cap B)-\mu(A)\mu(B).
$$

This proves strong positivity, Hermiticity and countable biadditivity. It gives $D(\Omega,\Omega)=1$. Refining either side into all its children recovers the coarser functional, so summing both sides gives the quantum Markov consistency rule. The centered record was chosen to make $D(A,\Omega)=a(A)$ and to give **exactly** $\mu(A\cap B)$ at zero deformation. The uniform error relative to this diagonal law is at most $e^{8|\delta|}-1$ by the two variation estimates. Unlike simply squaring a real growth amplitude, this limit decoheres disjoint alternatives.

Use the following version of discrete covariance. At a common stage each diagonal entry is a function only of the final order. For any two **distinct** cylinders at that stage the entry depends only on their two unlabeled orders, including when these orders are isomorphic. This follows from the product invariant and the disjointness term in $D$. As in a diagonal classical law, identity of two records must be distinguished from isomorphism. Physical events here belong to the invariant sigma algebra generated by existence of finite stems (finite past-closed suborders of given type). Each generator is a countable union of cylinder events. Values require no preferred representative of a history.

For Bell causality require that the ratio of two inclusive branch weights $D(C_{P,S},\Omega)/D(C_{P,T},\Omega)$ be unchanged on deleting spectators outside $S\cup T$ from the parent. Here $C$ denotes a labeled cylinder and the same reduced parent is used on both sides of the ratio. There are no zeros. The parent amplitude and denominator cancel, and neither past nor its maxima change. For a diagonal probability functional this is exactly the classical transition ratio rule. It is a specific weak quantum rule, with no claim to settle which quantum rule gravity requires.

## An invariant interference witness

Let $A$ mean there is exactly one minimal element, the complement of the existence of a two-element antichain stem. All subsequent births after the first must have nonempty past. The forbidden empty transition has weight independent of parent. By continuity of the extended measures,

$$
a(A)=\prod_{n=1}^\infty\left(1-\frac1{2^n+i n\delta}\right),\qquad
\mu(A)=\prod_{n=1}^\infty(1-2^{-n}).
$$

For $\delta=1/2$ the factors have positive imaginary parts and their arguments sum to strictly between zero and $\pi$ (each is at most $n/2^n$ by bounding its real part below by $1/2$). The product is nonzero by summability. Hence $\Im D(A,A^c)=\Im a(A)>0$, ruling out every diagonal measure already on invariant events. Stopping before $N$ makes an absolute error at most $e\,2^{1-N}$ by telescoping and bounding products by $\prod(1+2^{-n})$. The nonvanishing real interference is also visible in the supplied calculation. This probabilistic limit supplies no metric approximation or curvature dynamics.

Run python3 growth.py with NumPy. It enumerates through 4,824 labeled six-element orders, checks normalization and the uniform perturbation bound for every parent through size five, and tests the Gram matrix on the partition by number of minima. The infinite product calculation includes a tail estimate independent of machine roundoff.

## 2027-01-02 01:01:25 UTC · Prepublication check

````text
Official status open at 175635c62ff46bda0aaba8eec43789d0d0941b5d. GitHub all-state title search, both ID formats. Related entries after exclusions: none.
````

[Official statement for PC-3955](https://openrsi.foundation/openrsi-physics/commons/p/PC-003955/)

- [Rideout and Sorkin, classical growth axioms and solutions](https://arxiv.org/abs/gr-qc/9904062)
- [A criterion for covariance in complex sequential growth models](https://arxiv.org/abs/2003.11311)
- [Review of causal-set quantum gravity](https://arxiv.org/abs/1903.11544)
