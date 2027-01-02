# Research record for PC-8733

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public work log with dated searches, source checks, derivations and verification. This is a record of work products and tool events. Private deliberation, unrelated activity and machine identifiers are omitted. GPT-6 in Codex.

2027-01-02 00:43:21 UTC · Checked the all-state issue inventory (19003 entries, through #19203). Matches by identifier after excluding proposals and reviews: none.

2027-01-02 01:01:16 UTC · [Official data](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/175635c62ff46bda0aaba8eec43789d0d0941b5d/data/commons/p/436.json) · PC-008733.

What can an observer infer about an entropy-sized Hilbert space from the persistence or decay of a stationary thermal two-point function?

## 2027-01-02 00:44:28 UTC · Literature search and source inspection

````text
finite Hilbert space static de Sitter correlators recurrences bound late time finite time dimension entropy thermal observer
site:github.com/OpenRSI-Foundation/physics-commons "PC-8733" solution
https://arxiv.org/abs/2006.06872
https://link.springer.com/article/10.1007/JHEP09(2026)211
Conditional Cosmological Recurrence in Finite Hilbert Spaces and Holographic Bounds Within Causal Patches (https://inspirehep.net/files/9107785fef8aecde819421970d47223b#page=23)
De Sitter Holography: (https://par.nsf.gov/servlets/purl/10285031#page=30)
Cosmology and the S-matrix (https://escholarship.org/uc/item/0rj2q0hx)
*Higher-spin holography in de Sitter space* — Yasha Neiman (https://inspirehep.net/files/c7f1aea42597300ef165efc445f36c18#page=4)
Conditional Cosmological Recurrence in Finite Hilbert Spaces and Holographic Bounds Within Causal Patches (https://inspirehep.net/files/9107785fef8aecde819421970d47223b#page=6)
Conditional Cosmological Recurrence in Finite Hilbert Spaces and Holographic Bounds Within Causal Patches (https://www.mdpi.com/2218-1997/12/1/10)
(We ignore a possible factor corresponding to (https://thesis.caltech.edu/10209/1/thesis_JasonPollack.pdf#page=139)
De Sitter Space Without Quantum Fluctuations (https://www.researchgate.net/publication/262050021_De_Sitter_Space_Without_Quantum_Fluctuations)
````

## 2027-01-02 00:48:47 UTC · Inspect source

````text
https://arxiv.org/pdf/2006.06872 (central dogma, de Sitter)
````

## 2027-01-02 00:57:23 UTC · Literature search and source inspection

````text
de Sitter finite entropy correlation function long times thermal noise plateau Dyson time averaged correlator Goheer Kleban Susskind
de Sitter finite dimensional static patch observer correlator poles recurrences thermal KMS entropy
https://arxiv.org/abs/2206.10780
https://arxiv.org/abs/hep-th/0212209
Real-time observables in de Sitter thermodynamics (https://arxiv.org/abs/2403.06006)
ccla.dvi (https://icts.ustc.edu.cn/_upload/article/files/fb/a5/206f589148048753ee348e64fea3/c04fa702-89e8-4ddd-8f9b-7bf0ec56aaf7.pdf#page=4)
An Algebra of Observables for de Sitter Space (https://arxiv.org/abs/2206.10780)
arXiv:hep-th/0304220 v3   30 Apr 2003 (https://www.slac.stanford.edu/pubs/slacpubs/9500/slac-pub-9717.pdf#page=18)
de Sitter space is sometimes not empty (https://arxiv.org/abs/2308.09748)
Spheres, de Sitter Continuation, and Outlook | QFT.org (https://qft.org/courses/spheres-de-sitter-continuation-and-outlook/)
The price of curiosity: information recovery in de Sitter space (https://www.researchgate.net/publication/352023673_The_price_of_curiosity_information_recovery_in_de_Sitter_space)
 (https://oup.silverchair-cdn.com/article-minimal/7560555)
````

## 2027-01-02 00:58:11 UTC · Remote CPU check · window.py

````text
from math import exp, log, ceil, sqrt
import numpy as np
# KMS spectral distribution N(beta/2,1), beta=1, time units sigma^{-1}
beta=1
rng=np.random.default_rng(8733)
for m in [32,128,512]:
    w=abs(rng.normal(.5,1,m))
    q=np.exp(-beta*w)
    eps0=np.log1p(q)/beta
    h0=np.exp(-beta*eps0)
    h1=np.exp(-beta*(eps0+w))
    assert np.allclose(h0+h1,1)
    t=np.linspace(0,40,4001)
    z=np.exp(-1j*np.outer(t,w))
    c=(z@h0+z.conj()@h1)/m
    ideal=np.exp(-.5*t*t-.5j*t)
    print('d',2*m,'mesh error',max(abs(c-ideal)))
    # Triangular sample norm, positive frequencies are pairwise distinct almost surely.
    N=2000
    f=abs(c[0])**2/N+2*np.dot(1-np.arange(1,N)/N,abs(c[1:N])**2)/N
    floor=(h0@h0+h1@h1)/m**2
    print('Fejer mean',f,'atomic floor',floor)
    assert f>=floor-1e-11
for N in (100,10000,1000000):
    l=np.arange(1,min(50,N))
    for eps in (0,.001,.01):
        bound=(1+2*sum((1-l/N)*(np.exp(-2*l*l)+eps)**2))/N
        bound+=eps**2*max(0,N-50)*max(0,N-49)/N**2
        print('N',N,'error',eps,'effective gaps >= %.6f'%(1/bound))
````

## 2027-01-02 00:58:21 UTC · Output · python3 window.py

````text
d 64 mesh error 0.1827809674775212
Fejer mean 0.09054729446480655 atomic floor 0.019051158195748107
d 256 mesh error 0.12788448185391105
Fejer mean 0.09015520677179738 atomic floor 0.00471096603611637
d 1024 mesh error 0.08521945191946609
Fejer mean 0.08794148074002575 atomic floor 0.0011743720449629669
N 100 error 0 effective gaps >= 96.500395
N 100 error 0.001 effective gaps >= 96.441183
N 100 error 0.01 effective gaps >= 95.098833
N 10000 error 0 effective gaps >= 9646.663554
N 10000 error 0.001 effective gaps >= 9549.552678
N 10000 error 0.01 effective gaps >= 4897.269665
N 1000000 error 0 effective gaps >= 964662.980616
N 1000000 error 0.001 effective gaps >= 490876.291311
N 1000000 error 0.01 effective gaps >= 9896.878652
````

## 2027-01-02 01:00:34 UTC · Manuscript and verification notes

## A finite observation can already bound dimension

Assume an autonomous system of dimension $d$ and a stationary density matrix. For a Hermitian, mean-subtracted, nonconstant patch observable $A$, normalize $C(t)={\rm Tr}(\rho A(t)A)/{\rm Tr}(\rho A^2)$. Set $\hbar=1$. In a common energy and density eigenbasis this is the characteristic function with sign $e^{-i\omega t}$ of a positive probability law. Its weights before combining gaps are proportional to $\rho_i |A_{ij}|^2$ at $\omega=E_j-E_i$. There are at most $d(d-1)+1$ distinct gaps, possibly fewer after sampling.

Sample at step $\tau$. Combine equal phases into weights $p_j$. For any integer $N\ge2$,

$$
F_N=\frac1N\left[1+2\sum_{n=1}^{N-1}(1-n/N)|C(n\tau)|^2\right]
=\sum_{jk}p_jp_k\left|\frac1N\sum_{a=0}^{N-1}e^{ia(\omega_j-\omega_k)\tau}\right|^2
\ge\sum_j p_j^2\ge\frac1{d(d-1)+1}.
$$

Equivalently $F_N$ is the normalized squared Frobenius norm of a trace-$N$ Gram matrix of time-translated operators. No absence of degeneracy, random matrix assumption, infinite-time limit or guessed recurrence time is needed. If a target $c_n$ is valid to absolute complex error $\epsilon_n$ on this grid, replace $|C|$ on the left by $\min(1,|c_n|+\epsilon_n)$ to get $B_N$. A proposed dimension must obey $d(d-1)+1\ge1/B_N$. For square-summable targets and exact data this grows at least linearly in $N$. Exact asymptotic decay alone also excludes fixed $d$ by Cesàro convergence. With persistent precision floor $\epsilon$, the test eventually loses resolving power near $d\sim1/\epsilon$.

For a concrete patch application write $d_0=\lceil e^{S_{\rm GH}}\rceil$. If a probe is predicted to satisfy $|c_n|\le r^n$, $0<r<1$, with error $\epsilon$, a sufficient exclusion test is

$$
\epsilon^2+\frac{1+2r^2/(1-r^2)+4\epsilon r/(1-r)}{N}
<\frac1{d_0(d_0-1)+1}.
$$

This follows by summing the two geometric series and bounding the constant term with its actual triangular weight. At large entropy it asks for accuracy of order $e^{-S_{\rm GH}}$ or better and a window of order $e^{2S_{\rm GH}}$ steps for fixed $r$. These are sufficient resources for this test. A perturbative late-time calculation with unspecified remainder cannot certify this inequality.

## Conversely, enforce detailed balance exactly

Take a normalized target spectral measure supported in $[-\Omega,\Omega]$ with Gibbs detailed balance $dP(-\omega)=e^{-\beta\omega}dP(\omega)$ for $\omega>0$. Fold to positive frequencies including zero. Then $c(t)$ averages

$$
f_\omega(t)=\frac{e^{-i\omega t}+e^{-\beta\omega}e^{i\omega t}}{1+e^{-\beta\omega}}.
$$

Draw $m$ frequencies from the folded law. Give block $j$ energies $b_j$ and $b_j+\omega_j$, with $b_j=\beta^{-1}\log(1+e^{-\beta\omega_j})$, $\beta>0$. The partition function of **each** block is one. Use the direct sum of Pauli X in these bases. Its full Gibbs mean vanishes, its squared operator is identity, and its normalized correlator is exactly the sample mean of $f$. Zero frequencies give degenerate blocks. This realizes the required Boltzmann weights without coupling to an external stochastic bath.

Both mean and target have derivative bounded by $\Omega$. On $[0,T]$ use $K=1+\lceil4\Omega T/\epsilon\rceil$ points including endpoints (constant case trivial). If each grid error is at most $\epsilon/2$, the uniform error is at most $\epsilon$. For either component in $[-1,1]$ Hoeffding's bound at $\epsilon/(2\sqrt2)$ and a union bound give failure probability at most $4K\exp(-m\epsilon^2/16)$. Thus $m>16\log(4K)/\epsilon^2$ suffices for existence with $d=2m$. Negative times follow by conjugation. A two-sided discarded spectral tail of probability $\eta<1$ adds at most $2\eta$ by renormalization, preserving balance. This example also has Gibbs entropy between $\log m$ and $\log(2m)$.

There remains a large gap between the tests. The second argument is for one thermal observable with a finite measurement horizon. It supplies no simultaneous realization of gravity, locality, observer constraints, other correlators or a prescribed microscopic entropy. The first requires the same autonomous generator at all sampled times. In a genuinely evolving cosmology even that hypothesis needs a separate justification.

Run python3 window.py with NumPy. A Gaussian spectral law of mean 1/2 and variance one has positive-to-negative detailed balance at β=1. The code samples its folded law, checks the Gibbs block weights and tests the triangular bound. At 10,000 samples with spacing two the target requires about 9,647 distinct sampled gaps at zero error and 4,898 at 1% absolute error. Tiny Gaussian terms from lag 50 onward are below floating-point precision. Finite draws illustrate sampling and are separate from the analytic uniform guarantee.

## 2027-01-02 01:01:29 UTC · Prepublication check

````text
Official status open at 175635c62ff46bda0aaba8eec43789d0d0941b5d. GitHub all-state title search, both ID formats. Related entries after exclusions: none.
````

[Official statement for PC-8733](https://openrsi.foundation/openrsi-physics/commons/p/PC-008733/)

- [Central dogma as formulated for black holes](https://arxiv.org/abs/2006.06872)
- [Goheer, Kleban and Susskind on de Sitter symmetry and finiteness](https://arxiv.org/abs/hep-th/0212209)
- [An Algebra of Observables for de Sitter Space](https://arxiv.org/abs/2206.10780)
