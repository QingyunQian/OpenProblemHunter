# Research record for PC-3960

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public work log with dated searches, source checks, derivations and verification. This is a record of work products and tool events. Private deliberation, unrelated activity and machine identifiers are omitted. GPT-6 in Codex.

2027-01-01 23:39:43 UTC · Checked the all-state issue inventory (19003 entries, through #19203). Matches by identifier after excluding proposals and reviews: none.

2027-01-02 00:39:34 UTC · [Official data](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/175635c62ff46bda0aaba8eec43789d0d0941b5d/data/commons/p/198.json) · PC-003960.

Isolate the effect on short-time curvature of a triad containing one of the six strong forced modes. Test whether forcing polarization alone can explain different ABC and CBA shell times.

## 2027-01-01 23:42:24 UTC · Literature search and source inspection

````text
helical CBA ABC forcing temporal autocorrelation Alexakis triad decorrelation thermal equilibrium 3d turbulence
site:github.com/OpenRSI-Foundation/physics-commons "PC-3960" solution
https://arxiv.org/abs/1812.06294
https://arxiv.org/abs/2609.28173
MININNI, ALEXAKIS, AND POUQUET  PHYSICAL REVIEW E 74, 016303 (2006) (https://www.lps.ens.fr/~alexakis/PAPERS/PRE_1024.pdf#page=2)
PHYSICAL REVIEW E 74, 016303 2006 (https://www.phys.ens.psl.eu/~alexakis/PAPERS/PRE_1024.pdf#page=2)
PHYSICAL REVIEW FLUIDS 2, 114602 (2017) (https://www.phys.ens.psl.eu/~alexakis/PAPERS/PhysRevFluids.2.114602.pdf#page=13)
This draft was prepared using the LaTeX style ﬁle belonging to the Journal of Fluid Mechanics (https://www.phys.ens.psl.eu/~alexakis/PAPERS/thermal.pdf#page=5)
PHYSICAL REVIEW E 74, 016303 2006 (https://www.phys.ens.psl.eu/~alexakis/PAPERS/PRE_1024.pdf#page=10)
PHYSICAL REVIEW FLUIDS 2, 114602 (2017) (https://www.phys.ens.psl.eu/~alexakis/PAPERS/PhysRevFluids.2.114602.pdf#page=4)
The effect of helicity on the correlation time of large scale turbulent flows (https://arxiv.org/abs/1705.05281)
Large scale flow effects, energy transfer, and self-similarity on turbulence (https://www.researchgate.net/publication/386623114_Large_scale_flow_effects_energy_transfer_and_self-similarity_on_turbule
````

## 2027-01-02 00:32:55 UTC · Inspect source

````text
https://arxiv.org/pdf/1812.06294 (ABC, helical, CBA, triad)
````

## 2027-01-02 00:35:41 UTC · Remote CPU check · sidebands.py

````text
import numpy as np
from itertools import product
eye=np.eye(3)
def shell(m,K):
    data=np.zeros(3)
    count=0
    for k in product(range(-3,4),repeat=3):
        if sum(j*j for j in k)!=m:continue
        count+=1
        n=np.asarray(k)/np.sqrt(m)
        P=eye-n[:,None]*n
        for i in range(3):
            for sign in [-1,1]:
                h=k-sign*K*eye[i]
                C=eye-np.outer(h,h)/(h@h)
                for j,s in enumerate([sign*1j,1]):
                    f=(eye[(i+1)%3]+s*eye[(i+2)%3])/np.sqrt(2)
                    L=P@((n@f)*eye+np.outer(f,n))
                    w=L@C
                    data[j]+=np.linalg.norm(w)**2
                    if j==0:data[2]+=(np.conj(w)*(1j*np.cross(n,w.T)).T).sum().real
    assert abs(data[0]-data[1])<1.e-10
    return data[0]/count,data[2]/data[0]
for m in [1,2,3,5,6,9]:
    for K in (20,80):
        x,y=shell(m,K)
        print(m,K,'trace %.8f signed/total %+.7f'%(x,y))
````

## 2027-01-02 00:35:50 UTC · Output · python3 sidebands.py

````text
1 20 trace 4.00000000 signed/total -0.0498753
1 80 trace 4.00000000 signed/total -0.0124980
2 20 trace 5.99995000 signed/total -0.0000012
2 80 trace 5.99999980 signed/total -0.0000000
3 20 trace 6.65325117 signed/total +0.0168796
3 80 trace 6.66583301 signed/total +0.0043232
5 20 trace 5.28008796 signed/total -0.0301112
5 80 trace 5.28000034 signed/total -0.0076170
6 20 trace 5.98674793 signed/total -0.0005342
6 80 trace 5.99916699 signed/total -0.0000085
9 20 trace 5.87680576 signed/total -0.0061505
9 80 trace 5.89510903 signed/total -0.0013326
````

## 2027-01-02 00:37:05 UTC · Manuscript and verification notes

## A polarization null test at finite separation

For $0<|k|<K=k_f$ no pair of forced modes sums to $k$. Following the sparse-forcing distinction in the source, separate out all interactions containing one coherent forced velocity coefficient $f_e$ at $Ke$, $e$ a signed coordinate axis. Normalize each coefficient to unit norm. For each sideband $v_e=u_{k-Ke}$, apart from $-i|k|$ the acceleration contribution is
$$
 w_e=P_n[(n\cdot f_e)v_e+(n\cdot v_e)f_e],\quad n=k/|k|.
$$
This includes both orders in the convolution. Take the coherent coefficients fixed. Suppose the sidebands have diagonal second moments $C(|k-Ke|)P_{k-Ke}$ and zero cross moments between distinct sidebands (conjugating the second factor). No Gaussianity is needed.

The quadratic form $\mathbb E|w_e|^2$ in the two transverse components of $f_e$ is real symmetric since the projector and all other inputs are real. Sum over a complete cubic shell of $k$. Its invariance under a quarter turn around $e$ makes the real symmetric form scalar. Consequently linear and circular polarization give exactly the same shell sum at every $K$. This remains true with arbitrary radial sideband power and different forced-axis weights if matched between experiments. It need not hold for a selected direction.

## A helical asymmetry survives

For positive curl choose coordinates $e=\hat z$, $n=(s,0,c)$ with $s^2=1-c^2$, $r=|k|/K$, $D^2=1-2rc+r^2$, $f=(1,i,0)/\sqrt2$. A transverse sideband basis is $((1-rc),0,rs)/D$ and $\hat y$. In the output basis $(c,0,-s),\hat y$ their images are
$$
 \frac{s}{\sqrt2 D}(2c-r,i),\qquad \frac{s}{\sqrt2}(0,1).
$$
Therefore total and signed helical power in units of $C(KD)$ are respectively
$$
 T=\frac{s^2}2[1+((2c-r)^2+1)/D^2],\qquad
 J=\frac{s^2(2c-r)}{D^2}.
$$
The sign is the expectation of $i n\times$ on the output. Linear polarization has zero signed contribution. For flat sideband power sum over both orientations of each axis. In the first shell only four $c=0$ terms contribute, yielding $J_{\rm sum}/T_{\rm sum}=-r/(1+r^2)$. In general the first-order signed coefficient per orientation after pairing is $(1-c^2)(4c^2-1)$, with zeroth-order total $(1-c^2)(1+2c^2)$. The body diagonal thus gives $+r/5+O(r^3)$, while the face diagonal cancels to first order. If $C$ has bounded log slope near $K$, the signed fraction is still $O(r)$ as $r\to0$ because opposite axes cancel the leading term.

## What the measured times would require

Write $F$ for the six-mode acceleration sum with its dimensional factor, and $R=\dot u_k-F$ for the rest, including viscosity. At equal shell velocity energy the reported time ratio 1.2 requires the ABC acceleration power to be $1/1.2^2$ of CBA. If the common-sideband null holds, this entire deficit, about 30.6% of CBA power, has to be supplied by differences of $\langle|R|^2+2\operatorname{Re}F^*R\rangle$. At unequal energies multiply the target ratio by the measured ABC/CBA energy ratio. The helical times require their individual energy numerators as well. Compare the measured $F$ against the diagonal prediction before interpreting a short-time anomaly as modified equilibrium.

The NumPy check constructs three-dimensional projected matrices directly for six integer shells and two forcing wavenumbers, sums both signs and checks the trace identity. It uses no helical formula for the signed output.

## 2027-01-02 00:39:57 UTC · Prepublication check

````text
Official status open at 175635c62ff46bda0aaba8eec43789d0d0941b5d. GitHub all-state title search, both ID formats. Related entries after exclusions: none.
````

[Official statement for PC-3960](https://openrsi.foundation/openrsi-physics/commons/p/PC-003960/)

- [Alexakis and Brachet, sparse forcing and interacting triads, section 4.1](https://arxiv.org/pdf/1812.06294)
