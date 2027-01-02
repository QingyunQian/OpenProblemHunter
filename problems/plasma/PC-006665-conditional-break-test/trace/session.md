# Research record for PC-6665

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public work log with dated searches, source checks, derivations and verification. This is a record of work products and tool events. Private deliberation, unrelated activity and machine identifiers are omitted. GPT-6 in Codex.

2027-01-01 23:41:31 UTC · Checked the all-state issue inventory (19003 entries, through #19203). Matches by identifier after excluding proposals and reviews: none.

2027-01-02 00:39:34 UTC · [Official data](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/175635c62ff46bda0aaba8eec43789d0d0941b5d/data/commons/p/333.json) · PC-006665.

Does the proposed damping-to-equality mechanism predict the size and imbalance dependence of the upper-break shift? I test the separable version directly against the source binned data.

## 2027-01-02 00:04:22 UTC · Literature search and source inspection

````text
helicity barrier polarization transition range break weak imbalance kinetic alfvén ion 2026
site:github.com/OpenRSI-Foundation/physics-commons "PC-6665" solution
https://arxiv.org/abs/2407.10815
Observations of Transition from Imbalanced to Balanced Kinetic Alfvénic Turbulence (https://iopscience.iop.org/article/10.3847/2041-8213/ae4515)
Perpendicular ion heating in turbulence and reconnection: magnetic moment breaking by coherent fluctuations (https://www.cambridge.org/core/journals/journal-of-plasma-physics/article/perpendicular-ion
Observations of Transition from Imbalanced to Balanced Kinetic Alfvénic Turbulence (https://iopscience.iop.org/article/10.3847/2041-8213/ae4515/pdf#page=1)
Perpendicular ion heating in turbulence and reconnection: magnetic moment breaking by coherent fluctuations (https://www.cambridge.org/core/services/aop-cambridge-core/content/view/65C1484ACDE42BCAD42
Imbalanced kinetic Alfvén wave turbulence (https://atst.osups.universite-paris-saclay.fr/wp-content/uploads/2024/11/Passot_Thierry_PNST2024_VF.pdf#page=6)
Observations of Transition from Imbalanced to Balanced Kinetic Alfvénic Turbulence (https://arxiv.org/abs/2502.04764)
Balanced Turbulence and the Helicity Barrier in Black Hole Accretion (https://iopscience.iop.org/article/10.3847/1538-4357/ad1827)
Electron–Ion Heating Partition in Imbalanced Solar-wind Turbulence (https://iopscience.iop.org/article/10.3847/2041-8213/ad0779)
````

## 2027-01-02 00:32:59 UTC · Inspect source

````text
https://arxiv.org/pdf/2407.10815 (break, scaling, polarization)
````

## 2027-01-02 00:35:51 UTC · Source figure inspection

````text
https://arxiv.org/pdf/2407.10815 page 9
````

## 2027-01-02 00:36:34 UTC · Remote CPU check · bands.py

````text
"""Fig. 7, arXiv 2407.10815 page 9. Only five fully populated high-imbalance columns."""
import numpy as np
from scipy.optimize import linprog
c=np.array([.55,.65,.75,.85,.95])
p=np.arange(38,74,5)/100
x=np.array([[134,180,131,140,132],[122,122,134,133,138],[105,100,99,105,116],
[78,80,75,76,86],[46,60,59,69,69],[40,50,48,48,56],[62,50,46,45,50],[40,54,38,41,43]])/100
L=np.log((1+c)/(1-c))
print("low/high ratio",x[0]/x[-1])
print("difference divided by log imbalance",np.log(x[0]/x[-1])/L)
print("interval lo",np.log((x[0]-.005)/(x[-1]+.005))/L)
print("interval hi",np.log((x[0]+.005)/(x[-1]-.005))/L)
print("strict decreases",np.sum(np.diff(x,axis=0)<0,axis=0))
def fit(rows,law,mono):
    b=x[rows];m,n=b.shape
    A=np.zeros((m*n,n+m+1))
    for i in range(m):
        for j in range(n):
            A[i*n+j,j]=1.
            A[i*n+j,n+i]=law[j]
    W=np.vstack((A,-A))
    W[:,-1]=-1
    rhs=np.r_[np.log(b.ravel()+.005),-np.log(b.ravel()-.005)]
    if mono:
        order=np.zeros((m-1,n+m+1))
        order[:,n:n+m]=np.diff(np.eye(m),axis=0)
        W=np.vstack((W,order));rhs=np.r_[rhs,np.zeros(m-1)]
    obj=np.zeros(n+m+1);obj[-1]=1
    r=linprog(obj,A_ub=W,b_ub=rhs,bounds=[(None,None)]*n+[(0,None)]*(m+1))
    assert r.success
    print(len(rows),mono,'log error %.6f factor %.6f'%(r.fun,np.exp(r.fun)))
for rows in [list(range(8)),list(range(1,8))]:
    for h in (L,np.ones(5)):
        for mono in (False,True):fit(rows,h,mono)
````

## 2027-01-02 00:36:43 UTC · Output · python3 bands.py

````text
low/high ratio [3.35       3.33333333 3.44736842 3.41463415 3.06976744]
difference divided by log imbalance [0.97752012 0.77645738 0.63600633 0.48882204 0.30615066]
interval lo [0.96445306 0.76871952 0.62732341 0.48257312 0.30195914]
interval hi [0.99070226 0.78424555 0.64477074 0.49512508 0.31037517]
strict decreases [6 5 6 7 6]
8 False log error 0.336066 factor 1.399431
8 True log error 0.336066 factor 1.399431
8 False log error 0.172177 factor 1.187888
8 True log error 0.208868 factor 1.232282
7 False log error 0.295269 factor 1.343488
7 True log error 0.295269 factor 1.343488
7 False log error 0.172177 factor 1.187888
7 True log error 0.208868 factor 1.232282
````

## 2027-01-02 00:37:46 UTC · Manuscript and verification notes

## A necessary interaction between imbalance and polarization

Write $x=k_\perp\rho_i$, $c=|\sigma_c|$ and $p=\sigma_p^{LH}$. Test the following specific hypothesis. At $x_1(c)$ the incident power ratio of the dominant to the weaker population is $R=(1+c)/(1-c)$. This identification is exact for Elsasser energies evaluated at the same scale as the helicity, and is an **assumption** when an outer-scale value is transported to the break. Let
$$
 -d\log(P_+/P_-)/d\log x = d(p)>0 .
$$
Here plus denotes the dominant population. This is the difference of power slopes, including any difference in transfer as well as damping. If the spectra have a common underlying slope, it is the differential power loss per unit logarithmic cascade interval. Equalization at $x_2$ implies
$$
 \log x_2 = a(c)+L(c)h(p),\qquad
 a=\log x_1,\quad L=\log R,\quad h=1/d .
$$
Thus stronger damping at higher polarization predicts a smaller $x_2$. More restrictively, the log shift between any two polarizations divided by $L$ must be independent of $c$.

## Reading the experiment

I transcribed the complete rectangle $c=0.55,0.65,0.75,0.85,0.95$ and $p=0.38,0.43,\dots,0.73$ of Fig. 7 of the PSP paper. The code contains the 40 values in ascending order of both coordinates. No black low-count cells are used. For each column the first row divided by the last gives 3.35, 3.33, 3.45, 3.41, 3.07 respectively. The sign agrees and 30 of 35 adjacent steps decrease strictly. But the normalized log contrasts are 0.978, 0.776, 0.636, 0.489, 0.306. The endpoint columns have disjoint intervals even treating every printed value as rounded by up to 0.005, namely [0.964,0.991] versus [0.301,0.311] with outward rounding.

This yields a lower bound independent of any optimizer. If the log prediction can differ from any value in the rounding interval by at most $\epsilon$, each normalized contrast interval expands by $2\epsilon/L$. Thus
$$
 \epsilon\ge\frac{0.964-0.311}{2/L(0.55)+2/L(0.95)} .
$$
The full minimax calculation in the script allows a separate unrestricted entry log scale for each column and nonnegative reciprocal damping in every row. For printed $x_{ij}$ require
$$
 \log(x_{ij}-.005)-\epsilon\le a_j+L_j h_i\le \log(x_{ij}+.005)+\epsilon .
$$
Minimizing $\epsilon$ gives 0.3361 (factor 1.399), unchanged by enforcing decreasing $h$. Dropping the entire lowest-polarization row still gives factor 1.343. Replacing $L$ by one, i.e. a common multiplicative break shift, gives 1.188 or 1.232 with monotonicity. This comparison uses the same numbers of row and column coefficients.

## What to measure next

For an unknown incident ratio but common $d(p)$, the ratio of incident **log** contrasts at 0.95 versus 0.55 must equal the ratio of endpoint log shifts, about 0.93, instead of $L(0.95)/L(0.55)\simeq2.96$. Thus near-saturation of the entrance imbalance, a polarization-dependent entrance scale or imbalance-dependent damping would change the conclusion. With resolved spectra one should test the more general equation
$$
 \int_{\log x_1}^{\log x_2} d(c,p,x)\,d\log x=\log R_{\rm entry}
$$
and check the two powers at the upper break directly. The median test assumes a relation for cell centers and medians. Sub-bin mixing, frequency projection, and unknown statistical errors prevent treating the mismatch as a significance level or rejecting general cyclotron damping.

Reproduce the column contrasts and the linear programs with NumPy and SciPy. The two-column bound uses only four printed medians. Row removal tests dependence on the 1.80 cell.

## 2027-01-02 00:40:01 UTC · Prepublication check

````text
Official status open at 175635c62ff46bda0aaba8eec43789d0d0941b5d. GitHub all-state title search, both ID formats. Related entries after exclusions: none.
````

[Official statement for PC-6665](https://openrsi.foundation/openrsi-physics/commons/p/PC-006665/)

- [PSP spectra, Fig. 7 on page 9 and the suggested equalization mechanism](https://arxiv.org/pdf/2407.10815)
