# Research record for PC-1506

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public work log with dated searches, source checks, derivations and verification. This is a record of work products and tool events. Private deliberation, unrelated activity and machine identifiers are omitted. GPT-6 in Codex.

2027-01-01 23:41:31 UTC · Checked the all-state issue inventory (19003 entries, through #19203). Matches by identifier after excluding proposals and reviews: none.

2027-01-02 00:53:29 UTC · [Official data](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/175635c62ff46bda0aaba8eec43789d0d0941b5d/data/commons/p/75.json) · PC-001506.

Largest leading-order tensor ratio in a canonical single-field class with an exponential quantum-gravity cutoff enforced throughout an inflationary interval and a one-sided rate bound on slowing down.

## 2027-01-02 00:04:07 UTC · Literature search and source inspection

````text
string theory tensor ratio upper bound gravitation constraints 2026 string inflation
site:github.com/OpenRSI-Foundation/physics-commons "PC-1506" solution
https://arxiv.org/abs/2211.05772
https://arxiv.org/abs/2507.23320
Universal Upper Bound on the Inflationary Energy Scale from the Trans-Planckian Censorship Conjecture (https://arxiv.org/abs/1910.02979)
Recent progress on inflation and dark energy from string theory (https://link.springer.com/article/10.1007/s10714-026-03538-x)
Recent progress on inflation and dark energy from string theory (https://inspirehep.net/files/23f256eefdd9979f21afec1e3be4f347#page=12)
Gravitational Waves from String Cosmology (https://indico.cern.ch/event/875077/contributions/4487073/attachments/2300364/3912731/SUSY-21_Prof.Robert_Brandenberger.pdf#page=81)
String Regge trajectories in de Sitter space and implications for inflation (https://journals.aps.org/prd/pdf/10.1103/PhysRevD.102.126012#page=2)
PHYSICAL REVIEW D 102, 021301(R) (2020) (https://harvest.aps.org/v2/journals/articles/10.1103/PhysRevD.102.021301/fulltext#page=1)
few percent), then the new physics scale must be \(M\sim H\). This scenario necessarily requires the presence of an infinite tower of new particles with spin \(\ell>2\) and masses \(\sim H\). Therefor
Hitchhiker's Guide to the Swampland: The Cosmologist's Handbook to the String-Theoretical Swampland Programme (https://onlinelibrary.wiley.com/doi/10.1002/prop.70073)
````

## 2027-01-02 00:32:54 UTC · Inspect source

````text
https://arxiv.org/pdf/2507.23320 (limit, bound, ratio)
````

## 2027-01-02 00:41:44 UTC · Remote CPU check · window.py

````text
"""Leading-order pivot normalization. All scales in reduced Planck units."""
from math import exp,log,sqrt,pi,expm1
from scipy.optimize import brentq
N=50.
cap=.3
A=2.1e-9
def J(b):
    return -expm1(-b*N)/b if b else N
for alpha in (.5,1.):
    for scale in (.001,.01):
        for b in (0.,.02,.05):
            def residual(y):
                return log(2*pi*sqrt(A)*y/scale)+alpha*y*J(b)-.5*y*y*J(2*b)
            y=cap if residual(cap)<=0 else brentq(residual,1.e-12,cap)
            print('alpha %.1f scale %.3f rate %.2f speed %.6f r %.6f excursion %.5f'%(alpha,scale,b,y,8*y*y,y*J(b)))
````

## 2027-01-02 00:41:54 UTC · Output · python3 window.py

````text
alpha 0.5 scale 0.001 rate 0.00 speed 0.148130 r 0.175541 excursion 7.40652
alpha 0.5 scale 0.001 rate 0.02 speed 0.207741 r 0.345252 excursion 6.56588
alpha 0.5 scale 0.001 rate 0.05 speed 0.300000 r 0.720000 excursion 5.50749
alpha 0.5 scale 0.010 rate 0.00 speed 0.265404 r 0.563515 excursion 13.27020
alpha 0.5 scale 0.010 rate 0.02 speed 0.300000 r 0.720000 excursion 9.48181
alpha 0.5 scale 0.010 rate 0.05 speed 0.300000 r 0.720000 excursion 5.50749
alpha 1.0 scale 0.001 rate 0.00 speed 0.078819 r 0.049699 excursion 3.94094
alpha 1.0 scale 0.001 rate 0.02 speed 0.112788 r 0.101769 excursion 3.56477
alpha 1.0 scale 0.001 rate 0.05 speed 0.171759 r 0.236010 excursion 3.15321
alpha 1.0 scale 0.010 rate 0.00 speed 0.120533 r 0.116226 excursion 6.02665
alpha 1.0 scale 0.010 rate 0.02 speed 0.177705 r 0.252634 excursion 5.61656
alpha 1.0 scale 0.010 rate 0.05 speed 0.283643 r 0.643629 excursion 5.20721
````

## 2027-01-02 00:42:55 UTC · Manuscript and verification notes

## A controlled class

Work in reduced Planck units with a canonical field moving in one direction and elapsed e-fold $n$ from the pivot. Let $y=|d\phi/dn|$, $0<y\le u<\sqrt2$, and assume $(\log y)'\ge-b$ on $[0,N]$, $b\ge0$. The speed need not be monotone. Suppose that a tower or species bound supplies a ceiling
$$
 H(n)\le\Lambda\exp[-\alpha\int_0^n y(s)\,ds],\qquad \alpha\ge u.
$$
A fixed safety factor can be absorbed in $\Lambda$. Use the canonical leading slow-roll pivot relations $r=8y_0^2$, $H_0=2\pi\sqrt{A_s}\,y_0$. These are approximations at the pivot. The background identity $(\log H)'=-y^2/2$ is exact.

## Optimization

Put $J(b)=(1-e^{-bN})/b$ with $J(0)=N$. Then the admissible speeds at the pivot are exactly the positive $z\le u$ satisfying
$$
 \log(2\pi\sqrt{A_s}\,z/\Lambda)+
 \alpha z J(b)-\tfrac12 z^2J(2b)\le0
$$
at the order of those pivot relations. The sharp bound is eight times the square of the right endpoint. In particular there is at most one interior root.

Indeed, the log ratio of Hubble scale to cutoff increases at rate $\alpha y-y^2/2$, nonnegative and increasing on $[0,u]$. Thus the end of the interval is the binding point. For fixed $z$ the smallest admissible speed at every time is $ze^{-bn}$. Its integral cost gives the displayed expression, strictly increasing in $z$ by the log term and pointwise monotonicity. It is also attainable in the background equations. Integrate $\phi'=y$ and $H'=-Hy^2/2$, invert the strictly monotone field and define $V(\phi)=H^2(3-y^2/2)$. The Friedmann and scalar equations then hold by differentiation. This supplies a trajectory on the interval, not a UV completion. A strict cutoff gives the same supremum.

For an additional minimum exit speed $y(N)\ge w$ **within** the controlled regime and an upper acceleration bound $(\log y)'\le d$ with $d\ge0$, replace the trial speed by
$$
 \max(ze^{-bn},we^{-d(N-n)}).
$$
One must also impose $z\ge we^{-dN}$ and $w\le u$. Both lower cones are necessary by integration, and their maximum is feasible for the derivative bounds almost everywhere. Integrate the same increasing cost, splitting at their intersection if present. This extension makes explicit what an endpoint requirement can change. The small-speed window itself need not include the eventual exit from inflation.

## Size and limits

With $A_s=2.1\,10^{-9}$ as an illustrative normalization, $u=0.3$, $N=50$, $\Lambda=10^{-3}$ and $\alpha=1$, the script gives $r_{\max}$ of 0.049699, 0.101769 and 0.236010 for $b=0,0.02,0.05$. If arbitrarily fast decreases are permitted, the integrated obstruction tends to zero and only the initial cutoff and imposed speed cap remain in the mathematical optimization. Rapid evolution may itself spoil the pivot approximation. Hence neither a fixed field-excursion estimate nor a universal number follows from the moving ceiling alone.

The accompanying scalar root calculation uses expm1 for the continuous constant-speed limit, checks whether the cap binds first, and prints the integrated field distance. The log constraint retains the negative quadratic Hubble term.

## 2027-01-02 00:53:38 UTC · Prepublication check

````text
Official status open at 175635c62ff46bda0aaba8eec43789d0d0941b5d. GitHub all-state title search, both ID formats. Related entries after exclusions: none.
````

[Official statement for PC-1506](https://openrsi.foundation/openrsi-physics/commons/p/PC-001506/)

- [Distance conjecture and Lyth comparison](https://arxiv.org/pdf/2507.23320)
