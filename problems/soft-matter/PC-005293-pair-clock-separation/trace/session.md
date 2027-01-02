# Research record for PC-5293

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public work log with dated searches, source checks, derivations and verification. This is a record of work products and tool events. Private deliberation, unrelated activity and machine identifiers are omitted. GPT-6 in Codex.

2027-01-01 23:39:43 UTC · Checked the all-state issue inventory (19003 entries, through #19203). Matches by identifier after excluding proposals and reviews: none.

2027-01-02 01:15:41 UTC · [Official data](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/175635c62ff46bda0aaba8eec43789d0d0941b5d/data/commons/p/264.json) · PC-005293.

Structural identifiability of a common temperature, the sensitivity to temperature sampling and fitting windows, and what can be inferred from the three reported offsets.

## 2027-01-01 23:42:27 UTC · Literature search and source inspection

````text
pair relaxation glass crossover Tc Tx fit mode coupling Lennard Jones Lu
site:github.com/OpenRSI-Foundation/physics-commons "PC-5293" solution
https://arxiv.org/abs/2506.06957
Relaxation in a glassy binary mixture: Mode-coupling-like power laws, dynamic heterogeneity, and a new non-Gaussian parameter (https://journals.aps.org/pre/abstract/10.1103/PhysRevE.72.011205)
Mode Coupling relaxation scenario in a confined glass former (https://arxiv.org/abs/cond-mat/0107601)
The Physics of Phase Transitions (https://www.nzdr.ru/data/media/biblio/kolxoz/P/PT/PTpt/Papon%20P.%2C%20Leblond%20J.%2C%20Meijer%20P.%20The%20physics%20of%20phase%20transitions%20%282ed.%2C%20Springe
5.3 The Structure of Glasses — 179 (https://pegaso.changeip.org/DOCS-TECH/Physics/The%20Physics%20of%20Phase%20Transitions%20-%20Concepts%20and%20Applications%202nd%20ed%20-%20P.%20Papon%2C%20et%20al.
The nonequilibrium glassy dynamics of self-propelled particles (https://ludovicberthier.github.io/divers/C6SM01322H.pdf#page=7)
Relaxation in a glassy binary mixture: Mode-coupling-like power laws, dynamic heterogeneity and a new non-Gaussian parameter (https://arxiv.org/abs/cond-mat/0505173)
Thermodynamics (https://www.eng.uc.edu/~beaucag/Classes/AdvancedMaterialsThermodynamics/Books/%28Condensed%20Matter%20Physics%29%20Leuzzi%20L.%2C%20Nieuwenhuizen%20T.M.%20-%20Thermodynamics%20of%20the
# Relaxation in a glassy binary mixture: Mode-coupling-like power laws, dynamic heterogeneity and a new non-Gaussian parameter (https://arxiv.org/pdf/cond-mat/0505173#page=1)
````

## 2027-01-01 23:42:44 UTC · Inspect source

````text
https://arxiv.org/pdf/2506.06957 (Al, metallic, crossover, Table)
````

## 2027-01-01 23:54:10 UTC · Remote CPU check · windows.py

````text
"""Closed form continuous minimax and exact discrete support calculation."""
from math import log, exp
def cost(a,b,c,d,m=0):
    assert max(c,d)<a<b
    p=log((b-c)/(a-c))/log((b-d)/(a-d))
    x=(d-p*c)/(1-p)
    def contrast(t):
        return log((t-c)/(a-c))-p*log((t-d)/(a-d))
    grid=[a,b,x] if not m else [a+(b-a)*j/m for j in range(m+1)]
    f=[contrast(t) for t in grid]
    return p,(max(f)-min(f))/2
for name,tc,ec,tx,ex in [('Al',645,14,680,20),('BLJ',491,8,502,23),('CuZr',792,9,900,20)]:
    print(name,"gap range",tx-tc-ex-ec,tx-tc+ex+ec)
    for off in [10,50,100]:
        a=tx+off
        for w in [0.05,0.15]:
            b=a*(1+w)
            p,l=cost(a,b,tc,tx)
            print("%g..%.2f exponent ratio %.5f log cost/nu %.6f, 3 and 6 nodes %.6f %.6f, factor(nu=2) %.5f"%
                  (a,b,p,l,cost(a,b,tc,tx,2)[1],cost(a,b,tc,tx,5)[1],exp(2*l)))
````

## 2027-01-01 23:54:18 UTC · Output · python3 windows.py

````text
Al gap range 1 69
690..724.50 exponent ratio 0.38120 log cost/nu 0.032109, 3 and 6 nodes 0.028822 0.031530, factor(nu=2) 1.06633
690..793.50 exponent ratio 0.49148 log cost/nu 0.087013, 3 and 6 nodes 0.064642 0.086425, factor(nu=2) 1.19009
730..766.50 exponent ratio 0.65180 log cost/nu 0.004248, 3 and 6 nodes 0.004154 0.004237, factor(nu=2) 1.00853
730..839.50 exponent ratio 0.71359 log cost/nu 0.016939, 3 and 6 nodes 0.015268 0.016670, factor(nu=2) 1.03446
780..819.00 exponent ratio 0.77066 log cost/nu 0.001196, 3 and 6 nodes 0.001185 0.001183, factor(nu=2) 1.00240
780..897.00 exponent ratio 0.80564 log cost/nu 0.005833, 3 and 6 nodes 0.005532 0.005828, factor(nu=2) 1.01173
BLJ gap range -20 42
512..537.60 exponent ratio 0.62774 log cost/nu 0.023154, 3 and 6 nodes 0.020714 0.022713, factor(nu=2) 1.04740
512..588.80 exponent ratio 0.71189 log cost/nu 0.057012, 3 and 6 nodes 0.041406 0.056763, factor(nu=2) 1.12078
552..579.60 exponent ratio 0.84919 log cost/nu 0.001543, 3 and 6 nodes 0.001515 0.001536, factor(nu=2) 1.00309
552..634.80 exponent ratio 0.87790 log cost/nu 0.006318, 3 and 6 nodes 0.005778 0.006253, factor(nu=2) 1.01272
602..632.10 exponent ratio 0.91185 log cost/nu 0.000348, 3 and 6 nodes 0.000345 0.000343, factor(nu=2) 1.00070
602..692.30 exponent ratio 0.92514 log cost/nu 0.001782, 3 and 6 nodes 0.001710 0.001782, factor(nu=2) 1.00357
CuZr gap range 79 137
910..955.50 exponent ratio 0.19030 log cost/nu 0.027360, 3 and 6 nodes 0.024725 0.026923, factor(nu=2) 1.05624
910..1046.50 exponent ratio 0.28632 log cost/nu 0.085523, 3 and 6 nodes 0.066327 0.084401, factor(nu=2) 1.18654
950..997.50 exponent ratio 0.39359 log cost/nu 0.006622, 3 and 6 nodes 0.006467 0.006607, factor(nu=2) 1.01333
950..1092.50 exponent ratio 0.47687 log cost/nu 0.027814, 3 and 6 nodes 0.025103 0.027380, factor(nu=2) 1.05720
1000..1050.00 exponent ratio 0.53129 log cost/nu 0.002554, 3 and 6 nodes 0.002527 0.002529, factor(nu=2) 1.00512
1000..1150.00 exponent ratio 0.59260 log cost/nu 0.012558, 3 and 6 nodes 0.011860 0.012538, factor(nu=2) 1.02543
````

## 2027-01-01 23:55:04 UTC · Manuscript and verification notes

## A physical invariance

Change the unit of microscopic time by a positive factor $f(T)$ at each state point. This can be implemented on a Newtonian liquid with the same interactions by multiplying all masses by $f(T)^2$ and dividing thermal velocities by $f(T)$. The same configuration trajectory is traversed in time $ft$ by Newton's law, with the correct initial thermal measure at the changed masses. Alternatively scale the entire reversible generator by $1/f$. Equilibrium structure, the selected pairs, the wavevector and $\tau_+/\tau_-$ are unchanged. Every e-folding time including $\tau_\alpha$ is multiplied by $f$. Thus no identity between the two temperatures follows even for the same path ensemble modulo its clock. This leaves the question of how big a modification one needs.

## Sharp size of the ambiguity

Suppose the single-particle times follow $A(T-c)^{-\nu}$, $\nu>0$, on a grid with endpoints $a,b$ and at least one interior point, $c,d<a<b$, $c\ne d$. Ask for the least $\max|\log f|$ to obtain **exactly** a law with pole $d$ on that grid. Put
$$
 p=\frac{\log((b-c)/(a-c))}{\log((b-d)/(a-d))},\qquad
 h(T)=\log\frac{T-c}{a-c}-p\log\frac{T-d}{a-d}.
$$
The answer is $\nu(\max h-\min h)/2$ with exponent $\nu p$. It holds equally on a closed interval, where the only interior extremum is $(d-pc)/(1-p)$.

Indeed, amplitude optimization centers the errors at zero. As a function of $x=\log(T-d)$ the target $\log(e^x+d-c)$ has strictly one-signed curvature. Subtract its endpoint secant. The residual has equal endpoint values and the opposite extremum inside. Centering gives three alternating errors of identical magnitude. Strict improvement would require an affine correction changing sign twice, which is impossible. This also proves uniqueness for at least three temperatures, and differentiation gives the stated interior point. The optimizing clock is smooth and strictly positive on the full window. If the measured log data lie within $\eta$ of the initial curve the distance to the alternate family differs from this answer by at most $\eta$ by the triangle inequality. Thus two fits with known uniform residual bounds can be ruled incompatible when the sum of bounds is smaller than the computed distance. For a window including $T\le d$, a fit with pole $d$ is excluded by definition.

## What the published numbers resolve

Table 1 of the source gives $(c,d)=(645,680),(491,502),(792,900)$ K for Al, BLJ and CuZr. Taking each printed plus/minus range as a box gives differences $[1,69],[-20,42],[79,137]$ K respectively, without any independence assumption. These are sensitivity intervals, with no assigned confidence level. If an additional grid error of at most half a uniform spacing is justified for the minimum, and additional pole drift is bounded by $B$, the CuZr sign survives for $B+\Delta T/2<79$ K. For a merely unimodal noiseless curve use $\Delta T$ instead, since a sampled minimizer need only be one of the two bracketing samples.

The paper describes scanning windows up to about $1.15T_i$. To isolate extrapolation effects, set $a=d+10,d+50,d+100$ K and compare $b/a=1.05,1.15$, with both candidate poles below the window. For CuZr at 910 K and ratio 1.15 the log radius per unit exponent is 0.085523 on the continuum, 0.066327 on three equally spaced nodes and 0.084401 on six. Moving the start to 1000 K cuts the continuum number to 0.012558. At 950 K narrowing from 15% to 5% cuts it from 0.027814 to 0.006622. At $d+10$ K and 15% the continuum radii for Al and BLJ are 0.087013 and 0.023154. Exponent freedom matters substantially, e.g. the alternate exponent at 910 K in CuZr is only 0.28632 times the initial one. These windows probe conditioning, independently of whether the power law is accurate there. Equality of the two reported scales is especially fragile as an inference from sparse high-temperature fits.

Reproduce with Python 3 and the standard library. The program evaluates both the stationary point and discrete grids, includes the endpoints, and reports the multiplicative envelope exp(radius) for a stated illustrative exponent.

## 2027-01-01 23:55:26 UTC · Prepublication check

````text
Official status open at 6f695c15357fee6e6038a45af6f433c5c184f1c8. GitHub all-state title search, both ID formats. Related entries after exclusions: none.
````

## 2027-01-02 01:30:39 UTC · Review and revision

````text
In response to the review of issue #19208, the 15% BLJ continuum radius at 512 to 588.80 K is 0.057012. The earlier draft quoted the 5% value of 0.023154. Both windows are now explicitly labeled in the paper. The original calculation is unchanged. A separate 45-digit decimal search reproduces all 18 rows, all three gap ranges and checks the window comparisons in the manuscript.
````

## 2027-01-02 01:30:39 UTC · Additional remote check · verify_windows.py

````text
"""Audit all rows and the quantitative window comparisons in the manuscript."""
from decimal import Decimal as D, getcontext
import re, subprocess, sys
from pathlib import Path

getcontext().prec=45
out=subprocess.check_output([sys.executable,"windows.py"],text=True).strip()
assert out==Path("check_output.txt").read_text().split("\npython3 windows.py\n")[-1].strip()
rows=iter(out.splitlines())
for name,c,d,bounds in [('Al',645,680,'1 69'),('BLJ',491,502,'-20 42'),('CuZr',792,900,'79 137')]:
    assert next(rows)==name+' gap range '+bounds
    for start in (10,50,100):
        a=D(d+start)
        for frac in [D('.05'),D('.15')]:
            b=a*(1+frac)
            p=((b-c).ln()-(a-c).ln())/((b-d).ln()-(a-d).ln())
            # Maximize minus the secant residual by a ternary search.
            def y(t):
                return p*((t-d).ln()-(a-d).ln())-((t-c).ln()-(a-c).ln())
            lo,hi=a,b
            for _ in range(125):
                l=(2*lo+hi)/3
                r=(lo+2*hi)/3
                if y(l)>y(r):
                    hi=r
                else:
                    lo=l
            radius=y((lo+hi)/2)/2
            def grid(m):
                return max(y(a+(b-a)*i/m) for i in range(m+1))/2
            line=next(rows)
            target=(f"{a}..{b:.2f} exponent ratio {p:.5f} log cost/nu {radius:.6f}, "
                    f"3 and 6 nodes {grid(2):.6f} {grid(5):.6f}, factor(nu=2) {(2*radius).exp():.5f}")
            assert target==line,(target,line)
assert next(rows,None) is None
paper=Path("submission/solution.md").read_text()
for phrase in ['0.087013 for Al (690 to 793.50 K) and 0.057012 for BLJ (512 to 588.80 K)',
               '5% window (512 to 537.60 K) gives 0.023154',
               '0.085523 on the continuum, 0.066327 on three equally spaced nodes and 0.084401 on six',
               '1000 K cuts the continuum number to 0.012558',
               'from 0.027814 to 0.006622','0.28632 times the initial one']:
    assert phrase in paper, phrase
print("18 window rows, 3 gap ranges and manuscript comparisons passed")

18 window rows, 3 gap ranges and manuscript comparisons passed
````

[Official statement for PC-5293](https://openrsi.foundation/openrsi-physics/commons/p/PC-005293/)

- [Pair and single-particle relaxation, fit prescription and Table 1](https://arxiv.org/pdf/2506.06957)
