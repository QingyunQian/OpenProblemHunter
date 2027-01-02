# Research record for PC-1870

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public work log with dated searches, source checks, derivations and verification. This is a record of work products and tool events. Private deliberation, unrelated activity and machine identifiers are omitted. GPT-6 in Codex.

2027-01-01 23:39:43 UTC · Checked the all-state issue inventory (19003 entries, through #19203). Matches by identifier after excluding proposals and reviews: none.

2027-01-02 00:02:30 UTC · [Official data](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6f695c15357fee6e6038a45af6f433c5c184f1c8/data/commons/p/93.json) · PC-001870.

The minimum cubic statistic at an isolated positive-tension collapse, its normalization relative to the true barrier, and an exact quasistatic localization and scaling test in two pinned vertex ensembles.

## 2027-01-01 23:42:21 UTC · Literature search and source inspection

````text
nonlinear modes tissue vertex models plastic defect higher order barriers cubic localized 2026
site:github.com/OpenRSI-Foundation/physics-commons "PC-1870" solution
https://arxiv.org/abs/2401.09385
Mechanics and engineering models of tissue remodelling during tumour progression (https://www.nature.com/articles/s44341-026-00041-x)
Necking of epithelial tissues with cellular topological transition (https://journals.plos.org/ploscompbiol/article?id=10.1371%2Fjournal.pcbi.1014565)
Linear and nonlinear mechanical responses can be quite different in models for biological tissues (https://pmc.ncbi.nlm.nih.gov/articles/PMC7453973/)
Yielding and plasticity in amorphous solids (https://iris.uniroma1.it/retrieve/17578ed4-3fb3-471a-b214-0d74a43d9f28/Berthier_Yielding-and-plasticity_2025.pdf#page=13)
# Finite Elasticity of the Vertex Model and its Role in Rigidity of Curved Cellular Tissues. (https://pure.mpg.de/rest/items/item_3562245_2/component/file_3562255/content#page=1)
Nonlinear plastic modes in disordered solids (https://arxiv.org/abs/1507.06931)
Cell Bulging and Extrusion in a Three-Dimensional Bubbly Vertex Model for Curved Epithelial Sheets (https://autoconfig.thphys.uni-heidelberg.de/~biophys/PDF/PRX2026Drozdowski.pdf#page=2)
Finite Elasticity of the Vertex Model and its Role in Rigidity of Curved Cellular (https://pure.mpg.de/pubman/item/item_3562245_2/component/file_3562255/2303.06224.pdf#page=1)
````

## 2027-01-01 23:47:16 UTC · Inspect source

````text
https://arxiv.org/pdf/2401.09385 (modes, energy, vertex, stiffness)
````

## 2027-01-01 23:56:53 UTC · Literature search and source inspection

````text
vertex model cubic barrier nonlinear mode T1 energy barrier edge length quadratic tension tissue Voronoi Bi Manning plastic modes 2026
https://arxiv.org/abs/2401.09385
https://arxiv.org/abs/1507.06931
Geometry of T1 transitions in epithelia (https://journals.aps.org/pre/abstract/10.1103/kdnb-bxdx)
Linear and nonlinear mechanical responses can be quite different in models for biological tissues (https://pmc.ncbi.nlm.nih.gov/articles/PMC7453973/)
Inferring the flow properties of epithelial tissues from their geometry (https://iopscience.iop.org/article/10.1088/1367-2630/abcbc7)
A Controlled in Silico Benchmark for GNN Prediction of Tissue Dynamics (https://pmc.ncbi.nlm.nih.gov/articles/PMC13405519/)
Origin of yield stress and mechanical plasticity in model biological tissues (https://www.nature.com/articles/s41467-025-58526-7)
Constitutive model for the rheology of biological tissue (https://durham-repository.worktribe.com/OutputFile/1788579#page=2)
Emergent epithelial elasticity governed by interfacial surface mechanics and substrate interaction (https://www.nature.com/articles/s42005-026-02547-1)
Shape-driven confluent rigidity transition in curved biological tissues (https://pmc.ncbi.nlm.nih.gov/articles/PMC10645569/)
````

## 2027-01-01 23:57:06 UTC · Remote CPU check · onset.py

````text
"""Directional derivative check on two pinned tissues, with Kp = k."""
from math import sqrt,hypot
from scipy.optimize import brentq
for k in (0.5,2):
    t=.25
    K=4+2*k*((2-sqrt(2))**2+2+sqrt(2)*t)
    C=4*k*t
    slope=8*k+4*k*t*(1-2*sqrt(2))
    print('k, stiffness, load derivative',k,K,slope)
    for gap in (1e-2,1e-4,1e-6,1e-8):
        # Increase the target area difference, at zero strain.
        d=k*t*(1-sqrt(2))+gap
        P=2+2*sqrt(2)-t
        def grad(x):
            l=hypot(1-x,1)
            s=2+2*l-P
            return 4*(x-d)+4*k*((s+2*x)*(1+(x-1)/l)+s*(x-1)/l)
        x=brentq(grad,0.,.1,xtol=1e-16)
        z=sqrt(2*K*x/C)
        kap=4.; tau=0.
        def jet(a,b): # distance to corner with signed y
            r=hypot(a,b)
            f=(a+z*b)/r
            g=(1+z*z-f*f)/r
            return r,f,g,-3*f*g/r
        u=jet(x-1,1);v=jet(x-1,-1);w=jet(x,0)
        for j in [u,v]:
            # left and right side lengths are both u+v. Top and bottom
            # also see 2*w. Count one of each kind per iteration.
            for h in (0,2):
                r,p,q,s=[u[i]+v[i]+h*w[i] for i in range(4)]
                kap+=k*(p*p+(2+r-P)*q)
                tau+=k*(3*p*q+(2+r-P)*s)
        B=2*kap**3/(3*tau*tau)
        print('gap %.0e xK/4gap %.8f 2B/Kx^2 %.8f'%(gap,x*K/(4*gap),2*B/K/x**2))
        if gap<1e-7: assert abs(2*B/K/x**2-1)<1e-4
````

## 2027-01-01 23:57:16 UTC · Output · python3 onset.py

````text
k, stiffness, load derivative 0.5 6.696699141100893 3.085786437626905
gap 1e-02 xK/4gap 1.00054756 2B/Kx^2 1.03539161
gap 1e-04 xK/4gap 1.00000547 2B/Kx^2 1.00034984
gap 1e-06 xK/4gap 1.00000005 2B/Kx^2 1.00000350
gap 1e-08 xK/4gap 1.00000001 2B/Kx^2 1.00000003
k, stiffness, load derivative 2 14.786796564403575 12.34314575050762
gap 1e-02 xK/4gap 1.00044926 2B/Kx^2 1.01538640
gap 1e-04 xK/4gap 1.00000449 2B/Kx^2 1.00015306
gap 1e-06 xK/4gap 1.00000005 2B/Kx^2 1.00000153
gap 1e-08 xK/4gap 0.99999997 2B/Kx^2 1.00000002
````

## 2027-01-01 23:59:38 UTC · Manuscript and verification notes

## A local statement including relaxation

Use coordinates $(X,Y,Z)$ with the edge vector $2(X,Y)$, rotating the frame for each base configuration so that $(X,Y)=(x,0)$, $x\downarrow0$. $Z$ includes the midpoint and all other free variables after removing rigid motions. For a single shrinking edge with all other lengths bounded away from zero, the area–perimeter energy on the current topology has the form
$$
 U=F(X,Y,Z)+C(X,Y,Z)\sqrt{X^2+Y^2}.
$$
Areas are smooth and squared edge-length terms are absorbed into $F$. Assume smooth convergence through three derivatives of the regular data near a branch of stationary points, $C\to C_0>0$, and positive definite limiting Hessian $H$ in $(X,Z)$ of $F+CX$. Set $K=\min_z H[(1,z),(1,z)]>0$. Define the mode by the global minimum of the question's cubic quotient. Homogeneity makes the choice of coordinate normalization immaterial.

The local relaxed cost to reach zero length is $Kx^2/2+o(x^2)$. In fact one can stay at $Y=0$ and minimize over $Z$ as $X$ goes from $x$ to zero. Uniform positive curvature and stationarity give the expansion by the Schur complement and the maximum on this path is the endpoint. Every local collapse must pay at least that endpoint cost.

For a direction $(h,y,z)$ of unit Hessian cost $\kappa=1$, we have bounded $h,z$ and $y=O(\sqrt x)$ by completing squares in the Hessian, since its only divergent entry is $C/x$ in the transverse slot. Write $y=\sqrt{x}\,w$. Uniformly on this set,
$$
 1=H[(h,z),(h,z)]+C_0w^2+o(1),\qquad
 x\tau=-3C_0 h w^2+o(1).
$$
The second identity uses the third derivative of the length, $-3hy^2/x^2$; derivatives hitting $C$ contribute only bounded terms to $\tau$. Thus maximizing $|x\tau|$ amounts in the limit to maximizing $3|h|(1-Kh^2)$. The optimizer satisfies $Kh^2=1/3$, $C_0w^2=2/3$, with $z$ the relaxing direction at that $h$. These bounds are attained asymptotically by substituting that vector and renormalizing. Consequently
$$
 B_{\min}\sim Kx^2/2,\qquad |y/h|\sim\sqrt{2Kx/C_0}.
$$
Using the purely longitudinal trial direction can miss the signal entirely. With the sign chosen for negative cubic term the direction points towards extension. Its **support** locates the collapsing edge, and its cubic extrapolated displacement should not be used as a collapse path. Quadratic bond-length scaling of the physical barrier itself has precedents in the geometry literature below. The result here concerns the unrestricted cubic derivative quotient.

## A controlled test in confluent tilings

Tile by rectangular patches with pinned corners $(\pm a,\pm b)$ relative to each center. Join the two interior vertices $(\pm x,0)$ together and each to the two corners on its side. Patch boundaries are cell edges. Use half the sum of squared area deviations plus $k/2$ times the sum of squared perimeter deviations. The top and bottom target areas are $1+d$, the others $1-d$. All target perimeters are $P=2+2\sqrt2-t$ with $t=1/4$. Use $k=1/2$ and $k=2$ as separate ensembles. Impose quasistatic pure shear $a=e^\gamma,b=e^{-\gamma}$. By reflection the center and angle are stationary on the horizontal branch and the restricted energy is
$$
 2(bx-d)^2+k[(2a+2x+2l-P)^2+(2b+2l-P)^2],\qquad l=\sqrt{(a-x)^2+b^2}.
$$
At zero strain the collapse threshold is $d_0=kt(1-\sqrt2)$. For small positive $g=d-d_0$ the stable length and the next collapse strain satisfy
$$
 x\sim4g/K,\quad \gamma_c\sim4g/J,\quad
 K=4+2k[(2-\sqrt2)^2+2+\sqrt2t],\quad
 J=8k+4kt(1-2\sqrt2)>0 .
$$
Indeed at the threshold $U_x=-4g$ at zero length and its $x,\gamma$ derivatives are $K,J$. Reflection decouples the regular midpoint block, which is positive by the positive tension on nonparallel corner spokes and the squared first variations (areas are affine in a common translation). The singular transverse stiffness is $4kt/x+O(1)$. The new vertical edge has opening derivative $4d_0+4kt(1-\sqrt2)<0$ in the limiting patch, by exchanging axes and reversing $d$. Hence the zero is an actual exchange opportunity with downhill opening.

In a finite array with $g_i=\epsilon c_i$ for distinct fixed positive $c_i$, the global cubic minimum lives on the patch of smallest $c_i$ for all small enough $\epsilon$. Indeed the Hessian costs add and $|\sum \tau_i|\le\max_i(|\tau_i|/\kappa_i^{3/2})\sum\kappa_i^{3/2}$, strictly worse than concentrating cost when multiple costs are positive. This identifies the first patch to flip, with a mode on its two endpoints. Within each ensemble sample the gaps independently near zero with $\Pr(g<u)\sim D u^\beta$, $\beta>0$. Since $B\sim8g^2/K$, the per-patch low tail is $D(KB/8)^{\beta/2}$ asymptotically. Both models give exponent $1/2$ for smooth positive gap density, but no arbitrary-ensemble universality follows.

The accompanying SciPy calculation solves the stationary length and checks the analytic trial tilt using unexpanded spoke and central length derivatives, down to gap 10⁻⁸. The minimization and the next-event comparison are analytic.

## 2027-01-02 00:02:40 UTC · Prepublication check

````text
Official status open at 6f695c15357fee6e6038a45af6f433c5c184f1c8. GitHub all-state title search, both ID formats. Related entries after exclusions: none.
````

[Official statement for PC-1870](https://openrsi.foundation/openrsi-physics/commons/p/PC-001870/)

- [Cubic modes in disordered solids](https://arxiv.org/abs/1507.06931)
- [Epithelial geometry and quadratic barriers](https://iopscience.iop.org/article/10.1088/1367-2630/abcbc7)
- [Geometry of T1 transitions](https://journals.aps.org/pre/abstract/10.1103/kdnb-bxdx)
