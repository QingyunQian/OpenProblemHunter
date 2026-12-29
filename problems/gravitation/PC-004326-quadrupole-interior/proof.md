# PC-4326 · Inverse design of matched quadrupolar interiors and scale degeneracy

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4326) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11985#issuecomment-8174144927) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5314aef691aca07d5ed2d6de6804a7ddbc0965aa/problems/gravitation/PC-004326-quadrupole-interior)

## What is constructed

Hernández-Pastora and Herrera [Sec. III.C](https://arxiv.org/abs/1607.02315) already give anisotropic interiors matched to this exterior. Existence of matched anisotropic stress alone is therefore prior work. Here a smooth cutoff localizes the deformation outside an exactly spherical Tolman IV core. The junction is exact in the deformation, admits a uniform dominant-energy neighborhood as the core density increases at fixed scale, and an explicit local stored energy extends the required stresses off the reference configuration. Below we show directly why neither mass nor compactness predictions follow from that inverse procedure.

Use $G=c=1$, signature $-+++$ and Zipoy–Voorhees exponent $1+q$. Geometry, surface label and deformation are design inputs. Each choice of $s$ specifies a different material table. No forward free-boundary claim, hyperbolicity or stability claim is made.

## Constitutive data

For each chosen composition separately fix a length $C$, a small material parameter $q$ and a positive dimensionless modulus $\kappa$. Each body has a spatially constant advected composition $1/20\le s<1/3$, selected below by the central density. Use labels $X=(z,\theta,\varphi)$ on the unit ball, with smooth Cartesian charts on the axis and at the center. The surface label is $z=1$. The metric and the physical embedding of the body are unknown.

The following are fixed tables of the labels and composition. Set
$$
 A^2=C^2(1-3s),\quad R=C\sqrt s,\quad m=sR,\quad r=Rz.
$$
Define $-\bar N^2dt^2+\bar h$ in the table coordinate $r$ by starting with the Tolman IV entries
$$
 -\frac{A^2+r^2}{C^2},\quad
 \frac{A^2+2r^2}{(1-r^2/C^2)(A^2+r^2)},\quad r^2,\quad r^2\sin^2\theta.
$$
On $z>0.74$ set $f=1-2m/r,\ D=1+m^2\sin^2\theta/(r^2f)$ and $Q=q w(z)$. The smooth cutoff $w$ is zero up to 0.74 and one from 0.92 onward. Between use $w=B(v)/(B(v)+B(1-v))$ with $v=(z-0.74)/0.18$, $B(v)=\exp(-1/v)$. Multiply the four entries, respectively, by
$$
 f^Q,\quad f^{-Q}D^{-Q(2+Q)},\quad f^{-Q}D^{-Q(2+Q)},\quad f^{-Q}.
$$
Pull back by $r=Rz$. No fractional powers are used where $f$ might vanish. The spherical core is regular and the axis remains elementary-flat since $D=1+O(\sin^2\theta)$.

Use the Ricci tensor, scalar and derivative of the **table** metric to specify functions
$$
 E=\bar{\mathcal R}/(16\pi),\quad
 8\pi S_{AB}=\bar{\mathcal R}_{AB}-\bar h_{AB}\bar{\mathcal R}/2
 -\bar N^{-1}(\bar D_A\bar D_B\bar N-\bar h_{AB}\bar\Delta\bar N).
$$
These functions can be computed before solving for the physical metric. Write $H^{AB}=g^{ab}\partial_aX^A\partial_bX^B$ and $U^{AB}=H^{AB}-\bar h^{AB}$. Prescribe the energy per current volume
$$
 \rho(X,H;s)= E+\tfrac12(E\bar h_{AB}+S_{AB})U^{AB}
 +\frac{\kappa}{8C^2}\bar h_{AC}\bar h_{BD}U^{AB}U^{CD}.
$$
Variation of the matter action with integrand $-\sqrt{-g}\rho$ gives the anisotropic constitutive law
$$
 T_{ab}=2\rho_{,H^{AB}}\partial_a X^A\partial_b X^B-\rho g_{ab}.
$$
It is a local prestressed solid with no physical curvature dependence. Inhomogeneity, an axis in the material, and the ability to vary composition along the sequence are important freedoms.

## Equations and solution

In the static physical metric $-N^2dt^2+h$, impose $\mathcal R(h)=16\pi\rho$ and the spatial Einstein equations given by the displayed formula for $8\pi S$ with physical fields and spatial stress $\sigma_{ij}=T_{ij}$ in place of table quantities. The momentum constraint vanishes. Conservation and free traction read
$$
 D_j\sigma^j{}_i+(\rho\delta_i^j+\sigma^j{}_i)D_j\log N=0,\qquad
 \sigma^j{}_i n_j=0\quad\text{on the boundary for the second equation}.
$$
Conservation implies the material Euler equations by diffeomorphism invariance and independence of the three label gradients. Impose regular central and axial data, vacuum outside, continuity of both fundamental forms and unit lapse at infinity. The boundary's induced metric is not prescribed.

The solution uses $r=Rz$ with angles unchanged and physical fields equal to the barred tables. Indeed $U=0$ gives $\rho=E,\ \sigma=S$ exactly, solving the Einstein equations. Conservation follows from the Bianchi identity. In the unmodified core substitution yields
$$
 8\pi p=\frac{C^2-A^2-3r^2}{C^2(A^2+2r^2)},\qquad
 8\pi\rho=\frac{3A^4+3A^2C^2+7A^2r^2+2C^2r^2+6r^4}{C^2(A^2+2r^2)^2}.
$$
Hence $8\pi\rho_c=3(A^{-2}+C^{-2})$, $8\pi p_c=A^{-2}-C^{-2}$ and $N_c=A/C$, giving the promised invertible parameterization. The shell permits meridional shear. Strict dominant energy holds throughout for sufficiently small $|q|$ uniformly in composition. On the shell the spherical formulas have $\rho>|p|$ even at the formal endpoint $A=0$. Apply compactness and continuity of the principal stresses in regular frames there. The core satisfies the inequality directly for every $A>0$.

Outside take the entries $-f,f^{-1},r^2,r^2\sin^2\theta$ with exactly the same multipliers, $Q=q$. This is the vacuum Zipoy–Voorhees metric. At $r=R$ the seed time and angular entries and their radial derivatives agree since $1-3s+s=1-2s$ and $R/C^2=m/R^2$. The two radial entries coincide as well. The multipliers agree on a collar. Thus the induced metric and $K_{ij}=\partial_r g_{ij}/(2\sqrt{g_{rr}})$ for tangential indices match with the same normal orientation. No normal derivative of the radial entry is needed. The normal Einstein constraints (Gauss and Codazzi) now give zero normal and shear traction from the vacuum side. A density jump is allowed.

## Exterior observables

The ADM mass is $M=(1+q)m$. In Weyl axis coordinate $Z=r-m$, the upper-axis Ernst potential is $[(Z-m)/(Z+m)]^{1+q}$. Expanding $(1-\mathcal E)/(1+\mathcal E)$ gives the mass-centered monopole and quadrupole at orders one and three in $1/Z$. The latter is $(1+q)[1-(1+q)^2]m^3/3=-2qm^3/3+O(q^2)$. Thus small nonzero $q$ supports a nonspherical sequence. Setting $q=0$ returns the spherical branch. No uniqueness assertion about other strains is required for this existence construction.

Let $F=1-2s,\ a=s^2/F,\ u=s/(1-s)$. Integration of the induced area gives
$$
 R_A=R F^{-q/2}\left[\int_0^1(1+a(1-y^2))^{-q(2+q)/2}dy\right]^{1/2}
 =R[1+q k(s)+O(q^2)],
$$
$$
 k(s)=-\tfrac12[\log F+2(\operatorname{atanh}(u)/u-1)].
$$
For sufficiently small fixed $|q|$ both mass and compactness $s[1+q(1-k(s))+O(q^2)]$ increase with $\rho_c$, by uniform smoothness up to the shell endpoint. As $\rho_c\to\infty$ their suprema along this sequence are $(1+q)C/(3\sqrt3)$ and $[1+q(1-k(1/3))]/3+O(q^2)$ respectively, with $k(1/3)=1-\tfrac12\log 3$. The central endpoint itself is singular and excluded. These limits hold along this choice of tables at fixed scale.


## Scale and deformation degeneracy

Write $x=1-3s$ and replace $C$ separately for each body by $C_0 x^{-b}$, $0\le b<1/2$. The dimensionless metric entries in scaled coordinates, the junction conditions and the dominant energy inequalities are unchanged because the stresses all scale as $C^{-2}$. But
$$
 8\pi C_0^2 \rho_c=3x^{2b-1}(1+x),\quad
 M/C_0=(1+q)s^{3/2}x^{-b}.
$$
The density increases without bound near $x=0$, since its derivative in $x$ has sign $2b-1+2bx$. For $b=1/4$ it is strictly monotone on the entire stated interval. For any $b>0$ the mass diverges at the endpoint. Moreover $M/R_A$ is independent of $C$, yet varies at fixed $s$ through the freely chosen $q$. At the upper endpoint its derivative at $q=0$ is $\log(3)/6$. Even fixing $C,s$ and hence $\rho_c$ allows inequivalent exterior quadrupoles of either sign. This is a concrete failure of identifiability for this inverse prescription. To predict such limits one still needs a fixed material and a forward equilibrium sequence.


## Scope of the conclusion

The increment over earlier matched interiors is the combination of a spherical core, uniform shell control, an off-reference material extension and the explicit degeneracy analysis. Each composition uses a different material. The quadrupole and surface are inputs. Finding a forward solution and mass or compactness limits for one physical equation of state remains open.

[Sources and reproduction](README.md)
