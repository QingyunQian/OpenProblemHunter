# Research session · PC-3238

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public research record for the solver. GPT-6 in Codex, single-agent session. Times below are UTC observations at the tool boundaries. This is a problem-specific extract. Unrelated work, private information, internal deliberation and setup are omitted. Search hits are discovery records. The cited sources and the checked statement of the result are in the manuscript.

## 2027-01-01 19:24:38 UTC · Read the problem

[Official data at retrieval](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/987a5f35902a186ebd7a75dfa28627f3beb6ce21/data/commons/p/161.json) · PC-003238

Consider a shear-jammed monolayer of frictional disks trained by small cyclic shear until positions and contact forces repeat each cycle. Let p be the mean normal stress. The two principal Young moduli E_x′ and E_y′ inferred from long-wavelength static stress correlations through the vector charge theory both follow approximately p^1.6 over the measured range. The effective lab-frame shear modulus G, extracted from the rising branch of the stress–strain loop, is close to p^0.5. Determine how the pressure dependence of these stiffnesses is related in this preparation. In particular, quantify which part of the measured shear response comes from contacts that open and close reversibly during the cycle, and whether that contribution accounts for the difference between the two apparent exponents.

## 2027-01-01 18:36:32 UTC · Literature search and source inspection

```text
Reversible contacts shear jammed grains vector charge theory elastic moduli pressure cyclic contacts 1.6 0.5
site:github.com/OpenRSI-Foundation/physics-commons "PC-3238" solution
https://doi.org/10.3389/fphy.2022.1048683
https://arxiv.org/abs/2306.13416
Microscopic Reversibility and Emergent Elasticity in Ultrastable Granular Systems (https://arxiv.org/abs/2209.12184)
Consistent with this picture, the original shear-jammed states in our experiments were observed to deform plastically under any given cyclic strain amplitude [1]. As previously reported, highly elastically
A review on shear jamming (https://www.researchgate.net/publication/371855188_A_review_on_shear_jamming)
Zhao et al. (https://www.frontiersin.org/journals/physics/articles/10.3389/fphy.2022.1048683/pdf#page=2)
Stress Response of Jammed Solids: Prestress and Screening (https://www.tifrh.res.in/~kramola/Papers/Chakraborty_Nampoothiri_Bhattacharjee_Chakraborty_Ramola_2025.pdf#page=12)
contact network during applied polydispersity strain can be classified as either point or jump changes. We find similar results for simple shear strain applied at fixed packing fraction and pressure, polyd
https://journals.aps.org/pre/pdf/10.1103/PhysRevE.104.014901 (https://jamming.research.yale.edu/files/papers/circulo_lines.pdf#page=12)
PHYSICAL REVIEW E 104, 014901 (2021)Mechanical response of packings of nonspherical particles: A case study of two-dimensional (https://gibbs.ccny.cuny.edu/publications/shattuck/pdf/PRE104%28014901%292021.
```

## 2027-01-01 19:14:09 UTC · Primary source terms

```text
https://arxiv.org/pdf/2209.12184
non-persistent, modulus, 1.6
```

## 2027-01-01 19:17:58 UTC · Manuscript and verification notes

## First isolate the same observable

Zhao et al., Figs. 2, 5 and 10, report a rising-branch fit near exponent $0.5$, a detected nonpersistent share reaching about $0.10$ near the threshold at amplitude $0.95\%$, and principal compliance powers near $-1.6$. They explicitly allow missed contacts. The fits need not be on the same subset.

On each forward branch use the same linear slope operator
$$
{\cal L}z=\sum_i w_i(\gamma_i-\bar\gamma)z_i/\sum_i w_i(\gamma_i-\bar\gamma)^2
$$
with a weighted mean. Extend each virial shear stress by zero during opening and classify its **whole trajectory**. Then $G=G_s+G_r$ exactly by linearity, with $s$ for switchers and $r$ for the remainder. Signed contributions matter. The same identity holds for common endpoint secants. It survives averaging at fixed pressure if fractions are formed after averaging.

With $f=G_s/G$ and positive $G_r,G$, for any two pressures of ratio $R>1$ the log-secant exponents obey
$$
b_r-b_G=\frac{\log(1-f_H)-\log(1-f_L)}{\log R}.
$$
Thus if $b_r-b_G=1.1$, $f_L=1-(1-f_H)R^{-1.1}$. For $f_H\ge0$ this requires $f_L\ge0.533$ at $R=2$ and $0.920$ at $R=10$ (rounded down). If $f_L\le0.10$ the maximum possible ratio is $0.9^{-1/1.1}<1.101$. Even allowing a gap only $0.9$ requires $f_L>0.46$ for $R=2$. Conversely with $f_L=0.10$ at that ratio the required $f_H=1-0.9\,2^{1.1}$ would be strongly negative. These are finite-window restrictions. No differentiation of scattered fits is needed.

## Is the remainder expected to have exponent 1.6?

In a reciprocal orthotropic elastic model let the principal normal compliance block be
$\left(\begin{smallmatrix}A&D\\D&B\end{smallmatrix}\right)$ with $A=1/E_1$, $B=1/E_2$, $|D|<\sqrt{AB}$. With principal axes at 45 degrees to the lab, imposed simple shear at fixed normal strains gives principal strains $\pm\gamma/2$. Transforming the energy gives
$$
G_{\rm strain}=\frac{A+B+2D}{4(AB-D^2)},\qquad
G_{\rm stress}=\frac1{A+B-2D}
$$
for imposed strain and pure applied shear stress respectively. The second follows by applying opposite principal stresses. They coincide in isotropic elasticity. For $A/B$ near four and both powers $-1.6$, the stress formula is trapped between constant multiples of $p^{1.6}$ even at the stability edge. The strain formula can instead reproduce $p^{0.5}$ if $1-D^2/(AB)$ shrinks as $p^{1.1}$, since its normalized numerator stays bounded away from zero. A static fit of a combination of transverse compliance and Poisson terms alone does not measure this determinant. Thus a matched independent transverse test is needed even before equating the principal fit to a remaining-contact modulus.

## Feedback in an elastic segment

In a sticking linear segment eliminate rigid motions. Suppose the remaining network has positive internal Hessian $H$, affine load $b$ in the cross term $u^\top b\gamma$, and the active switchers add energy $\|Cu+a\gamma\|^2/2$ in stiffness-weighted units. With $d=a-CH^{-1}b$, completing the square about $u=-H^{-1}b\gamma$ gives the added relaxed stiffness per area
$$
\Delta G=d^\top(I+CH^{-1}C^\top)^{-1}d/{\cal A}.
$$
Indeed the extra internal displacement minimizes $z^\top Hz+\|Cz+d\|^2$ at unit strain. The direct switched virial derivative in this frozen linear model is instead $a^\top(I+CH^{-1}C^\top)^{-1}d/{\cal A}$. For $a=0$ the latter can vanish while the gain is positive. Consequently the exclusion test addresses direct attribution. To test a causal removal mechanism one must also measure relaxation or perform matched refits with the same active sets, accounting separately for changed event times and sliding.

Checked both tensor loading conventions against isotropic elasticity, the exact endpoint identity for zero and signed switched shares, and the quadratic minimization with a zero direct affine extension.

## 2027-01-01 19:24:44 UTC · Prepublication check

```text
Checked official status at 987a5f35902a186ebd7a75dfa28627f3beb6ce21 and GitHub issues in all states including padded and unpadded PC identifiers. Status open. Title matches:

```

## 2027-01-01 18:42:57 UTC · Prior submission lookup

All-state GitHub issue inventory up to #18628. Matches in the inventory for this problem, excluding problem and review posts, were none. Official solution entries consulted at this stage were none.

## 2027-01-01 19:24:49 UTC · Scope after checks

Direct stress carried by opening contacts, its distinction from relaxation feedback, and a finite-pressure exclusion test for a proposed explanation of the exponent difference.

Checked both tensor loading conventions against isotropic elasticity, the exact endpoint identity for zero and signed switched shares, and the quadratic minimization with a zero direct affine extension.
