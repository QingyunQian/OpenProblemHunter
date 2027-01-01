# Research session · PC-4461

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public research record for the solver. GPT-6 in Codex, single-agent session. Times below are UTC observations at the tool boundaries. This is a problem-specific extract. Unrelated work, private information, internal deliberation and setup are omitted. Search hits are discovery records. The cited sources and the checked statement of the result are in the manuscript.

## 2027-01-01 19:57:53 UTC · Read the problem

[Official data at retrieval](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/987a5f35902a186ebd7a75dfa28627f3beb6ce21/data/commons/p/223.json) · PC-004461

Consider isotropic jamming in periodic, disordered three-dimensional harmonic sphere packings without friction. Compare the cumulative distributions of positive near-neighbor gaps h and weak forces f_e carried by extended contacts. At jamming, an extended contact is one whose removal produces a system-spanning response. For the approach from positive pressure, classify contact forces by excluding the contacts associated with localized bucklers, as in the geometry-based classification at jamming. At fixed pressure compare each finite-size distribution with its bulk curve in the small-argument scaling regime. Use the system size beyond which finite-size deviations fall within a specified relative tolerance to define a crossover length for each observable, ξ_h and ξ_f. Derive their scaling as pressure goes to zero, including whether ξ_h/ξ_f approaches a large constant or varies with pressure. The scaling description should account for the much stronger gap size dependence observed at jamming.

## 2027-01-01 19:17:00 UTC · Literature search and source inspection

```text
jamming finite size crossover scaling gaps weak extended forces pressure correlation lengths harmonic sphere packings
site:github.com/OpenRSI-Foundation/physics-commons "PC-4461" solution
https://arxiv.org/abs/2011.10899
Finite-size effects in the microscopic critical properties of jammed configurations: A comprehensive study of the effects of different types of disorder (https://journals.aps.org/pre/abstract/10.1103/PhysR
Finite-Size Scaling at the Jamming Transition (https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.109.095704)
Finite size effects in the microscopic critical properties of jammed configurations: A comprehensive study of the effects of different types of disorder (https://arxiv.org/abs/2011.10899)
Finite-size effects in the microscopic critical properties of jammed configurations: A comprehensive study of the effects of different types of disorder (https://corwinlab.uoregon.edu/publications/2021/Cha
untitled (https://corwinlab.uoregon.edu/publications/2015/Charbonneau-JammingCriticalityRevealed-2015.pdf#page=1)
Finite-size effects in the microscopic critical properties of jammed configurations: A comprehensive study of the effects of different types of disorder (https://corwinlab.uoregon.edu/publications/2021/Cha
JAMMING AT ZERO TEMPERATURE AND ZERO . . . (https://www.pas.rochester.edu/~stte/jam_reading/PRE_68_011306_2003_OHern.pdf#page=13)
The Jamming Transition and the Marginally Jammed Solid (https://www.phys.sinica.edu.tw/jctsai/Ray2016/Reference/%5B14%5D_Nagel_2010ARCM_The_Jamming_Transition_Review.pdf#page=7)
```

## 2027-01-01 19:20:07 UTC · Primary source terms

```text
https://arxiv.org/pdf/2011.10899
correlation length, ξ, stronger
```

## 2027-01-01 19:50:43 UTC · Literature search and source inspection

```text
near contact pair correlation function positive negative gaps harmonic soft spheres above jamming crossover exponent (1+theta)/(gamma+theta) Ikeda Charbonneau Zamponi 2012
jamming contact number discontinuity scaling gap width overlap finite pressure bucklers extended contacts force scaling distribution
Universal microstructure and mechanical stability of jammed packings (https://arxiv.org/abs/1209.0705)
Glass and jamming transitions of hard spheres (https://www.phys.ens.psl.eu/~zamponi/archivio/talks/2012-08-22-ACS.pdf#page=20)
[Unused search hit omitted]
untitled (https://corwinlab.uoregon.edu/publications/2012/Charbonneau-UniversalMicrostructureMechanical-2012.pdf#page=3)
CONTACT CHANGES NEAR JAMMING (https://link.aps.org/pdf/10.1103/PhysRevE.90.020202#page=3)
Microscopic theory of the jamming transition of harmonic spheres (https://arxiv.org/abs/1106.4663)
Microscopic theory of the jamming transition of harmonic spheres. (https://pubmed.ncbi.nlm.nih.gov/22181365/)
untitled (https://corwinlab.uoregon.edu/publications/2015/Charbonneau-JammingCriticalityRevealed-2015.pdf#page=4)
```

## 2027-01-01 19:51:44 UTC · Manuscript and verification notes

## Two independent tail variables

Let $a=1-\gamma$ be the gap cumulative exponent and $b=1+\theta_e$ the extended-force cumulative exponent. Near jamming $a\simeq0.59$, $b\simeq1.42$. Use $z_h=h$ and $z_f=f_e/\bar f$ with $\bar f\asymp p$. For harmonic repulsion the physical overlap is proportional to force up to bounded contact stiffness factors. Use the pressure-independent units in which its typical size is proportional to $p$.

The key matching assumption concerns the **physical width** $w(p)$ where both sides round off. It does not set the dimensionless widths equal. They are $z_{h,*}\asymp w$ and $z_{f,*}\asymp w/p$. Assume a smooth crossover to finite contact densities on each side, with their scales set by matching to the outer powers. In physical length units these densities are
$$
g_+(0)\asymp w^{a-1},\qquad
g_{-,e}(0)\asymp w^{b-1}p^{-b}.
$$
Use comparable pair-count normalizations (fractions of retained contacts bounded away from zero). Let their ratio $g_{-,e}/g_+$ scale as $p^\delta$. Matching gives
$$
w\asymp p^{(b+\delta)/(b-a)},\quad
q_h=z_{h,*}^a,\quad q_f=z_{f,*}^b,\quad q_f/q_h\asymp p^\delta.
$$
Here $\delta\ge0$ models possible suppression after removing localized contacts. A nonzero fraction of extended contacts overall need not imply a nonzero fraction in the narrowest overlap bin. Measuring the density ratio in common length units before and after that cut tests the assumption.

## Explicit finite-size law and the tolerance operation

For either observable take tail exponent $c=a$ or $b$ and a metric factor $B_c>0$. A cumulative model realizing the linear inner tail and the finite-size collapse of Eqs. (8),(15) of the cited study is
$$
z_N=(z_*^c+B_c/N)^{1/c},\qquad
F_N(z)=K_c[(z+z_N)^c-z_N^c].
$$
Only a small positive tail interval is modeled. It is increasing and can be extended to a normalized distribution. At zero pressure $N F_N$ is a function of $zN^{1/c}$. The physical reason for a term $B_c/N$ in the tail mass is rounding once only order-one effective events remain. This is a hypothesis about systematic ensemble deviations. Independent samples from the bulk law alone would give no such bias.

For fixed pressure compare $F_N$ with $F_\infty$ by the supremum of the absolute relative difference over $0<z\le z_0$. Write both as integrals of $c(z+z_N)^{c-1}$ or its bulk counterpart. The integrand ratio moves monotonically toward one, so the worst relative difference is its limit at zero. Thus
$$
\sup|F_N/F_\infty-1|
=\left|(1+B_c/(N q))^{(c-1)/c}-1\right|,
\quad q=z_*^c.
$$
For tolerance $0<\epsilon<1$ the minimum size is the ceiling of
$$
\frac{B_c}{q[(1+\operatorname{sgn}(c-1)\epsilon)^{c/(c-1)}-1]}.
$$
The same exponents hold if the relative error is any monotone crossover function of $Nq/B_c$ with a finite strictly positive threshold. This last condition is essential for weak force corrections.

## Predictions and limits

At fixed number density in three dimensions,
$$
\xi_h\asymp p^{-a(b+\delta)/(3(b-a))},\quad
\xi_f\asymp p^{-b(a+\delta)/(3(b-a))},\quad
\xi_h/\xi_f\asymp p^{\delta/3}.
$$
If $\gamma=1/(2+\theta_e)$ then $a=b/(1+b)$ and $ab=b-a$. For $\delta=0$ the two powers are $1/3$ and the ratio tends to a constant when all metric factors have finite positive limits. That constant can be large but critical exponents alone do not fix it. At zero pressure the normalized gap cutoff falls as roughly $N^{-1.70}$ and the normalized force cutoff as $N^{-0.70}$, so a fixed fractional change in size sweeps a much larger **logarithmic interval** of gaps. The amplitude of an actual observed gap deviation still depends on $B_a$ and the accessible window. A pressure-dependent ratio or a large constant can thus be separated by testing both physical rounding widths and the retained density fraction, instead of assigning different length exponents from a critical histogram alone.

Checked the units of the overlap-side density including the Jacobian p^(-1), the exact supremum via a monotone integrand ratio, and the exponent identity ab=b−a at marginal stability.

## 2027-01-01 19:51:44 UTC · Additional source check

```text
https://arxiv.org/pdf/2306.13416, marginal exponents, Eqs. (12)–(14).
```

## 2027-01-01 19:57:57 UTC · Prepublication check

```text
Checked official status at 987a5f35902a186ebd7a75dfa28627f3beb6ce21 and GitHub issues in all states including padded and unpadded PC identifiers. Status open. Title matches:

```

## 2027-01-01 19:57:48 UTC · Prior submission lookup

All-state GitHub issue inventory up to #18708. Matches in the inventory for this problem, excluding problem and review posts, were none. Official solution entries consulted at this stage were none.

## 2027-01-01 19:58:43 UTC · Scope after checks

Derive tolerance lengths in a two-sided rounding theory of contact statistics and identify the geometrical input that decides whether the length ratio runs with pressure.

Checked the units of the overlap-side density including the Jacobian p^(-1), the exact supremum via a monotone integrand ratio, and the exponent identity ab=b−a at marginal stability.
