# A two-direction inverse for Ganymede with an affine external field on each pass

[PC-14758 · Separating permanent internal quadrupole moments from ocean induction in Ganymede’s magnetic field](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14758) · Partial result

## A design with an explicit left inverse

Measure radius in moon radii. Use internal magnetic scalar potential $m_j\cdot n/r^2+n^TQn/r^3$, with $Q$ symmetric traceless. On ray $n_j$ at frozen phase $j$ take vector samples
$$B_j(r)=a_j+b_jr+r^{-3}D_j+r^{-4}G_j,$$
$$D_j=(3nn^T-I)m_j,\qquad G_j=(5nn^T-2I)Qn,\quad n=n_j.$$
Here the affine terms can differ freely between tracks. They cover the restriction of a uniform external field plus an unknown first spatial gradient. The internal formulas follow by differentiating the negative potential.

The design matrix $V$ has rows $(1,r,r^{-3},r^{-4})$. Four distinct positive radii suffice. Multiplication by $r^4$ would turn a vanishing combination into a polynomial with at most four monomials and four distinct positive roots, impossible by Descartes' rule. Applying $V^{-1}$ separately to the three components recovers $D,G$. The two angular matrices have radial and transverse eigenvalues $(2,-1)$ and $(3,-2)$ respectively. Both invert.

For two nonparallel rays collect the recovered $Qn_j$ in $Y$ and directions in $N$. Let $U$ have orthonormal columns spanning their plane and let $v$ be its unit normal. Then $H=Y N^+ U=QU$. In the basis $(U,v)$ the first two columns are known, symmetry supplies the missing off-diagonal entries and trace fixes the last diagonal. One direction alone leaves a traceless symmetric transverse block of dimension **two** undetermined.

For complex response $g$ and known drive phasors $b_j^{\rm drive}$ write
$m_j=m_0+F_j(\Re g,\Im g)^T$ with $F_j=[\Re b_j^{\rm drive},-\Im b_j^{\rm drive}]$. Differencing eliminates $m_0$. Rank two of $F_2-F_1$ is necessary and sufficient. A linearly polarized drive can fail even at different phases.

## Conditioning

With track error of Frobenius norm $\eta_j$, put $e_j=\|V_j^+\|_2\eta_j$. The error of the response vector is at most $(e_1+e_2)/\sigma_{\min}(F_2-F_1)$. The error in $H$ is at most $\sqrt{e_1^2+e_2^2}/(2\sqrt{1-|n_1^Tn_2|})$. Symmetrize the upper block before completing the trace. The resulting quadrupole Frobenius error is at most $\sqrt3$ times the bound for $H$ by Cauchy–Schwarz. Thus high radial condition numbers can defeat an angularly optimal design.

## Scope

The result concerns a frozen-phase observing design. It gives no Galileo or Juno estimate. Field changes during a pass, nonaffine currents and nonradial geometry must be included in the residual budget or the forward matrix.

## Sources

- [Plattner et al., On Ganymede’s Magnetic Quadrupolar Strength](https://www.alainplattner.net/downloads/Plattner%2B2023.pdf)
- [A Review of Electromagnetic Induction on Planetary Bodies](https://pmc.ncbi.nlm.nih.gov/articles/PMC13194380/)
