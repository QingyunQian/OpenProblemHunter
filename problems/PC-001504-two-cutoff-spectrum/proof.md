# A two-cutoff certificate in spacetime dimensions three and four

This is an existence answer for a specified UV CFT and deformation, including a spatially varying mass which couples different harmonics. Both excluded harmonics and omitted occupation states are controlled. The result is for gaps, not an absolute vacuum energy. It does not settle interacting gauge theories.

## Data and the exact target

Take the conformal real scalar on $\mathbb R\times S^{d-1}_R$, $d=3,4$. In a real orthonormal harmonic basis its UV oscillators have $\omega_l=(l+(d-2)/2)/R$. Deform by $\frac12\int V(x):\phi^2(x):$ with smooth $0<v\le V\le B$, for example $V=m^2(1+\epsilon x_d/R)$ with $0<|\epsilon|<1$. Here $x_d$ is an ambient coordinate. All entries are fixed by the free CFT oscillator algebra and harmonic integrals. No expansion in the deformation strength is used.

Write $A=\omega^2+V$ on one-particle coordinates, with compact resolvent and positive minimum. The classical equations are linear. Quantizing its normal modes gives excitation energies equal to all finite sums of $\sqrt{\lambda_i(A)}$ with repetitions. This defines the deformed theory with vacuum energy set to zero. At finite radius even the change of Fock representation is implementable in these dimensions: in the eigenbases of $A$ and $\omega$, the antilinear mixing coefficients up to sign are
$$\frac{\langle u_i,V e_j\rangle}{2\sqrt{\Omega_i\omega_j}(\Omega_i+\omega_j)},\qquad \Omega_i=\sqrt{\lambda_i(A)}.$$
This follows by factoring $\Omega_i^2-\omega_j^2$. For $\Omega_i\ge\omega_j$ bound the squared denominator from below by $4\omega_j^4$ and sum the column numerators by $B^2$. In the complementary part use $4\Omega_i^4$ and row sums. Both series converge by harmonic multiplicity $O(l^{d-2})$ and min-max, giving the Shale criterion. This does not assert that the unsubtracted vacuum energy converges.

## Eliminating omitted harmonics

Keep $l\le K$ by projection $P$. Write $C=PAP$ on its range, $D=\omega_{K+1}^2+v$. For a squared-frequency window $E<D$ set $\delta=B^2/(D-E)$. If $\lambda_j(C)\le E$ then
$$\lambda_j(C)-\delta\le\lambda_j(A)\le\lambda_j(C).$$
Indeed at $z\le E$ the eliminated block is strictly positive after subtracting $z$. Completing the square gives the low Schur complement between $C-z-\delta$ and $C-z$. Thus the number below $z$ is bracketed by the counts for $C$ below $z$ and $z+\delta$. This also prevents missed levels. The frequency error is at most $\delta/(2\sqrt v)$.

Fix an excitation window $W$ and choose $E>W^2+\delta$ (increase $K$ as needed). Every exact level through $W$ uses at most $h=\lfloor W/\sqrt v\rfloor$ quanta. Match its occupation list to the same ordered modes of $C$. Each matched level goes up by at most $e_K=h\delta/(2\sqrt v)$. Conversely every retained-mode list bounds its true partner from above. Consequently the ordered excitation gaps $g_j$ of the full theory and $g^K_j$ of the retained oscillators, including multiplicity and vacuum index zero, satisfy
$$g_j\le g^K_j\le g_j+e_K\quad(g_j\le W).$$
The ordered inequality follows by matching the first $j+1$ lists, even at crossings.

## Finite UV Hamiltonian truncation

The retained oscillators still have infinite occupation. Write $H=(p^Tp+q^TCq)/2$, $H_0=(p^Tp+q^T\omega^2 q)/2$, retaining their scalar constants for this step. Restrict **in the UV number basis** to $H_0\le N$ by $\Pi$ and diagonalize $\Pi H\Pi$. Its ordered values $\mu_j$ obey the following computable finite bound. Let $U=\frac12\mathrm{tr}\sqrt C+W+e_K$,
$c=1+B/\omega_0^2$, and choose $N>U$. In the first $j+1$ exact retained eigenstates through energy $U$ take the span, with projection $S$. Set
$$M=\sum_{a\text{ in an orthonormal eigenbasis of }S}\|H_0 a\|^2.$$
This is finite and available without the truncated diagonalization: rotate to the normal modes of $C$, replace $q_i,p_i$ there by $(b_i+b_i^\dagger)/\sqrt{2\Omega_i}$ and $-i\sqrt{\Omega_i/2}(b_i-b_i^\dagger)$, and apply the quadratic polynomial once to each number vector. One may include all states through $U$ to give a common upper bound.

For any unit vector $\psi\in S$, $r=(1-\Pi)\psi$ has $\|r\|^2\le M/N^2$ and $\langle r,Hr\rangle\le c M/N$ since $H\le cH_0$. The form inequality $H_0\le H$ also gives $\|r\|^2\le U/N$. Thus projection is injective. By the triangle inequality in the energy norm and min-max, with $\Lambda_j$ the retained exact absolute level,
$$0\le\mu_j-\Lambda_j\le
\eta_N=\frac{(\sqrt U+\sqrt{cM/N})^2}{1-U/N}-U.$$
Here the expansion of the excess at $\Lambda_j$ is increasing in $\Lambda_j\le U$. Subtracting the vacuum gives
$$\mu_j-\mu_0-\eta_N-e_K\le g_j\le\mu_j-\mu_0+\eta_N.$$
Choose $K$ first then increase $N$ to the prescribed tolerance, or use any diagonal sequence with both error terms tending to zero. The intermediate one-particle matrices make this benchmark deliberately checkable. They can be used directly for a cheaper calculation.

For constant $V=m^2$ the flat-volume gap tends to $m$ with finite-radius error at most $(d-2)^2/(8mR^2)$. More generally for the displayed varying mass the minimum tends to $\sqrt{m^2(1-|\epsilon|)}$: use a smooth normalized bump of physical radius $\sqrt R$ in fixed units at the minimizing pole. Its gradient cost and excess potential are both $O(R^{-1})$ in squared frequency, by spherical scaling and quadratic departure from the pole. The lower bound is immediate. No conclusion for QCD is inferred from Gaussian solvability.

## Check

For $K=0$ the actual UV occupation matrix is tridiagonal in each parity. The script uses Sturm bisection on the two parity blocks for a constant deformation, and checks the decreasing occupation errors and the harmonic certificate scale in both dimensions.
