# PC-010500 | A strong-exchange window for extended-s dimers on the uniform dipolar lattice

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Answer in the dilute limit.** At $J_\perp=J_z=J$, $W=0$, take $J/4<V<3J/4$, e.g. $V=J/2$, with $t/J>0$ sufficiently small. There is a window at arbitrarily large $J/t$ where isolated mobile singlets set the vacuum threshold, while in the conventional model even a simple dense droplet beats the pair gas. I prove the microscopic threshold comparison, including exclusion of binding **any** number of particles below the dimer threshold. A dilute two-dimensional Bose gas expansion then predicts uniform paired superfluidity and its long-distance correlator. The latter step is a zero-temperature effective theory, not a rigorous proof of long-range order at a specified finite filling. Lattice spacing and $\hbar$ are one.

## An all-particle stability bound

Write $A=3J/4-V>0,\ d=V-J/4>0$. At fixed occupied positions set $w_{ij}=|x_i-x_j|^{-3}$, $b_i=\max_{j\ne i} w_{ij}$ (zero for a singleton) and $s_i=\sum_{j\ne i}w_{ij}-b_i$. Then the spin and density interaction $U$ satisfies
\[
 U\ge \sum_i(-A b_i/2+d s_i/2).
\]
Indeed for any $k\ge1$ neighboring spins, $\mathbf S_i\cdot\sum_{j=1}^k\mathbf S_j\ge -k/4-1/2$ by angular momentum addition. Integrate this inequality over the sets $w_{ij}\ge z$, $0<z\le b_i$, add density energies and halve to count each bond once. This bound allows arbitrary spin entanglement.

Let $T=-t\,{\rm adjacency}$ on the square lattice and
\[
 e=\inf\operatorname{spec}\left(T-\tfrac A2 |x|^{-3}\right)_{\mathbb Z^2\setminus\{0\}}
\]
with a forbidden origin. The exact two-body bottom is $2e$. In relative coordinates the two hopping coefficients are $-2t\cos(K_\alpha/2)$ at total momentum $K$, minimized in energy by $K=0$ by positivity. The positive, even ground state there admits an antisymmetric spin singlet.

For all $N$ and small enough $t/J$,
\[
 \boxed{H_N\ \ge\ Ne+\tfrac d4\sum_i s_i.}
\]
This is a form inequality, also for finite open boxes by zero extension. Fix all coordinates except $x_i$. Write $Y$ for the forbidden other sites. It suffices to prove $T-A b_i/2+d s_i/4\ge e$. Zero or one center is immediate for $4t<A/2$. Otherwise for each $y\in Y$ let $S_y$ be its Euclidean distance to the closest other center. If $S_y\ge12$, cut out a square of integer sup radius $R=\lfloor S_y/3\rfloor$ about it. These squares are disjoint since the circumscribed radii are at most $\sqrt 2 S_y/3$. Inside each square $y$ is closest and $s_i\ge(1.5 S_y)^{-3}$. Cut each hopping edge across the squares by replacing its off-diagonal terms by $-t$ on both end diagonals, a lower bound by a square. Each resulting kinetic block is bounded below by $-4t$.

On the remainder, a site either has no center at unit distance, or such a center has $S_y<12$ and $s_i\ge13^{-3}$. Thus its block is bounded below by $-A/2\ge e$ if
\[
 4t<\min\{g,d/(4\cdot13^3)\},\qquad g=A(1-2^{-3/2})/2 .
\]
In a square, temporarily omit the residual repulsion. Let $e_R$ be its cut one-center bottom, at most $-A/2$ by a one-site trial. A normalized eigenvector has norm at most $q^{R-1}$ on the boundary, $q=4t/(g-4t)<1$. Indeed outside the four unit neighbors the diagonal potential minus $e_R$ is at least $g$. Invert there by a Neumann series in the cut kinetic block, of norm at most $4t$. Reaching the boundary from a unit neighbor takes at least $R-1$ steps, giving the bound $(4t/g)^{R-1}/(1-4t/g)\le q^{R-1}$. Extending by zero and restoring the boundary diagonals gives $e_R\ge e-4tq^{2R-2}$. This loss is covered by $d/[4(4.5(R+1))^3]$ uniformly for $R\ge4$ at sufficiently small $t$. For example the inequalities hold at $J=1,V=0.5,t=10^{-6}$, with the exponential-to-power ratio decreasing from $R=4$. This finishes the one-coordinate bound. Sum it before restricting to fermionic states.

Consequently no cluster can beat the pair threshold. At density $n>0$ partition a large box into squares of side about $3/\sqrt n$. At most two particles per square can be in squares containing fewer than three. A fixed fraction therefore have $s_i\gtrsim n^{3/2}$. This gives a strict positive excess per particle over $e$ at every fixed filling. Widely separated boxed singlet wave packets approach $e$ as $n\to0$. Hence a Maxwell construction from vacuum to any nonzero density cannot intervene. In contrast, the conventional nearest-neighbor model has two-body energy per particle at least $-J/2-4t$, but a fully occupied Néel patch has energy per particle tending to $-J$. For $J>8t$ it already undercuts isolated pairs. This comparison does not assume a particular numerically estimated phase boundary.

## Mobile pairs and the thermodynamic correlation prediction

For the dipolar model define $D_1=A(1-1/8)$, $D_2=A(1-2^{-3/2})$, $C_\alpha=\cos(K_\alpha/2)$. Virtual axial separation 2 and diagonal separation $\sqrt2$ give, on the even horizontal and vertical relative states, $-A$ times identity minus $t^2$ times
\[
 \begin{pmatrix}
 4C_x^2/D_1+8C_y^2/D_2 & 8 C_x C_y/D_2\\
 8 C_x C_y/D_2 & 4C_y^2/D_1+8 C_x^2/D_2
 \end{pmatrix}.
\]
Each axial excursion uses one relative hopping twice. The four diagonals each overlap both orientations with amplitude $\sqrt2 t C_\alpha$. Odd orders vanish by sublattice parity. The lower band at zero momentum has equal positive components, hence extended $s$ symmetry, a splitting $16t^2/D_2$ from the $d$ state and inverse pair mass
$M^{-1}=t^2(1/D_1+4/D_2)+O(t^4/A^3)$.
The binding scale against spinful fragments is of order $A$.

Take fixed small positive hopping, then $n_d=n/2\to0$ after the thermodynamic limit. Between two separated singlets the tail is $4V/r^3$ from the four density bonds. The exchange has zero first-order expectation and higher virtual corrections decay faster. The stability bound supplies a repulsive core in energy and forbids a lower cluster channel. At strong coupling the scattering scale $\ell=4MV\gg1$ lies in this tail. For the pure tail the decaying inward zero-energy solution is $K_0(2\sqrt{\ell/r})$, giving scattering length $a_d=e^{2\gamma_E}\ell$ by its logarithmic large-$r$ form. This is a scale estimate for composite dimers. Use their physical scattering length in the expansion.

Choose $n_d a_d^2\ll1$, $L=|\log(n_d a_d^2)|\gg1$, with the dimer chemical potential above threshold much less than the orientation splitting. This can require extremely small densities, parametrically $n\ll(t/J)^4$ at fixed $V/J$. The ordinary dilute 2D boson expansion gives
\[
 \mathcal E=ne+\frac{2\pi n_d^2}{ML}[1+o(1)],\qquad
 \rho_{\rm pair}=\frac{n_d}{M}[1+o(1)].
\]
The equation of state has positive compressibility. The tail-to-kinetic ratio at the spacing is $\ell\sqrt{n_d}\ll1$, below the strong-coupling crystal regime. Spin polarization costs pair breaking, and the projected low-energy degree of freedom is spinless. The zero-temperature depletion is $n_d/L$ to leading order by integrating $(\epsilon_k+\mu_d)/(2\sqrt{\epsilon_k(\epsilon_k+2\mu_d)})-1/2$ with $\epsilon_k=k^2/(2M)$ and $\mu_d=4\pi n_d/(ML)$. There is no infrared divergence.

Let $B_{i,\alpha}$ annihilate a normalized nearest-neighbor singlet on the positive $\alpha$ bond. Its projection onto the normalized zero-momentum dimer has amplitude $\sqrt{Z/2}$ on either orientation, $Z=1-O((t/A)^2)$ the nearest-bond probability. The predicted thermodynamic plateau for **all** $\alpha,\beta\in\{x,y\}$ is
\[
 \lim_{|i-j|\to\infty}\langle B^\dagger_{i,\alpha} B_{j,\beta}\rangle
 =\frac{Zn_d}{2}\left[1-\frac1L+o(L^{-1})\right].
\]
This establishes an enlargement in the strong-exchange direction at asymptotically low density within the dilute expansion. It does not imply a higher stiffness at experimentally typical filling, a $d$-wave region, or a nonperturbative proof of condensation for lattice fermions.
