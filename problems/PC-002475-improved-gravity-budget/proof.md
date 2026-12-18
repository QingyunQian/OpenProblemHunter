# Partial Result: An adaptive discrimination bound for a running-Newton interferometer (PC-2475)

**Attribution and scope (Partial Result).** The $1/r^3$ RG-improved correction to the Newtonian potential, its asymptotic-safety matching coefficient $\omega\xi^2 = \frac{118}{15\pi} \approx 2.50404$, and its comparison against the classical first post-Newtonian (1PN) term **already appear in Bonanno and Reuter** (*Phys. Rev. D* **62**, 043008 (2000), `hep-th/0002196`, Eqs. (3.20)–(3.22)). Our contribution here is strictly the **adaptive quantum protocol-class discrimination bound** built on top of that formula, reported both explicitly as a linear function of $\omega\xi^2$ and evaluated at the Bonanno–Reuter value $\omega\xi^2 = 118/(15\pi)$.

## Model and protocol class

In the Bonanno–Reuter RG-improved static model (`hep-th/0002196`, Eqs. (3.20)–(3.22)), the running Newton coupling takes the rational crossover $G(k) = G_0 / (1 + \omega\ell_P^2 k^2)$ with distance identification $k = \xi/r$, yielding the static two-body pair potential
$$V(r) = -\frac{G_0 m_1 m_2\, r}{r^2 + \omega\xi^2 \ell_P^2}, \qquad \omega\xi^2 = \frac{118}{15\pi} \approx 2.50404.$$
*(Every bound below scales strictly linearly in $\omega\xi^2$, so alternative scale prescriptions simply rescale the numerical constants by $(\omega\xi^2)/[118/(15\pi)]$.)* Ordinary relativistic, control, and environmental terms are held identical between the two alternatives (Newton vs. RG-improved).

Consider two path registers, arbitrary initial correlations with local ancillas, and arbitrary common coherent controls or trace-preserving operations. The differing term is the inter-body static interaction, diagonal in positions, for positive mass distributions of totals at most $M_1, M_2 \le 10^{-9}\text{ kg}$ each, with *all* inter-body point separations at least $r_{\min} = 10^{-6}\text{ m}$ throughout (a hard support assumption, including during splitting). Total exposure per run is at most $t = 10^4\text{ s}$, with at most $N = 10^{12}$ uses (even coherent/adaptive). Additional apparatus with branch-dependent interactions must be included in those mass and separation budgets or is outside this class. Exclude comparisons conditioned on uncharged postselection losses by counting the entire measurement record.

## Phase and adaptive channel bound

For one pair element, the correction is positive and bounded by
$$0 \le \Delta V(r) = \frac{G_0 m_1 m_2}{r}\,\frac{\omega\xi^2 \ell_P^2}{r^2 + \omega\xi^2 \ell_P^2} \le \frac{(\omega\xi^2)\,G_0 m_1 m_2 \ell_P^2}{r^3}.$$
Integration preserves the bound. Define
$$b(\omega\xi^2) := (\omega\xi^2)\,\frac{G_0 M_1 M_2 t\,\ell_P^2}{\hbar\,r_{\min}^3}.$$
Each branch phase correction lies in $[-b(\omega\xi^2), 0]$ and the alternating entangling phase changes by at most $2b(\omega\xi^2)$. For a balanced pure two-path protocol centered by local phases with parity gate $\exp(i\delta Z_1 Z_2/4)$, the $Y_1 Z_2$ correlator is $-\sin(\delta/2)$, so its centered shift is at most $b(\omega\xi^2)$ (first-order change $-\cos(\delta/2)\Delta\delta/2$).

Subtracting a common scalar equal to half the upper potential bound from the difference Hamiltonian, Duhamel's integral for the two propagators in the same control frame bounds the operator-norm error (up to global phase) by $b(\omega\xi^2)/2$. Consequently, the trace distance (half trace norm) between outputs including any reference is at most $b(\omega\xi^2)/2$ by purification. Interval subdivision, contractivity, and a hybrid argument give at most $N b(\omega\xi^2)/2$ for the entire record over $N$ uses including arbitrary adaptive controls. Changing the geometry to cancel the leading phase or operating near a dark fringe cannot amplify the unconditional discrimination advantage beyond this budget.

## Sizes (aligned with Bonanno–Reuter Eq. (3.22), $\omega\xi^2 = 118/(15\pi)$)

Using conservative SI upper bounds $G_0 < 6.68 \times 10^{-11}$, $\ell_P < 1.62 \times 10^{-35}$, $\hbar > 1.05 \times 10^{-34}$, and $\omega\xi^2 = 118/(15\pi) < 118/(15 \times 3.14159) \approx 2.50404$:
- **Unit-coefficient baseline ($\omega\xi^2 = 1$):** $b(1) < 1.67 \times 10^{-42}\text{ rad}$ per use, $Nb(1)/2 < 8.35 \times 10^{-31}$ over $N = 10^{12}$ uses.
- **Bonanno–Reuter value ($\omega\xi^2 = 118/(15\pi) \approx 2.50404$):**
  - Per-use bound: $b < 4.19 \times 10^{-42}\text{ rad}$ ($\approx 4.2 \times 10^{-42}$);
  - Alternating entangling phase shift: $\le 2b < 8.37 \times 10^{-42}\text{ rad}$ ($\approx 8.4 \times 10^{-42}\text{ rad}$);
  - Full $10^{12}$-use adaptive record trace-distance cap: $Nb/2 < 2.10 \times 10^{-30}$ ($\approx 2.1 \times 10^{-30}$).

This lies far below an illustrative $10^{-6}\text{ rad}$ single-run phase floor. As already noted in Bonanno–Reuter Eqs. (3.20)–(3.22), the classical static first post-Newtonian (1PN) potential $G_0^2 m_1 m_2(m_1 + m_2)/(2c^2 r^2)$ at zero momenta exceeds this correction by many orders of magnitude (here fractional scale $\sim 7.4 \times 10^{-31}$ of Newton vs. $< 6.6 \times 10^{-58}$ for the Bonanno–Reuter correction, corresponding to an order $4.7 \times 10^{-15}\text{ rad}$ 1PN branch phase over $10^4\text{ s}$). Our impossibility bound grants perfect subtraction of every common relativistic background and is conditional on the Bonanno–Reuter model and stated resource limits.

## References

- A. Bonanno and M. Reuter, *Renormalization group improved black hole spacetimes*, Phys. Rev. D **62**, 043008 (2000), [arXiv:hep-th/0002196](https://arxiv.org/abs/hep-th/0002196), Eqs. (3.20)–(3.22).

## Regression

`check.py` checks the conservative phase, alternating phase, $10^{12}$-use record trace-distance cap, and reference 1PN scale with exact decimal rationals at both $\omega\xi^2 = 1$ and the conservative upper bound on $\omega\xi^2 = 118/(15\pi)$.
