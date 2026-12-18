# A bound for an RG-improved static interaction

## Model and protocol class

Use a specific effective model of the nonperturbative running in the asymptotic-safety scenario. Use the rational crossover $G(k)=G_0/(1+\omega\ell_P^2 k^2)$ in inverse-length units, with distance identification $k=\xi/r$ and $\omega\xi^2=1$. This is the simple distance prescription of the Bonanno–Reuter type with the scale coefficient fixed here, **not** a parameter-free consequence of asymptotic safety. Take the static two-body Hamiltonian to have pair potential
$$V(r)=-G_0 m_1m_2 r/(r^2+\ell_P^2).$$
This last prescription specifies the probe sector, rather than assuming every RG improvement agrees for comparable masses. We use the full crossover. Ordinary relativistic, control and environmental terms are held the same in both alternatives.

Consider two path registers, arbitrary initial correlations with local ancillas, and arbitrary common coherent controls or trace-preserving operations. The differing term is the inter-body static interaction, diagonal in positions, for positive mass distributions of totals at most $10^{-9}$ kg each, with *all* inter-body point separations at least $10^{-6}$ m throughout. This is a hard support assumption, including during splitting. Total exposure per run at most $10^4$ seconds, at most $10^{12}$ uses, even coherent. Additional apparatus with branch-dependent interactions must be included in those mass and separation budgets or is outside this class. Exclude comparisons conditioned on uncharged postselection losses by counting the entire measurement record.

## Phase and channel

For one pair element the correction is positive and bounded by
$$0\le \Delta V=\frac{G_0 m_1m_2}{r}\frac{\ell_P^2}{r^2+\ell_P^2}
\le G_0 m_1m_2\ell_P^2/r^3.$$
Integration preserves the bound. Define $b=G_0 M_1M_2 t\ell_P^2/(\hbar r_{\min}^3)$. Each branch phase correction is between $-b$ and zero and the alternating entangling phase changes by at most $2b$. For a balanced pure two-path protocol centered by local phases with parity gate $\exp(i\delta Z_1Z_2/4)$ the $Y_1Z_2$ correlator is $-\sin(\delta/2)$, so its centered shift is at most $b$. The first-order change is $-\cos(\delta/2)\Delta\delta/2$.

Even without centering the readout there is a stronger resource argument. Subtract a common scalar half the upper potential bound from the difference Hamiltonian. Duhamel's integral for the two propagators in the same control frame then bounds operator-norm error up to phase by $b/2$. Consequently the trace distance (half trace norm) between outputs including a reference is at most $b/2$ by purification. Interval subdivision, contractivity and a hybrid argument give at most $N b/2$ for the entire record over $N$ uses including adaptive controls. Thus changing the geometry to cancel the leading phase or placing the readout near a dark fringe cannot amplify the unconditional discrimination advantage beyond this budget.

## Sizes

Using SI upper bounds $G_0<6.68\,10^{-11}$, $\ell_P<1.62\,10^{-35}$ and $\hbar>1.05\,10^{-34}$ gives $b<1.68\,10^{-42}$ per use, hence record distance below $8.4\,10^{-31}$ even with the stated coherent budget. This is far below an illustrative $10^{-6}$ radian single-run phase floor. For scale, at the bounding masses and separation the ordinary static first post-Newtonian potential in canonical two-body coordinates has magnitude $G_0^2m_1m_2(m_1+m_2)/(2c^2r^2)$ at zero momenta, a fractional scale about $7.4\,10^{-31}$ of Newton versus below $2.63\,10^{-58}$ for the model correction. This PN term alone would give an order $10^{-15}$ radian branch phase over the exposure. PN split by terms is coordinate dependent and support stresses and velocities matter. The impossibility bound grants perfect subtraction of every such common background. It is conditional on the chosen model and resources and says nothing about models with larger crossover lengths.

## Regression

The script checks the conservative phase and distinguishability bounds with exact decimal rationals and the reference PN scale.
