# Verified Sources Used (PC-004517)

Every reference listed below was downloaded, opened, and inspected directly during this investigation:

1. **S. Bravyi, D. Browne, P. Calpin, E. Campbell, D. Gosset, and M. Howard**, *Simulation of quantum circuits by low-rank stabilizer decompositions*, Quantum **3**, 181 (2019), `https://arxiv.org/abs/1808.00128` (`https://arxiv.org/pdf/1808.00128.pdf`).
   - Verified: Definition of Clifford magic states and Proposition 2 ($\xi(|V\rangle) = F(|V\rangle)^{-1}$ for every Clifford magic state, Sec. 5.3, pp. 32–33); Theorem 4 (convex duality for stabilizer extent, Sec. 6.1, p. 37); Definition 9 (stabilizer alignment $F_m(\psi) \le F_0(\psi)$), Theorem 5 and Lemma 10 (equivalence of stabilizer alignment and multiplicativity with conjugate copy, Sec. 6.2, pp. 38–41); Lemma 11, Corollary 3 (all $n \le 3$-qubit states are stabilizer-aligned), Corollary 4 ($F_0(\psi) \ge 1/4$ implies stabilizer-aligned), Claim 2 (Haar-random non-alignment via Bell-pair witness $F_0(\psi \otimes \psi^*) \ge 2^{-n}$), and the explicit open question on p. 41 ("whether or not all Clifford magic states are stabilizer-aligned").

2. **Z.-W. Liu and A. Winter**, *Many-Body Quantum Magic*, PRX Quantum **3**, 020333 (2022), `https://journals.aps.org/prxquantum/pdf/10.1103/PRXQuantum.3.020333`.
   - Verified: Hypergraph state Boolean-function formalism $|V_f\rangle = 2^{-n/2}\sum_{x \in \mathbb{F}_2^n} (-1)^{f(x)}|x\rangle$ (Eqs. (20)–(26), p. 8) and connection between stabilizer overlap of cubic phase / third-order hypergraph states and second-order nonlinearity (distance to $\mathrm{RM}(2, n)$ inside $\mathrm{RM}(3, n)$).

3. **R. Rubboli, R. Takagi, and M. Tomamichel**, *Mixed-state additivity properties of magic monotones based on quantum relative entropies for single-qubit states and beyond*, Quantum **8**, 1492 (2024), `https://quantum-journal.org/papers/q-2024-10-04-1492/pdf/`.
   - Verified: Section 10 (pp. 23–24), Definition 13, Lemma 14, and Lemma 15 extending the stabilizer-alignment criterion to mixed states and proving alignment for single-qubit mixed states.

4. **O. Sberlo and A. Shpilka**, *On the Performance of Reed-Muller Codes with respect to Random Errors and Erasures*, `https://arxiv.org/abs/1811.12447` (`https://arxiv.org/pdf/1811.12447.pdf`).
   - Verified: Section 3.4.1 (Lemma 3.11, Corollaries 3.12–3.13, Proposition 3.14, pp. 17–18) and Appendix B (pp. 43–44) presenting the derivative-majority $\delta$-net and pairwise-independent Chebyshev decoding argument (citing Lemma 2.4 of T. Kaufman, S. Lovett, and E. Porat, *Weight Distribution and List-Decoding Size of Reed-Muller Codes*, IEEE Trans. Inf. Theory **58**(5), 2689–2696, 2012). Note that our proof gives a completely self-contained derivation of the specialized $r = 3$ bound (Lemmas 5–7) with tightened Chebyshev denominator $2^t - 1 \ge 16 \varepsilon^{-2} - 1$ and exact kernel dimension $\binom{k - r_0}{\le 3}$, requiring no external black-box theorem.

5. **A. Heimendahl, F. Montealegre-Mora, F. Vallentin, and D. Gross**, *Stabilizer extent is not multiplicative*, Quantum **5**, 400 (2021), `https://quantum-journal.org/papers/q-2021-02-24-400/pdf/`.
   - Verified: Theorem 1 (pp. 2–3) proving strict sub-multiplicativity of stabilizer extent $\xi$ for Haar-random pure states via dictionary size bounds, confirming that the Clifford magic state case remained unresolved.
