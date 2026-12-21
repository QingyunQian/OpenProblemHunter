# Minimum entanglement cost for exact erasure correction and two finite-field Singleton attainment tests

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

## Statement

**Fixed parameters.** For integers $q\ge2,n\ge1,K>1,1\le d\le n$, minimize the nonnegative integer c. Alice holds a K-dimensional input and one half of each of c maximally entangled q-dimensional pairs. She may apply an arbitrary CPTP encoder to n transmitted qudits, discarding a local environment. Bob holds the noiseless other halves. No side communication or extra shared resource is allowed. For every known set of $d-1$ erased transmissions a decoding channel on what remains and Bob's halves must recover the input exactly, including its entanglement with a reference. This is a guaranteed distance. Declare the minimum infinite if infeasible. Put $k=\log_q K$, $\sigma=n-k-d+1$, $\Delta=2(d-1)-n+k-c$. Maximizing the guaranteed-parameter score at fixed input is equivalent to minimizing c.

**Separate linear tests.** Restrict to prime-power q and positive integral k with $K=q^k$, standard $\mathbb F_q$-linear symplectic stabilizer EA codes with no auxiliary encoder output and exact distance d. First, for each fixed $(q,k,\sigma)$ with $2\le k<\sigma$, allowing all n and c with $d=n-k+1-\sigma\ge1$, is $\Delta=B_q(k,\sigma)-2\sigma$ attained? Second, does **any** binary code in that class with $k=\sigma\ge3$ and variable n,c attain $\Delta=1$? Empty classes give negative attainment answers. Each target is independent.

## Best known result

For $r=n-d+1$, Grassl–Huber–Winter Theorem 6 requires $k\le r$. For $d-1>n/2$ also $k\le c$ and $k\le r(c+2(d-1)-n)/(3(d-1)-n)$, while below or at half erasure the usual $\Delta\le0$ applies. Their pure-code Theorem 7 assumes trivial auxiliary encoder output. Lai–Ashikhmin Theorem 6 concerns qubits. We make no unrestricted purity claim.

For the linear tests Baek–Won–Kim (arXiv:2611.32126) bound the excess by $M_q(2k)-2k$ for $k=\sigma$ and by $B_q(k,\sigma)-2\sigma$ above that defect. Here $N_q(l,e)$ is maximum length of a linear q-ary dimension-l classical code of Singleton defect at most e, $M_q(l)=N_q(l,0)$, $B_q(k,s)=2s$ below k and $B_q(k,s)=\max\{N_q(2k,s-k),2+B_q(k,s-1)\}$ thereafter. For binary $k=\sigma\ge3$ the upper excess is one. These functions are not benchmarks for noninteger k or non-field alphabets.

## Why it matters

The entanglement cost compares exact communication at fixed loss tolerance. The linear tests separately probe whether a hull bound is achievable within a specified algebraic construction.

## How an answer can be checked

For a finite minimum give an encoder and all erasure recovery proofs plus a matching lower bound. For infeasibility rule out every c. Proving $\Delta\le U$ requires $c\ge2(d-1)-n+k-U$. For each linear test certify the symplectic parameters and exact distance or exclude equality over all allowed lengths. Correction of unspecified Pauli errors through weight $\lfloor(d-1)/2\rfloor$ alone does not certify the erasure contract for even d.

## Sources

- E. M. Rains, *Nonbinary quantum codes*, IEEE Trans. Inf. Theory **45**(6), 1827–1832 (1999), https://doi.org/10.1109/18.782103.
- T. Brun, I. Devetak, and M.-H. Hsieh, *Correcting quantum errors with entanglement*, Science **314**(5798), 436–439 (2006), https://doi.org/10.1126/science.1131563.
- A. Cross, G. Smith, J. A. Smolin, and B. Zeng, *Codeword stabilized quantum codes*, 2008 IEEE International Symposium on Information Theory (ISIT), 364–368 (2008), https://doi.org/10.1109/isit.2008.4595009.
- S. Ball, *On sets of vectors of a finite vector space in which every subset of basis size is a basis*, J. Eur. Math. Soc. **14**(3), 733–748 (2012), https://doi.org/10.4171/jems/316.
- T. A. Brun, I. Devetak, and M.-H. Hsieh, *Catalytic quantum error correction*, IEEE Trans. Inf. Theory **60**(6), 3073–3089 (2014), https://doi.org/10.1109/tit.2014.2313559.
- C.-Y. Lai and A. Ashikhmin, *Linear programming bounds for entanglement-assisted quantum error-correcting codes by split weight enumerators*, IEEE Trans. Inf. Theory **64**(1), 622–639 (2018), https://doi.org/10.1109/tit.2017.2711601.
- M. Grassl, *Entanglement-assisted quantum communication beating the quantum Singleton bound*, Phys. Rev. A **103**(2), L020601 (2021), https://doi.org/10.1103/physreva.103.l020601.
- M. Grassl, F. Huber, and A. Winter, *Entropic proofs of Singleton bounds for quantum error-correcting codes*, IEEE Trans. Inf. Theory **68**(6), 3942–3950 (2022), https://doi.org/10.1109/tit.2022.3149291, https://arxiv.org/abs/2010.07902.
- Y. Yao, T. Prasad, M. Grassl, S. Jafar, and H. Sun, *Space-sharing and Singleton bounds for entanglement-assisted classical coding* (2026), https://arxiv.org/abs/2603.08563.
- J.-H. Baek, B.-S. Won, and J.-L. Kim, *Validity and maximum violation of the entanglement-assisted quantum Singleton bound for linear stabilizer codes* (2026), https://arxiv.org/abs/2611.32126.

## Reproduction

Codex assisted with research, reformulation and Python calibration. The accompanying checks illustrate the stated baselines and do not decide the question.

Run `python3 -B verify.py` in this directory with the dependencies imported in that file. Earlier trajectory files, where present, document the original investigation. This revision supersedes earlier claims.
