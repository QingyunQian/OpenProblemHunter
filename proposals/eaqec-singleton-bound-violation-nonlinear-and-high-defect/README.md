# Minimum entanglement cost for exact erasure correction and a high-defect Singleton attainment question

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

## Statement

**Fixed parameters.** For integers $q\ge2,n\ge1,K>1,1\le d\le n$, minimize the nonnegative integer c. Alice holds a K-dimensional input and one half of each of c maximally entangled q-dimensional pairs. She may apply an arbitrary CPTP encoder to n transmitted qudits, discarding a local environment. Bob holds the noiseless other halves. No side communication or extra shared resource is allowed. For every known set of $d-1$ erased transmissions a decoding channel on what remains and Bob's halves must recover the input exactly, including its entanglement with a reference. This is a guaranteed distance. Declare the minimum infinite if infeasible. Put $k=\log_q K$, $\sigma=n-k-d+1$, $\Delta=2(d-1)-n+k-c$. Maximizing the guaranteed-parameter score at fixed input is equivalent to minimizing c.

Determine the minimum $c_{\min}(q,n,K,d)$ under these rules.

**Separate linear attainment question.** Fix a prime power $q$ and integers $2\le k<\sigma$. Set $K=q^k$. Now restrict to standard $\mathbb F_q$-linear symplectic stabilizer entanglement-assisted codes with trivial auxiliary encoder output. Allow the length $n$ and pair count $c$ to vary and require **exact** distance $d=n-k+1-\sigma\ge1$. For which such triples $(q,k,\sigma)$ is the Baek–Won–Kim upper bound
$$
\Delta=B_q(k,\sigma)-2\sigma
$$
attained? Equivalently the required pair count at a candidate length is $c=n-k-B_q(k,\sigma)$, by substitution in $\Delta$. Empty classes give a negative answer. This question is independent of the general channel optimization above.

## Best known result

For $r=n-d+1$, Grassl–Huber–Winter Theorem 6 requires $k\le r$. For $d-1>n/2$ also $k\le c$ and $k\le r(c+2(d-1)-n)/(3(d-1)-n)$, while below or at half erasure the usual $\Delta\le0$ applies. Their pure-code Theorem 7 assumes trivial auxiliary encoder output. Lai–Ashikhmin Theorem 6 concerns qubits. We make no unrestricted purity claim.

For the separate linear question use Baek–Won–Kim, Theorem 5. Let $N_q(\ell,e)$ be the largest length of a linear $q$-ary classical code of dimension $\ell$ and Singleton defect at most $e$. For integer $s\ge0$ define
$$
 B_q(k,s)=
 \begin{cases}
  2s & s<k,\\
  \max\{N_q(2k,s-k),\ 2+B_q(k,s-1)\} & s\ge k .
 \end{cases}
$$
The bound is $\Delta\le B_q(k,\sigma)-2\sigma$. The recursion uses the boundary $s=k$, but the attainment question concerns only $\sigma>k\ge2$. The $k=1$ case is treated in their Corollary 18 and Proposition 19. The recursive bound is specific to the stated linear model.

The former binary boundary test has been removed in light of the [reviewer's all-length argument](https://github.com/OpenRSI-Foundation/physics-commons/issues/3875#issuecomment-7913944245). There is no remaining request to settle that boundary case.

## Why it matters

The first question asks how many entangled pairs must be supplied to correct known erasures exactly. The second asks when an upper bound on the symplectic hull can be attained under a linear encoding restriction.

## How an answer can be checked

For the general minimum, give an encoder with perfect recovery for each erasure set and a matching lower bound on $c$, or prove infeasibility for every $c$. A claim $\Delta\le U$ requires $c\ge2(d-1)-n+k-U$. Correction of unknown Pauli errors through weight $\lfloor(d-1)/2\rfloor$ alone does not certify the erasure condition for even $d$.

For the linear question, specify the fixed triple with $2\le k<\sigma$. A positive instance needs a symplectic construction with certified parameters, exact distance and equality to the stated bound. A negative instance must exclude equality at every allowed length. A full classification must cover every such triple.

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

Run python3 -B verify.py with assertions enabled. Checks 1–4 use known examples outside the target class to illustrate conventions and assumptions. Check 5 tests the change of variables for the remaining strict high-defect question. It does not determine the classical extremal function or certify existence.

Codex assisted with research, reformulation and Python calibration. The accompanying checks illustrate the stated baselines and do not decide the question.

The original trajectory describes an earlier version. This statement and the current checks supersede it.
