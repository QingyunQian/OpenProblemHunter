# Can a simple-spectrum connected graph have an average mixing matrix of nonnegative rank n?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

## Statement

Does there exist a connected simple undirected unweighted graph on some $n\ge3$ vertices with **simple adjacency spectrum** such that its continuous-time quantum walk has average mixing matrix $M$ of nonnegative rank $n$?
$$M_{ij}=\lim_{T\to\infty}T^{-1}\int_0^T |(e^{-itA})_{ij}|^2\,dt=\sum_\lambda (E_\lambda)_{ij}^2,$$
where $E_\lambda$ are the real spectral projectors. Nonnegative rank is the smallest inner dimension of a factorization $M=UV$ with real entrywise nonnegative rectangular factors.

## Best known result

For simple spectrum take $B_{ij}=v_j(i)^2$ for real orthonormal eigenvectors. Then $M=BB^\top$ is completely positive, so ordinary rank $\le\operatorname{rank}_+M\le\operatorname{cp-rank}M\le n$ in this class. Yet $B\lambda=\operatorname{diag}A=0$ with a nonzero vector of eigenvalues, so ordinary rank is at most $n-1$. The issue is whether the nonnegative factorization can always be shortened. This specializes the question of Coutinho and Guo (§4.1). A complete graph on at least three vertices attains ordinary rank $n$ but has a repeated eigenvalue.

For comparison, Liu's rank-two example (Theorem 2, Eq. 3) cannot witness a rank gap. A positive semidefinite entrywise nonnegative rank-two Gram matrix admits planar vectors in a common closed quadrant after rotation, since all pairwise angles are at most a right angle. Its nonnegative and completely positive ranks are both two. Its completely positive semidefinite rank, defined using Gram products $\operatorname{Tr}(X_iX_j)$ of positive semidefinite matrices without trace normalization, is also two by diagonal embedding and ordinary rank greater than one. No other conic rank is a target here.

## Why it matters

For a stochastic mixing matrix, normalizing the rows of a nonnegative right factor and absorbing their sums on the left gives a classical latent-state simulation. The question asks whether all n intermediate labels can be necessary even when a linear dependence is guaranteed.

## How an answer can be checked

An affirmative certificate gives an adjacency matrix, proves connectedness and spectral simplicity, determines M exactly, and rules out inner dimension n−1 with nonnegative factors. A negative answer must give a size at most n−1 factorization for every graph in the stated class. Numerical factorization failures and ordinary rank alone are insufficient. The finite examples illustrate the distinction.

## Sources

- A. Berman and N. Shaked-Monderer, *Completely Positive Matrices*, World Scientific (2003), https://doi.org/10.1142/5273.
- C. Godsil, *Average mixing of continuous quantum walks*, J. Combin. Theory Ser. A **120**(7), 1649–1662 (2013), https://doi.org/10.1016/j.jcta.2013.05.006, https://arxiv.org/abs/1103.2578.
- M. Laurent and T. Piovesan, *Conic approach to quantum graph parameters using linear optimization over the completely positive semidefinite cone*, SIAM J. Optim. **25**(4), 2461–2493 (2015), https://doi.org/10.1137/14097865X, https://arxiv.org/abs/1312.6643.
- H. Fawzi, J. Gouveia, P. A. Parrilo, R. Z. Robinson, and R. R. Thomas, *Positive semidefinite rank*, Math. Program. **153**(1), 133–177 (2015), https://doi.org/10.1007/s10107-015-0922-1, https://arxiv.org/abs/1407.4095.
- S. Burgdorf, M. Laurent, and T. Piovesan, *On the closure of the completely positive semidefinite cone and linear approximations to quantum colorings* (2015), https://arxiv.org/abs/1502.02842.
- G. Coutinho, C. Godsil, K. Guo, and H. Zhan, *A new perspective on the average mixing matrix*, Electron. J. Combin. **25**(4), P4.14 (2018), https://doi.org/10.37236/7867, https://arxiv.org/abs/1709.03591.
- C. Godsil, K. Guo, and M. Sobchuk, *Diagonal entries of the average mixing matrix* (2019), https://arxiv.org/abs/1910.02039.
- G. Coutinho and K. Guo, *Selected Open Problems in Continuous-Time Quantum Walks* (April 2024), https://arxiv.org/abs/2404.02236 (Section 4.1, Open Problems 4.2, 4.3, 4.4, and 4.5).
- Liu, Polynomial-size graphs with perfect state transfer and graphs with rank-two average mixing, [DOI 10.5281/zenodo.24995075](https://doi.org/10.5281/zenodo.24995075).

## Reproduction

Codex assisted with research, reformulation and Python calibration. The accompanying checks illustrate the stated baselines and do not decide the question.

Run `python3 -B verify.py` in this directory with the dependencies imported in that file. Earlier trajectory files, where present, document the original investigation. This revision supersedes earlier claims.
