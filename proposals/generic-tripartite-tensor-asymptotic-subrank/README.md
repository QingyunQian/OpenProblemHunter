# Is the asymptotic subrank of a generic complex n by n by n tensor equal to n?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

## Statement

For each $n\ge3$ and a generic $T\in(\mathbb C^n)^{\otimes3}$, put $Q(T)=\max\{r:(A\otimes B\otimes C)T=\sum_{i=1}^r e_i^{\otimes3}\}$ with independent complex linear maps to $\mathbb C^r$. Group identical parties when taking powers. Is
$$\widetilde q(n)=\lim_{m\to\infty}Q(T^{\otimes m})^{1/m}=n$$
for every $n$? Generic means outside a countable union of proper algebraic subsets, so the generic ranks for all powers can be taken simultaneously by constructibility. Supermultiplicativity gives the limit.

## Best known result

The flattening bound is $n$. Single-copy generic subrank is $\lfloor\sqrt{3n-2}\rfloor$. It is below $n^{2/3}$ at 3, above it at 4 ($3^3>4^2$), and below it for $n\ge26$ by cubing the squared inequality. These are comparisons of lower bounds.

A stronger general baseline is $1+(n-1)^{2/3}$. Keep two slices on one party. Generically a simultaneous change of bases gives the pencil $I,D$ with distinct diagonal entries. Subtract the first eigenvalue times $I$ from $D$. Scale the first slice by $t$ and the first row by $t^{-1}$ to degenerate to a scalar direct sum with an entangled pair of dimension $n-1$ on the other two parties. Repeat for each distinguished party. Each normalized asymptotic spectral point takes value at least one plus the value of each corresponding pair. The product of the three pair values equals $(n-1)^2$ by square matrix multiplication, so their maximum is at least $(n-1)^{2/3}$. Apply spectral duality (arXiv:1709.07851, Remark 1.2 and Proposition 1.6). At $n=3$ use also $\widetilde q(3)\ge c_2\simeq2.68664$ from arXiv:2307.06115, Theorems 2.3 and 2.6. Single-copy geometric rank cannot upper-bound this limit in general, as the $2\times2$ multiplication tensor has geometric rank 3 and asymptotic subrank 4 (arXiv:2002.09472, Theorem 6.1 and Remark 6.3).

## Why it matters

The exponent controls how many GHZ dimensions local linear restrictions can distill from many copies of a typical tripartite pure state, without a lower bound on the success probability.

## How an answer can be checked

Prove generic $n^{m-o(m)}$ extraction for every fixed $n$, or prove a strict asymptotic deficit for some fixed generic format. A secondary milestone is an exact new value, a lower bound strictly better than all applicable baselines above or an improved scaling exponent. Uniform marginals and a single finite-copy calculation cannot establish the asymptotic upper bound required for a disproof.

## Sources

- V. Strassen, *Relative bilinear complexity and matrix multiplication*, J. Reine Angew. Math. **375/376**, 406–443 (1987), https://doi.org/10.1515/crll.1987.375-376.406.
- V. Strassen, *The asymptotic spectrum of tensors*, J. Reine Angew. Math. **384**, 102–152 (1988), https://doi.org/10.1515/crll.1988.384.102.
- V. Strassen, *Degeneration and complexity of bilinear maps: some asymptotic spectra*, J. Reine Angew. Math. **413**, 127–180 (1991), https://doi.org/10.1515/crll.1991.413.127.
- P. Bürgisser, M. Clausen, and M. A. Shokrollahi, *Algebraic Complexity Theory*, Grundlehren der mathematischen Wissenschaften **315**, Springer (1997), https://doi.org/10.1007/978-3-662-03338-8.
- P. Vrana and M. Christandl, *Entanglement distillation from Greenberger-Horne-Zeilinger shares*, Commun. Math. Phys. **352**, 621–627 (2017), https://doi.org/10.1007/s00220-017-2861-6, https://arxiv.org/abs/1603.03964.
- M. Christandl, P. Vrana, and J. Zuiddam, *Universal points in the asymptotic spectrum of tensors*, J. Amer. Math. Soc. **36**(1), 31–79 (2023), https://doi.org/10.1090/jams/996, https://arxiv.org/abs/1709.07851.
- H. Derksen, V. Makam, and J. Zuiddam, *Subrank and optimal reduction of scalar multiplications to generic tensors*, J. Lond. Math. Soc. **110**, e12963 (2024), https://doi.org/10.1112/jlms.12963, https://arxiv.org/abs/2205.15168.
- A. Blatter, J. Draisma, and F. Rupniewski, *Countably many asymptotic tensor ranks* (2022), https://arxiv.org/abs/2212.12219.
- F. Gesmundo, *Geometry of Tensors: Open problems and research directions* (April 2023), https://arxiv.org/abs/2304.10570.
- J. Briët, M. Christandl, I. Leigh, A. Shpilka, and J. Zuiddam, *Discreteness of asymptotic tensor ranks*, Discrete Analysis (2025), https://doi.org/10.19086/da.143834, https://arxiv.org/abs/2306.01718.
- B. Biaggi, C.-Y. Chang, J. Draisma, and F. Rupniewski, *Border subrank via a generalised Hilbert-Mumford criterion*, Adv. Math. **461**, 110077 (2025), https://doi.org/10.1016/j.aim.2024.110077, https://arxiv.org/abs/2402.10674.
- P. Pielasa, M. Šafránek, and A. Shatsila, *Exact values of generic subrank* (August 2024), https://arxiv.org/abs/2408.07550.
- C.-Y. Chang, F. Gesmundo, and J. Zuiddam, *Border subrank of higher order tensors and algebras* (April 2026), https://arxiv.org/abs/2604.19872.
- [The next gap in the subrank of 3-tensors](https://arxiv.org/abs/2307.06115).
- [Geometric rank of tensors and subrank of matrix multiplication](https://arxiv.org/abs/2002.09472).

## Reproduction

Codex assisted with research, reformulation and Python calibration. The accompanying checks illustrate the stated baselines and do not decide the question.

Run `python3 -B verify.py` in this directory with the dependencies imported in that file. Earlier trajectory files, where present, document the original investigation. This revision supersedes earlier claims.
