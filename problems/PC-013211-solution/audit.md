# Audit and reproducibility

* The model-uniform estimate is disproved by a sequence. For each index the ground state is unique on the plane, the gap is strictly positive and A1 holds exactly beyond the diameter of the finite modification. Neither a common threshold scale for A1 nor a uniform gap-to-strength ratio appears among the two arguments of the proposed functions.
* Equation (2) uses endpoint entropy and is insensitive to the position of the conditioning cuts. The first example uses a growing buffer. The second works even for arbitrary subsystem shapes and for the instantaneous Markov defect. The extra radius-specific construction in Section 4 has its own explicit geometry assumption.
* For the first example the two large logarithms multiply on a rare coherent component. On the dominant component the leading projectors both vanish and the regular limiting matrices are real. This removes a possible competing term.
* For the second example all five strings have the same charge. The repetitions use ordinary binary occupation projectors at individual sites. Near-product overlap controls the rank and top eigenvalue bound for arbitrary bipartitions, including ones cutting the repetition blocks.
* The finite rectangle construction checks inputs immediately before their first use. At the legal initial clock all these tests hold simultaneously. A large final weight may make the gap small. The proof takes the rectangle finite before choosing the weight.
* The small-matrix script `python3 check_modular.py` uses NumPy to evaluate the two commutators after tracing out the exterior. For the charge example the table is before multiplying by the repetition factor $`M^2`$. The threshold in diagonalization only avoids roundoff in the unused kernel for the sample points. The analytic derivation uses exact support logarithms.

```
p   J/(p log^2)  Sigma/p  Sigma formula
1e-02  0.48776020  -0.31161262  -0.31161262
1e-04  0.46048033  -0.31161262  -0.31161262
1e-06  0.45123378  -0.31161262  -0.31161262
1e-08  0.44664333  -0.31161262  -0.31161262
1e-10  0.44390030  -0.31161262  -0.31161262
analytic limits 0.4330127018922193 -0.31161262007011525
```

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
