# Checks and implementation

* **Solenoidal constraint.** The tangential eigenvalues of the Fourier weight differ by a factor two and their eigenspaces depend on the frequency. The estimate uses both the weight and its matrix inverse. The dual force retains both tangential coordinates.
* **Localization.** Analysis and synthesis each need the same half-width $`3h/2`$ in both coordinates. For the lower bound one needs only the analysis displacement from an inner test to the centers. For the upper bound one needs only the synthesis displacement from those centers. Neither step assumes that the whole operation is supported in the original polygon.
* **Mass.** Each basis function integrates to one. The $`h^2`$ in the analysis step is forced by the partition of unity. In the score, the factor is $`h`$, since the spatial kernel is homogeneous of degree $`-1`$.
* **Signs of bounds.** A restricted force space is a lower bound for the drag of a body containing its supports. Contraction on forces from the smaller body gives the other side. A polygon larger than area $`\pi`$ scales down to a valid competitor. The opposite comparison uses an outer polygon of a minimizing body.
* **Ties.** The retained band exceeds $`(640\cdot32/3+2)h`$. A grid optimum alone could miss other minimizers. Keeping the full band gives both directions of Hausdorff convergence and justifies the ordered limits.
* **Cost.** The procedure for (3)–(4) prioritizes proof of arbitrary accuracy. It is not a practical way to draw a high-resolution optimal plate. No guessed optimizer or regularity hypothesis is used.

## Reproducing the finite tests

Use Python with python-flint, NumPy and SciPy. Run `python plate.py`, then `python check_direct.py`. The first script uses 160-bit Arb balls and elementary edge integrals. It checks reflection, scaling, signs, translation, a nested example and the disk enclosure from (10), using the sharper exact basis support radius. Grid scores may overestimate the disk drag and need not be monotone because the spline supports extend beyond the centers. The second script independently integrates the original kernel on the spline autocorrelation cells by product Gauss quadrature and Duffy changes of variables at zero. This second calculation is a floating-point diagnostic. Only the first calculation uses interval arithmetic. In `checks.txt` the first line lists the NumPy, SciPy and python-flint versions respectively.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
