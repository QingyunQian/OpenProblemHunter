# PC-90155 · Incidence reduction and new square-root cases for weight-four stabilizers

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090155/) · [Proof guide](proof.md) · [Work log](log.md) · [Selected records](trace/README.md)

**Partial solution.** Assume at least one logical qubit and some commuting list of qubit Pauli generators of weight at most four. The general $O(\sqrt n)$ question remains open.

* **Unrestricted input.** At distance at least three, the very same stabilizer has a basis of weight at most four with at most **18** generators per qubit. For CSS codes the corresponding bound is **11**, with at most nine of either type. This changes neither the physical code nor its parameters.
* **CSS tradeoff.** Even with unrestricted incidence on the original CSS input, $k(\lceil\log_{10}(d/2)\rceil+\lceil\log_{10}d\rceil)\le n-k$ for $d\ge3$. Positive asymptotic rate and divergent distance cannot occur together in this class.
* **Distance.** In addition to all the cases in [#11042](https://github.com/OpenRSI-Foundation/physics-commons/issues/11042), allow arbitrarily many sites with Pauli multiplicities $(3,1,1)$ in arbitrary arrangements. Then $d=O(\sqrt n)$. Excluded sites of total incidence $E$ cost an additional $O(E)$. Other appendices treat some $(3,2,0)$ and $(2,2,1)$ cases, with the restrictions set out in the [proof guide](proof.md).
* **Example.** A connected, independent presentation of a $[[5\ell^2-1,1,\ell]]$ code has a path of $2\ell^2-2$ sites of type $(3,1,1)$. It gives linear marked rank in the specified doubled presentation.

For a shorter route into the mixed CSS result, [a separate direct proof](css-path.md) treats heavy X columns of weight three with pairwise overlap at most one. It gives the square-root bound if each such column meets at most two Z rows and each Z row meets at most two heavy columns. It puts no overlap restriction on low X columns.

The proofs are analytic. The path arguments use the block theorem of [Zhang and Cui, #2425](https://github.com/OpenRSI-Foundation/physics-commons/issues/2425). The incidence proof and the shortening argument are self-contained.

## Finite checks

Use Python 3.10 or later on a CPU, with assertions enabled and no additional packages. The following commands reproduce the individual text records.

    python3 -IB -Werror check_incidence.py
    python3 -IB -Werror sample311.py
    python3 -IB -Werror counts.py

* [Incidence output](incidence_test.txt) checks small tables, the four-check configuration, numerical inequalities and necessary conditions for excluding CSS incidence 13 and above. The four CSS equality cases at 12 are handled analytically in [css11.md](css11.md).
* [Example output](sample311.txt) checks ranks, commutation, incidences and the systematic correction test for eight odd side lengths through 31. Distance for the entire family follows from the patch and unitary argument.
* [Counting output](counts.txt) checks transition costs and numerical inequalities for the path appendices. The structural arguments behind the inequalities require the written proofs.

These checks do not constitute formal verification. The constants from the fixed graph radii are large and only yield asymptotic bounds.
