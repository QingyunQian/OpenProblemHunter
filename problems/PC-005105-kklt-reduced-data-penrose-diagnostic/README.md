# PC-5105 · Finite-uplift obstruction for a shifted vacuum on a fixed BPS path

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5105) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11055#issuecomment-8160117386) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5f4e7c798ccd5736faef37dca7b9bc6cc4a8871c/problems/PC-005105-kklt-reduced-data-penrose-diagnostic)

**Partial result.** A strict barrier excludes even weak real superpotentials on a terminal interval of the path. The exclusion holds at finite uplift and has an explicit width bound.

This addresses the one-dimensional superpotential test under the stated path and shift assumptions. A failure of this test by itself does not establish a Penrose violation, a landscape-wide classification or the existence of such a path in a given compactification.

## Revision

Replaced the singular endpoint expansion with direct comparison and withdrew the overgeneral local-data and landscape claims.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3 with SymPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B barrier.py
```

[Output](verification_output.txt). Sturm counts bracket the shifted minimum and check the barrier in a polynomial example.

## Sources

- N. Engelhardt and R. Nally, Cosmic Censorship in the Landscape of SUSY-Broken AdS Vacua, https://arxiv.org/abs/2611.21722 (2026) (opened full LaTeX source, Table 1, Table 2, and Figs. 6–8).
