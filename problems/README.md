# `problems/` Directory Layout

Starting 28 December 2026, **new** solution and result directories are organized under a two-level topic layout matching the 19 canonical fields of [OpenRSI Physics Commons](https://openrsi.foundation/openrsi-physics/#commons):

```text
problems/<field-slug>/PC-0xxxxx-<slug>/
```

Topic folders are created on demand when a new entry is added.

## Legacy flat directories

All historical flat directories (`problems/PC-*/`, `problems/Problem-*/`, etc.) **remain permanently in place** so that every previously submitted Physics Commons pinned commit URL (`.../tree/<40-char-SHA>/problems/<dir>`) continues to resolve without breaking.

To browse all entries across both flat and topic-organized paths, use [INDEX.md](../INDEX.md) or the [live website](https://qingyunqian.github.io/OpenProblemHunter/).

## Canonical 19 topic folders (`<field-slug>`)

| Area | Physics Commons field | Directory (`problems/<field-slug>/`) |
| :--- | :--- | :--- |
| Universe and fundamental interactions | High-energy physics | `high-energy` |
|  | Gravitation | `gravitation` |
|  | Astrophysics | `astrophysics` |
|  | Nuclear physics | `nuclear` |
|  | Cosmology | `cosmology` |
| Quantum and microscopic | Quantum information | `quantum-information` |
|  | Quantum physics | `quantum-physics` |
|  | Optics & photonics | `optics-photonics` |
|  | Atomic & molecular | `atomic-molecular` |
| Matter and many-body | Condensed matter | `condensed-matter` |
|  | Statistical physics | `statistical` |
|  | Plasma physics | `plasma` |
|  | Soft matter | `soft-matter` |
|  | Materials | `materials` |
| Mathematical and classical | Mathematical physics | `mathematical-physics` |
|  | Fluid dynamics | `fluid-dynamics` |
|  | Nonlinear dynamics | `nonlinear-dynamics` |
| Life and interdisciplinary | Biophysics | `biophysics` |
|  | Interdisciplinary | `interdisciplinary` |

The canonical `<field-slug>` is the problem's `field` key in `commons/index.json` with underscores replaced by hyphens.
