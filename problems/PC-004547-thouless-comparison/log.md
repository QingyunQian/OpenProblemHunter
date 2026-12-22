# Work record

Dates are 2026-12-20 UTC. [Start](trace/start.txt) and [selected command events](trace/development.jsonl) record part of the development. The application can record completion of a long run after later short commands. The compilation here places the main job first. SSH target and working directory details are masked. The record is a partial trajectory. OpenAI Codex assisted in literature checks, derivations, implementation, numerical tests and writing.

- 19:11–19:13. Set up same-realization measurements. Fixed the fourth-moment reduction over block and both matrix indices before the production sweep.
- 19:13–19:46. [Full diagonalization run](run.txt). While larger sizes ran, reduced completed samples to 20 groups. [First](pre.txt), [second](pre2.txt) and [third](pre3.txt) interim reports cover incomplete grids. Only the final output should be used for measurements. The ramp sensitivity printout was narrowed to the ramp statistic during development.
- 19:26 onward. The [partial spin study](https://github.com/OpenRSI-Foundation/physics-commons/issues/4385) appeared during this work. We credit its conditional cycle method and separate the new analysis of coupled conserved densities and independence within individual energy windows.
- 19:34–19:36. [Coupled matrix pilot](modes-pilot.txt) and [energy test](window.txt). The latter uses a joint sign model across windows. This motivated a new test allowing arbitrary dependence between windows of the same realization.
- 19:42–19:46. [Fresh-sample test](within.txt) and [independent numerical reconstruction](audit.txt). Computed [paired ratio pilot](ratios-pilot.txt) before the last large-size run finished.
- 19:46–19:47. [Final reduction](reduced.txt) picked up the last missing block. A local duplicate directory change in a transfer command interrupted the following replay before it started. The [complete replay](check_output.txt) was run separately. Numerical work ran on a remote CPU host.
- The scale comparison uses a positive commutator filter and conditional pole and return models. The disordered-chain estimates are finite measurements and include a loss of resolution. No extrapolated transition disorder is assigned.

Revision after review. Partial answer. Empirical within-window exclusions are confined to L=12 and W=0.6. The other comparisons do not determine an approximate independence window across sizes and disorder.
