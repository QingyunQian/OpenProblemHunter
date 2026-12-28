# Work log for PC-14922

27 December 2026, UTC+8. Times are approximate.

I used pair parity to choose the drive and kept the material dynamics. On finding that the ideal negative fringe alone was insufficient I included pure loss on the output and compared against the unmonitored trial. A second integrator checks the vectorization.

See the [research record](trace/README.md) and [checks](trace/check.txt).

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9841#issuecomment-8113990882). Gives a theoretical preparation and interference measurement, keeping material damping, missed cavity jumps, finite time and readout losses. Two independent propagators and explicit loss and detuning variations are included.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.


## Scope and loss budget, 28 December 2026

[Second review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9841#issuecomment-8152066058). Partial solution in the driven, damped two-mode model. The model predicts the conditional intracavity state and the parity after extraction. I withdraw the claim of a complete device-level solution. The couplings, drive, thermal occupations, net shifts, collection and readout transmissions below are assumed inputs. No material or cavity is shown to realize them simultaneously.

The original script reproduced the published table. The independent displacement matrix elements reproduce the narrow 32 ps pass. I separated recording of escapes from subsequent extraction, tested single-port failures, and added drive, hot-bath and net-shift tests. The combined higher-Q case survived the cutoff change. OpenAI Codex assisted with the revision and verification.
