# Work log

The starting point was the 17-row cell constraint from the proposal. A global Gram estimate loses the distinction between a column with two saturated symbol counts and a column with three positive excesses. We tested local trace estimates, then used unnormalized class sums so that 17 copies of each symbol cancel in every other block. The exceptional case with two zero excesses supplies the entire block. The smallest trace bound in the enumeration occurs at excesses 7,1,0. A second implementation counts words directly and enumerates residual symbol triples, independently checking both numerical steps.

The accompanying events file records final command executions. This log summarizes the preceding work. Neither is a full session export. Codex assisted with the analysis, writing and verification.
