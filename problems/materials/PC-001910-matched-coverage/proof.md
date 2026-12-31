# PC-1910 · Paired site-coverage effects with held-out errors of 0.090 and 0.055 eV per atom

**Partial result.** This estimates a matched association on limited support for one trained predictor per size. The sign is not resolved at either size. The experiment does not identify an independent causal effect or a general transfer guarantee.

Following the reviewer I replace the inaccurate pair model with a learned local model. The matched contrast weights each formula equally. This revision keeps the split and coverage statistic fixed.

## Data and fixed choices

Use the [JARVIS-DFT 3D snapshot](https://jarvis-tools.readthedocs.io/en/develop/_modules/jarvis/db/figshare.html) dated 12 December 2022, 75,993 OptB88vdW structures. The verifier downloads [Figshare file 38521619](https://ndownloader.figshare.com/files/38521619) or reads 38521619.zip from the directory given by JARVIS_DATA_DIR, checks its SHA-256 and extracts the JSON in memory. These are relaxed structures and their own recorded formation energies in eV/atom. Both training and test use the database's native reference convention. Multiply both the predicted per-atom value and that same row's label by its atom count to get the two totals. The absolute difference divided by count is therefore the absolute residual in the script. There is no independent assignment of DFT energy to sites. This respects the identifiability issue in [the upheld challenge](https://github.com/OpenRSI-Foundation/physics-commons/issues/4734).

## Data and split

The above data description is unchanged. The paired file train.py contains the full loading and feature code. Reduce compositions by their greatest common divisor. Permute crystals having up to four species with NumPy seed 93254. Fit prefixes of 20000 and 55000 and evaluate both on positions 55000–57499 (zero based). Use 463 test crystals with at least five elements and repeated reduced formula. There are 157 such formulas before matching. Formation energy is used only as an output label. No total energy, stability or other calculated property enters the predictor.

## Geometry and fit

Learn 24-dimensional species embeddings. For each central atom keep up to twelve nearest non-self-image-separation neighbors within 5 Å, including periodic copies with nonzero separation. Aggregate their embeddings against sixteen Gaussians centered uniformly from 1.2 to 5 Å with width .24, scale by .25, concatenate the center and feed 408 inputs to a 96–64–1 SiLU network. Average the scalar site predictions. The learned site contributions are not assumed to be physical site energies. Use the archived row ordering to break ties, one CPU thread, Torch seed 218, AdamW with initial rate .003, cosine schedule over 60 epochs, absolute loss and batches of 128. The two fits run in sequence. The reported values are from the final epoch.

## Coverage and inference

Separately form a 14-component environment from sums of random unit species embeddings (seven components, seed 5963) weighted by two radial functions centered at 1.9 and 3.0 Å, width .46 and cutoff 4 Å. Compare a site with same-species training sites using Euclidean nearest distance. Fix the threshold at the 75th percentile across development sites against the 55000 set. Recompute distances against each actual training prefix. Let p be the fraction of sites above that threshold. Split at p=.5, equality in the high group. For each reduced formula represented in both groups take the high-group mean absolute error minus its low-group mean. Bootstrap these differences by drawing formulas with replacement 50000 times (seed 728), using the 2.5 and 97.5 percentiles. Units throughout are eV/atom.

|training size|development MAE|formulas|mean|interval|median|
|---|---:|---:|---:|---|---:|
|20000|.09009|11|−.03859|[−.11416,.00678]|−.00110|
|55000|.05488|13|−.01897|[−.06256,.01429]|−.00949|

Deleting one formula at a time gives mean ranges [−.04591,−.00356] and [−.02805,−.00088]. The most influential negative differences are −.389 and −.236. This sensitivity, small matched support, and the intervals crossing zero preclude a reliable ordering. The intervals condition on the trained models and split. They omit refit variation. They also cannot be read as a paired comparison between sizes because the matched formulas change. The held-out accuracy now reaches the range highlighted by the reviewer for [Li et al., Table 1](https://arxiv.org/abs/2406.06489), with different splits. That comparison is only a scale check.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001910/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13890#issuecomment-8233765660) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/80571a7c380d3924a29d6ae0509dd5d4c611e468/problems/materials/PC-001910-matched-coverage) · [Sources and checks](README.md)
