# Search log for PC-90185

17 December 2026, UTC. [Run records](trace/README.md) preserve the original program outputs, including unsuccessful trials.

| Time (approx.) | Work and outcome |
|---|---|
| 07:34–07:44 | Built a CPU energy and gradient kernel, tried the proposal's 500-point spiral baseline and ring starts at 600. Basin hopping, shell rotations and defect moves gave matches. Kept the 600-point state as a source of inner points. |
| 07:44–07:50 | Built 700-point states from concentric outer shells and a core. Tried several randomized and geometric replacements of the core. Relaxation after defect moves produced best341.txt. Even after another relaxation the certified upper bound was 356599.684738573, above the target. |
| 07:56–07:57 | Scanned Delaunay edge rotations and transfers across selected radial ranks from best341.txt. Worker 2, local index 39, moved a charge across rank 518. Energy estimate 356599.6542128185. |
| 07:57–07:58 | Repeated the scan from batch2.txt with a larger central neighborhood and edge displacement. Worker 1, local index 38, crossed rank 316 and reached 356599.6031237964. Worker 0 also found an improvement. |
| 08:00–08:01 | Verified the new basin and polished the lower of the two trial energies. Converted to fixed-point coordinates. The original checker certified 356599.603004625. |
| 08:02–08:05 | Wrote a separate integer verifier for the submitted file. Checked it on two CPU hosts, checked the original checker output again and extracted a two-transfer replay. |

## Longer search

Start in a scratch copy of search/ after compiling the force kernel as in the [README](README.md). The 600-point input is included. These commands give the selected path through the search. The worker argument partitions each final scan by taking every fourth trial.

~~~sh
python3 seven.py 303 38
cp best303.txt init303.txt
python3 sevenkick.py 320 217 130 init303.txt
python3 randomcore.py 334
cp best334.txt seed334.txt
python3 sevenkick.py 341 217 105 seed334.txt
for s in 0 1 2 3; do python3 flip17.py "$s"; done
for s in 0 1 2 3; do python3 flipB.py "$s"; done
python3 polish.py
python3 -IS exact.py polished.txt
~~~

The two winning transfers have combined trial indices 158 and 153, counting from zero. The two scans list 133 and 152 edge trials before the shell trials, respectively. Each tested rank uses four angles in each of two directions. The numerical search objective includes a wall penalty. The reported energy is computed separately for the unpenalized Coulomb problem.
