# Search and verification on 17 December 2026

Times below are approximate, in UTC. [Timestamped run output](trace/timeline.jsonl) includes unsuccessful attempts. All numerical work used CPUs.

| UTC | Action and observation |
|---|---|
| 08:46–08:48 | Read the problem, record table, checker repository and Zenodo metadata. Located the public disk certificates. One attempted transfer returned HTTP 403. Retrieved the archive, checked its MD5, converted the certificates and tested the checker on the 6250 start. Read the earlier 700-charge search log, including its edge rotation and shell transfer experiments. |
| 08:48–08:49 | Examined Delaunay degrees and neighbor distances. Compiled the energy and gradient kernel for moving a patch while holding its surroundings fixed. |
| 08:49–08:50 | Tried exchanging diagonal lengths. The initial steps were too large, with escapes from the disk and overflow. Reduced the displacement scale to 0.012 times the spacing weight, tightened the gradient tolerance and reevaluated the output at the returned vector. This scan did not supply the four witnesses. |
| 08:50–08:51 | Tested four perturbations per selected edge. A 265-charge patch already passed the checker for 7500 and one of two candidates for 8750. The second 8750 candidate and the first 10000 candidate missed. |
| 08:51–08:52 | A comparison of moved points against all other charges failed because the NumPy indexing mixed selected axes. Selected the point dimension first and then broadcast the two coordinate arrays. Reran the comparisons. |
| 08:52–08:53 | Expanded to 590 and 940 moving charges. The 6250 trial at index 273 was still worse than the start at 265 and passed after expansion. The 7500 and 8750 trials improved further. Exported all three files and ran both checks. |
| 08:52–08:53 | Extended the 10000 scan to a wider band of centers and used 170 then 315 moving charges. Enlarged two promising patches to 680 and 1240. Index 414, type 2 improved slightly more than index 294, type 3. |
| 08:55–08:57 | Exported the 10000 file, ran both checks and rebuilt the search kernel in a scratch directory. Replayed all four selected paths and compared each result with the first-stage decimals byte for byte. Combined the four files and ran the original checker on the resulting JSON. |

## Commands used for the initial search stages

In a scratch directory with the binaries and input files specified in the [README](README.md), run the commands below to repeat the successful scan stages. The initial unstable version is archived separately. The saved output groups use the names hunt (initial), safe (rescaled), glide, refine, ext and large. Independent jobs were run concurrently. The short replay suffices to regenerate the selected candidates.

~~~sh
python3 examine.py
for n in 6250 7500 8750 10000
do
  python3 hunt.py "$n" 0 1
  python3 glide.py "$n"
  python3 refine.py "$n"
done
for worker in 0 1 2
do
  python3 extend.py "$worker"
done
python3 large.py 294 3
python3 large.py 414 2
~~~

The first-stage export loaded the selected 940 or 1240 output, multiplied by the binary64 expression 1 - 1.5e-15 and printed 17 digits after the decimal point. The same operation is the last step of search/replay.py. The check on each submitted decimal file uses no search code.

## Further search and a separate analytical result

The output described above became an intermediate configuration for each size. The stage-one hashes are in [initial.sha256](trace/initial.sha256). The individual checker and integer logs in the first timeline concern those intermediate files. The [second timeline](trace/extended.jsonl) records the additional computation.

| UTC | Action and observation |
|---|---|
| 08:56–08:57 | Tried localized perturbations and full relaxation on the smaller public configurations at 800, 900 and 1000. No improvement qualified. |
| 09:00–09:05 | Increased the moving patch to 1610 then 2380 around each winning center, then ran a full relaxation. For 8750 the estimated gain passed one energy unit. |
| 09:01–09:02 | Tested transfers between neighboring radial bands at 800, 900 and 1000. No additional witness. |
| 09:02–09:03 | On the first-stage 10000 file, repeated the type 3 move at trial 361 from the original scan and expanded to 2340. Its center is far from the first altered patch. |
| 09:04–09:06 | Combined displacements of the two patches. The estimated gain after relaxing all points rose from about 0.156 for one patch to 0.187 for two. |
| 09:05–09:08 | Contracted and exported the final points, checked the individual files, repeated the independent integer computation and ran the combined checker. |
| 09:02–09:11 | Reviewed the continuum estimate for the border count and the Riesz separation literature. Derived a force bound by summing the lifted potential losses on distance shells. Combined it with the virial identity, proved the angular force limit, and checked selected identities in rational arithmetic. See [the mathematical argument and sources](boundary.md). |
| 09:08–09:13 | Rebuilt the kernel from the published inputs for another replay. All four final files matched byte for byte. The replay skips the discarded single-patch full relaxation at 10000. |

The [finish script](search/finish.sh) lists the complete path through the numerical stages, including the unused single-patch comparison. The scripts small.py and radial.py under trace/ are exploratory and require their own converted smaller inputs if rerun. They do not enter the submitted results.
