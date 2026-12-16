# PC-90094 · Exact X and Z distances of the [[784,398]] GPM code

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

**Both distances equal 16.** This is a computer-assisted proof for the [fixed code](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90094) over the product of two cyclic groups of order seven. Two weight-16 logicals and two exhaustive exclusions of lighter words are included. The [earlier screen](https://kasai.ict.eng.isct.ac.jp/pair_partition_cpm_css_codes_data/distance_records/gpm_pp_j4_l16_c7c7_seed260824/distance_screen_status.json) verified an upper bound of 78 and left its target of 18 unproved.

- [Proof, fixed input and supports](proof.md)
- [Odd-row branching and pruning](exclusion.md) · [C++](bound.cpp)
- [Independent path and cycle exclusion](cycles.md) · [C++](cycles.cpp)
- [Work log](log.md) · [Activity record](trace/events.md)

## Offline replay

Use Python 3.10 or later, GCC with C++20 and OpenMP, and a Linux shell in this directory. The main replay requires no external data or Python packages. The transcripts are checked byte for byte. A successful full run ends with `PASS d_X = d_Z = d = 16`.

```sh
sha256sum -c SHA256SUMS
OMP_NUM_THREADS=2 python3 -IS verify.py > replay.txt
diff -u check_output.txt replay.txt
```

The default proof branches on an odd check row. A scalar implementation is available using `--scalar`. To use the independent path and cycle proof, run the commands below on a machine with at least 3 GiB of available RAM. This version is single threaded and stores tables of path keys. Either full replay suffices.

```sh
python3 -IS verify.py --mode cycles > independent.txt
diff -u cycles_output.txt independent.txt
```

For the input and upper bounds only use `python3 -IS verify.py --mode quick`. To additionally compare against the exact [candidate.npz](https://kasai.ict.eng.isct.ac.jp/pair_partition_cpm_css_codes_data/distance_records/gpm_pp_j4_l16_c7c7_seed260824/candidate.npz) array by array, install NumPy in the active Python environment and run `python3 -I verify.py --mode quick --source candidate.npz`. The archive is optional and must match the published SHA-256. See [#1171](https://github.com/OpenRSI-Foundation/physics-commons/issues/1171) and [#1322](https://github.com/OpenRSI-Foundation/physics-commons/issues/1322) for the original input and the filename issue.

The [construction paper](https://arxiv.org/abs/2607.14091) provides background on pair partitions. The fixed GPM arrays and their [status record](https://kasai.ict.eng.isct.ac.jp/pair_partition_cpm_css_codes_data/distance_records/gpm_pp_j4_l16_c7c7_seed260824/distance_screen_status.json) determine the instance here.

## Provenance

OpenAI GPT-6 via Codex assisted with the search, proofs, implementation, testing and writing. The [selected activity](trace/events.md) includes discovery code, commands, emitted witnesses and verification records. No complete native chat export is available. Original text and generated results are CC BY 4.0, original code Apache-2.0. No license is asserted over the external source archive.
