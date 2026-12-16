# PC-90086 | Run and audit log

All times are UTC on 2026-12-16. OpenAI Codex ran the code in a cloud Linux environment with Python 3.12.16 and GCC 14.2.0. The [activity file](trace/activity.jsonl) is a curated transcription of selected actions and public results. The original calculations used separate invocations of each executable. The launcher automates those steps for a new full replay.

## Data verification

A graph built from sparse rows of the pinned DistQLDPC matrices supplied the initial search input. The original files were retrieved via GitHub and their SHA-256 digests checked. Each matrix has 291600 bytes. The GH-146 X witness file has 1094 bytes with SHA-256 `2cf6975d49e438e3607edc47920b0e64cb614bb6a566265272d0607f9cd935a1`. In an initial reconstruction script a parameter substitution changed the support index 504 to 540. The range check rejected it. Restoring the published index passed the kernel and rank tests. The reconstructed graph matches the original search graph byte for byte, SHA-256 `810650b58d491647406dd1b0650a29a8d4e9277e96f1f1ef5ef4799c046d0e73`. Every search used this same graph.

## Search runs

| Stage | UTC interval | Threads | Rows | Log | Per-system results |
|---|---|---:|---:|---|---|
| early | 12:08:08–12:12:28 | 4 | 14 | [timings](trace/early.log) | [aggregates](early.txt) |
| eight | 12:11:32–12:13:24 | 2 | 4 | [timings](trace/eight.log) | [364 systems](trace/eight.trace) |
| nine | 12:10:09–12:18:30 | 2 | 4 | [timings](trace/nine.log) | [124 systems](trace/nine.trace) |
| high | 12:12:29–12:17:04 | 4 | 8 | [timings](trace/high.log) | [488 systems](trace/high.trace) |

The early program uses 128-bit ordering masks throughout. A preliminary size-eight attempt with padded target sets was stopped for speed. The completed size-eight run used full target access and free four-sets, as described in [the proof](proof.md). Only completed runs supply results. For each detailed line the fields give sector and orientation, size, zero-based system index, nullity, active matches, assignments, logical trials through 33 and logical trials at 34. Parallel scheduling can permute the order of the lines.

The input and coverage checks and the [quick audit](trace/quick.txt) passed. All 30 summary rows had zero logical trials through weight 33. The audit also [rejected 240 modified transcripts](trace/negative.txt). The weight-34 control passed in its original run, with [undefined behavior sanitization](trace/positive-ub.txt) and through the [single-stage launcher](trace/positive-replay.txt). Only this control was run with sanitization.

## Reproduction commands

These commands use the distribution filenames. Run them on a working copy or use `verify.py` to place the intermediates in a temporary folder.

```sh
set -eu
python3 -IS graph.py graph540.txt witness.txt
python3 -IS check_small.py graph540.txt
python3 -IS check_high.py graph540.txt
for name in early eight nine high positive; do
    g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra "$name.cpp" -o "$name"
done
OMP_NUM_THREADS=4 ./early graph540.txt 4 7 XZ
OMP_NUM_THREADS=2 ./eight graph540.txt
OMP_NUM_THREADS=2 ./nine graph540.txt
OMP_NUM_THREADS=4 ./high graph540.txt
./positive graph540.txt witness.txt
g++ -std=c++20 -O2 -g -fopenmp -fsanitize=undefined -fno-sanitize-recover=undefined -Wall -Wextra positive.cpp -o positive-ub
./positive-ub graph540.txt witness.txt
python3 -IS verify.py --quick
python3 -IS audit_transcripts.py
python3 -IS verify.py --only positive
```
