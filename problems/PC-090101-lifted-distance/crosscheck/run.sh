#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
sha256sum -c SHA256SUMS
python3 -IS check.py
case "${1:-full}" in
  quick)
    python3 -IS small/small.py --quick
    python3 -BS small/control.py
    python3 -IS mid/replay.py --quick
    python3 -IS large/replay.py --audit
    python3 -BS large/controls.py
    python3 -IS structure/replay.py --quick
    echo "Audits and controls passed. The exhaustive lower bound has not been replayed."
    ;;
  full)
    python3 -IS small/small.py
    python3 -IS mid/replay.py
    python3 -IS large/replay.py
    python3 -IS structure/replay.py
    echo "PC-90101, case 7. All exclusions replayed. d_X = d_Z = 38."
    ;;
  *) echo "Expected quick or full" >&2; exit 2 ;;
esac
