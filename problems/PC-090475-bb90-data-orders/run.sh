#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
solver="${CADICAL:-cadical}"
python3 audit.py
python3 crosscheck.py
python3 replay.py
python3 generate.py
g++ -std=c++17 -O2 check.cpp -o check
for i in 1 9 15 16 17
do
    echo "Checking shift $i"
    result=0
    "$solver" --lrat --no-binary -q "case$i.cnf" "case$i.lrat" || result=$?
    test "$result" = 20
    ./check "case$i.cnf" "case$i.lrat"
    sha256sum "case$i.cnf" "case$i.lrat"
done
head -n -1 case9.lrat > cut.lrat
rc=0
./check case9.cnf cut.lrat || rc=$?
test "$rc" = 1
echo "Truncated proof rejected, checker exit $rc"
