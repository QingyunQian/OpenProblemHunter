#!/bin/sh
# Run on a remote CPU. Supply a local clone of the cited reference repository.
set -eu
base=$(cd "$(dirname "$0")" && pwd)
repo=${1:?Provide a checkout of shiy1022/pc90483-depolarizing}
rev=32e36a3cfa630e470a7671759de48cf1d97a43eb
folder=submission/rounds/0058/history-envelope
work=$(mktemp -d)
printf 'Temporary verification directory %s\n' "$work"
git -C "$repo" show "$rev:$folder/schedule.txt" > "$work/schedule.txt"
git -C "$repo" show "$rev:$folder/endpoint.py" > "$work/endpoint.py"
cd "$work"
test "$(git hash-object schedule.txt)" = cab34aa81a7ca37edc3fc3859f3600fb75683244
test "$(git hash-object endpoint.py)" = e2dfe944404edf8d42ddc4721087a8ad728c9a65
python3 -IB endpoint.py
python3 -IB endpoint.py 1963 4070 > shi_schedule.txt
cmp schedule.txt shi_schedule.txt
wc -l shi_schedule.txt
python3 -IB "$base/check.py" > preliminary.txt
cat preliminary.txt
cmp preliminary.txt "$base/checked.txt"
python3 -IB "$base/more/check.py" > refined.txt
cat refined.txt
cmp refined.txt "$base/more/checked.txt"
echo 'Both integrations agree with the archived outputs.'
