#!/usr/bin/env bash
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
dir=$(mktemp -d)
cd "$dir"
for id in 4795 4796; do
    curl -fsSL "https://qarena.ai/a/$id.json" -o "$id.json"
done
for group in sigma216x3 sigma360x3; do
    curl -fsSL "https://qarena.ai/instances/crystalsu3/$group.json" -o "$group.json"
done
sha256sum -c <<'DIGEST'
ff51cd24bdcfc7aeccdbaa372541405064a10c3e146544a468e69be5299218bc  4795.json
fb89c9d161fd61f377bf2b379256a8e24f07c3e0ff72d8eae482ec9914d7672d  4796.json
8b119cb5e456d4fd1b51d823ea26eb41de00ea48af0dc4f608b9c9a66feb1e2d  sigma216x3.json
21344f875a079c3ebf9599381bce5b0b7964f648f61ececfa86ff45f22573ce1  sigma360x3.json
DIGEST
python3 -B "$src/build.py" .
cmp order648.json "$src/order648.json"
cmp order1080.json "$src/order1080.json"
python3 -B -u "$src/verify.py" .
