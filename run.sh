#!/bin/sh
set -eu
cd "$(dirname "$0")"
for p in constants edge certificate controls direct
do
    python3 -B "$p.py"
done
