#!/bin/sh
set -eu
cd "$(dirname "$0")"
gp=$(command -v "${1:-gp}")
for study in planes d2
do
    out=$("$gp" -f -q < "$study.gp" 2>&1)
    printf '%s\n' "$out" | diff -u "$study.txt" -
    printf '%s\n' "$out" | grep -Fx "PASS $study"
done
out=$(python3 -IB independent.py 2>&1)
printf '%s\n' "$out" | diff -u independent.txt -
printf '%s\n' "$out" | grep -Fx 'PASS independent'
