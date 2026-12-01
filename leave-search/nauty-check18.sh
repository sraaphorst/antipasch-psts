#!/bin/sh
# Independent nauty check of the v = 18 catalogue: every design is in a
# different isomorphism class, and |Aut| agrees with the catalogue.
#
#   sh nauty-check18.sh ap18-catalogue.txt [jobs]
#
# Needs catalogue18 in the current directory and nauty's labelg and countg
# on the PATH (Homebrew: brew install nauty; Debian: nauty-labelg etc., set
# LABELG and COUNTG).
set -eu
cat_file=$1
jobs=${2:-16}
LABELG=${LABELG:-labelg}
COUNTG=${COUNTG:-countg}
work=$(mktemp -d nauty18.XXXX)
trap 'rm -rf "$work"' EXIT
grep -v '^#' "$cat_file" > "$work/all"
total=$(wc -l < "$work/all" | tr -d ' ')
per=$(( (total + jobs - 1) / jobs ))
split -l "$per" "$work/all" "$work/chunk_"
export LABELG COUNTG
# Each chunk is passed as $1 (BSD xargs limits the size of -I commands).
ls "$work"/chunk_* | xargs -P "$jobs" -n 1 sh -c '
    ./catalogue18 g6 < "$1" > "$1.g6"
    "$LABELG" -q "$1.g6" > "$1.canon"
    "$COUNTG" -V -q --a "$1.g6" | sed -n "s/.*groupsize=//p" > "$1.aut"
    awk "{print \$2}" "$1" | paste - "$1.aut" | awk "\$1 != \$2 {bad++} END {exit bad > 0}" || touch "$1.mismatch"
    rm "$1.g6"' sh
classes=$(cat "$work"/chunk_*.canon | sort -u | wc -l | tr -d ' ')
echo "designs: $total, nauty isomorphism classes: $classes"
cat "$work"/chunk_??.aut | sort -n | uniq -c | awk '{printf " %s: %s", $2, $1} END {print ""}' | sed 's/^/|Aut| counts (nauty):/'
status=0
if [ "$classes" = "$total" ]; then echo "no two designs are isomorphic"; else echo "FAIL: isomorphic designs found"; status=1; fi
if ls "$work"/*.mismatch > /dev/null 2>&1; then echo "FAIL: |Aut| differs from the catalogue"; status=1; else echo "every |Aut| agrees with the catalogue"; fi
rm -r "$work"
exit $status
