#!/bin/bash
# Downloads the files of files.txt into maps/raw (git-ignored), six at a time; skips what is there.
cd "$(dirname "${BASH_SOURCE[0]}")" || exit 1
one() { f="raw/$1"; [ -s "$f" ] && exit 0; mkdir -p "$(dirname "$f")"; curl -gfsSL --retry 3 --max-time 540 -o "$f.part" "$2" && mv "$f.part" "$f" || echo "FAILED $1"; }
if [ $# = 2 ]; then one "$1" "$2"; else xargs -P 6 -L 1 bash fetch_files.sh < files.txt; fi
