#!/bin/bash
# Full Gaia DR4 SB1 comparison sample (all masses, dwarfs), in pieces below the 50,000-row limit. usage: gaia_sample.sh <out_dir>
H="$(cd "$(dirname "$0")" && pwd)"
run() { q="$(tr '\n' ' ' < "$H/gaia_query.sql" | sed "s/{P1}/$1/; s/{P2}/$2/; s/{SIG}/$3/")"; python "$H/../../hidden_wd/gaia_async.py" "$O/sb1_$4.csv" "$q"; }
O="$1"; for a in "0.25 1 5 a" "1.000000001 2 5 b" "2.000000001 4 10 c" "4.000000001 10 10 d"; do set -- $a; [ -s "$O/sb1_$4.csv" ] || run $1 $2 $3 $4; done
