#!/bin/sh
# Recomputes the statistics, tables and figures of the paper from the prepared inputs in input/.   usage: sh run_all.sh [python]
# Needs Python 3.11 or later with numpy, scipy and matplotlib (requirements.txt). About two minutes.
# Rows for which redistribution is restricted or permission is unclear are missing; what therefore is not recomputed stands in out/NOT_RECOMPUTED.txt and is printed at the end.
# The run ends with an error code when a recomputed entry or a table differs from reference/.
cd "$(dirname "$0")" || exit 1
PY=${1:-python3}; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 SOURCE_DATE_EPOCH=1798329600
mkdir -p out tables figures
$PY census.py > out/census.txt && $PY checks.py > out/checks.txt && $PY separate.py > out/separate.txt && $PY values.py > out/values.txt && $PY tables.py tables && $PY figures.py figures > /dev/null || exit 1
echo "done: out/, tables/, figures/"
if [ -f out/NOT_RECOMPUTED.txt ]; then echo "NOT recomputed, because rows are missing (see README):"; cat out/NOT_RECOMPUTED.txt; fi
if [ -d reference ]; then "$PY" compare.py || exit 1; fi
