#!/bin/bash
# polite fetch of Handbook of Mineralogy sheets -> text only (2 workers)
cd MATTER/raw/hom
one(){ f="$1"; t="${f%.pdf}.txt"; [ -s "$t" ] && exit 0; p=$(mktemp /tmp/homXXXX.pdf); curl -s -m 40 "https://www.handbookofmineralogy.org/pdfs/$f" -o "$p" && pdftotext -layout "$p" "$t" 2>/dev/null; rm -f "$p"; sleep 0.15; }
export -f one
xargs -P 2 -n 1 -I{} bash -c 'one "{}"' < <(tac ../hom_list.txt)
echo done
