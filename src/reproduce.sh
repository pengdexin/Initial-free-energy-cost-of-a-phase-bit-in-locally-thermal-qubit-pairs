#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
for run in certificate audit rational chart_data plotdata checks volume_check; do
  python3 -B "$run.py" > "$run.txt"
done
build_tex() {
  pdflatex -interaction=nonstopmode -halt-on-error "$1.tex" > "$1-build.txt" || { grep -A8 '^!' "$1-build.txt"; exit 1; }
}
for fig in protocol boundary noise; do build_tex "$fig"; done
for doc in paper supplement; do
  build_tex "$doc"
  bibtex "$doc" > "$doc-bib.log"
  build_tex "$doc"
  build_tex "$doc"
  for _ in 1 2 3; do
    if grep -q 'Label(s) may have changed\|Rerun to get' "$doc.log"; then build_tex "$doc"; else break; fi
  done
  grep -q '^\\bibitem' "$doc.bbl"
  grep 'Output written' "$doc.log"
done
if grep -Ei 'undefined (references|citations)|on page .* undefined|multiply defined|Empty .thebibliography|Overfull|float.*stuck|plot has no coordinates|Label.s. may have changed|Missing character' {paper,supplement,protocol,boundary,noise}.log; then exit 1; fi
if command -v pdfunite >/dev/null 2>&1; then
  combined="../Initial free-energy cost of a phase bit in locally thermal qubit pairs.pdf"
  tmp="../.combined.tmp.pdf"
  pdfunite paper.pdf supplement.pdf "$tmp"
  if command -v mutool >/dev/null 2>&1; then
    mutool clean -gggg "$tmp" "$combined" >/dev/null 2>&1 || mv "$tmp" "$combined"
    rm -f "$tmp"
  else
    mv "$tmp" "$combined"
  fi
  echo "Combined PDF written to $combined"
fi
