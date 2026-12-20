#!/bin/bash
# Render the numbered chapters of the Markdown report. No files stay in
# the source tree except the finished PDF. Run from any directory.
set -o pipefail
root=$(cd "$(dirname "$0")/.." && pwd) || exit 1
scratch=$(mktemp -d) || exit 1
trap 'rm -rf -- "$scratch"' EXIT
cd "$scratch" || exit 1
sed -n '/^## How the question arose/,$p' "$root/cyclic-window-algebra.md" |
    sed -E 's/^# 1  /\\newpage\n\n# /;s/^# [0-9]+  /# /' |
    pandoc -f markdown -t latex --no-highlight -o body.tex || exit 1
cat "$root/docs/header.tex" body.tex > main.tex || exit 1
printf '%s\n' '\end{document}' >> main.tex || exit 1
for pass in 1 2; do
    xelatex -interaction=nonstopmode -halt-on-error main.tex > build.log ||
        { cat build.log >&2; exit 1; }
done
python3 "$root/docs/post.py" || exit 1
cp cyclic-window-algebra-1.3.pdf "$root/"
