#!/usr/bin/env bash
# Build from one committed snapshot. Do not copy the working database or .env.
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
out="${1:-dist}"
mkdir -p "$out"
if [[ -n "$(ls -A "$out")" ]]; then
    echo "Choose an empty output directory" >&2
    exit 1
fi
rev=$(git rev-parse HEAD)
git archive "$rev:web" index.html review.js style.css workflow.html | tar -x -C "$out"
git archive --format=zip --prefix=PMID-Review/ "$rev" LICENSE \
    'review/*.py' 'review/*.md' 'review/requirements*.txt' review/preview.png \
    'review/static/*.css' 'review/static/*.js' 'review/static/*.html' \
    review/templates/cycle.html > "$out/PMID-Review.zip"
touch "$out/.nojekyll"
