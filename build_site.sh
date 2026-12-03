#!/usr/bin/env bash
# Build the standalone interactive page: web/page.html with web/solver.js inlined -> index.html (for GitHub Pages).
set -euo pipefail
cd "$(dirname "$0")"
python3 - <<'PY'
page = open('web/page.html', encoding='utf-8').read()
solver = open('web/solver.js', encoding='utf-8').read()
body = page.replace('__SOLVER__', solver)
head = ('<!doctype html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n'
        '<meta name="viewport" content="width=device-width, initial-scale=1, viewport-fit=cover">\n</head>\n<body>\n')
open('index.html', 'w', encoding='utf-8').write(head + body + '\n</body>\n</html>\n')
PY
echo "wrote index.html"
