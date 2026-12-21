#!/usr/bin/env bash
# Build the static GitHub Pages bundle:
#   <out>/        -> fast zero-build JS/Canvas app (web/)
#   <out>/panel/  -> Pyodide/Panel app (tools/panel_app.py)
#
# Usage: tools/build_pages.sh [OUT_DIR]   (default: _site)
#
# Needs `build`, `panel` and nuosclab itself (`pip install ".[plot]"`; panel
# convert imports the app to check it) in the active environment. The pinned
# panel version decides which bokeh/panel wheels the page loads from the
# HoloViz CDN, so keep it in step with .github/workflows/pages.yml.
set -euo pipefail

repo=$(cd "$(dirname "$0")/.." && pwd)
out=$(mkdir -p "${1:-_site}" && cd "${1:-_site}" && pwd)
panel_out="$out/panel"

rm -rf "${out:?}"/*
cp -r "$repo/web"/* "$out/"

mkdir -p "$panel_out"
python -m build --wheel --outdir "$panel_out" "$repo"
wheel=$(cd "$panel_out" && ls nuosclab-*.whl)

# panel convert resolves local wheels relative to the working directory and
# packs them into <name>.resources.zip next to the page.
cd "$panel_out"
panel convert "$repo/tools/panel_app.py" \
    --to pyodide-worker \
    --out "$panel_out" \
    --title "nuosclab (Python/Panel)" \
    --requirements numpy "./$wheel"

mv panel_app.html index.html
rm -f "$wheel" .gitignore
touch "$out/.nojekyll"
echo "Built $out (JS app at /, Panel/Pyodide app at /panel/)"
