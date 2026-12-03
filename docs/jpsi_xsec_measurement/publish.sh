#!/bin/bash
# Build the J/psi cross-section measurement note and publish it to OneDrive.
#
#     bash docs/jpsi_xsec_measurement/publish.sh
#
# Run AFTER committing (git describe goes into the README).
# Override the destination with ONEDRIVE_TOPIC=<dir>.  The repo is the source
# of truth; never edit the OneDrive copy; no .git is ever copied.
set -euo pipefail
export PATH=/Library/TeX/texbin:$PATH

SRC="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DEST="${ONEDRIVE_TOPIC:-$HOME/OneDrive/Work/2026_Jpsi_xsec_measurement}"
NAME=jpsi_xsec_measurement
[ -d "$DEST" ] || mkdir -p "$DEST"

# Byte-reproducible build: a fixed epoch makes the PDF depend on the .tex alone.
export FORCE_SOURCE_DATE=1
export SOURCE_DATE_EPOCH=1764720000   # 2026-12-03, the note's date

( cd "$SRC" && pdflatex -interaction=nonstopmode -halt-on-error "$NAME.tex" >/dev/null \
            && pdflatex -interaction=nonstopmode -halt-on-error "$NAME.tex" >/dev/null ) \
  || { echo "pdflatex failed, see $SRC/$NAME.log" >&2; exit 1; }
rm -f "$SRC"/$NAME.{aux,log,out,toc}

PAGES=$(pdfinfo "$SRC/$NAME.pdf" 2>/dev/null | awk '/^Pages:/{print $2}')
PAGES=${PAGES:-?}

cp "$SRC/$NAME.tex" "$SRC/$NAME.pdf" "$SRC"/*.pdf "$SRC/make_bins_fig.py" "$DEST/"

{
  echo "# Measurement of the J/psi near-threshold cross section (CLAS12 RG-A, FT)"
  echo
  echo "Published: $(date '+%Y-%m-%d %H:%M')"
  echo "Commit:    $(cd "$SRC" && git describe --tags --always --dirty 2>/dev/null || echo '?')"
  echo "Branch:    $(cd "$SRC" && git rev-parse --abbrev-ref HEAD 2>/dev/null || echo '?')"
  echo "Source:    github.com/vkubarovsky/exclurad_py, docs/jpsi_xsec_measurement/ (do not edit here)"
  echo
  echo "- $NAME.pdf  -- the note, $PAGES pages"
  echo "- $NAME.tex  -- its source; bins_wq2.pdf, flux_vs_q2.pdf -- its figures"
  echo
  echo "Contents: the four publication figures of M. Tenorio's AN (Figs. 37-40) and"
  echo "their bins; data sets; the osg_mariana_lund MC (3 pools x 3 arms, 9 slices);"
  echo "how to combine background currents (add) and periods (luminosity weights);"
  echo "road map data -> sigma_obs -> C_RC -> sigma_Born (Form A) -> sigma_gamma*;"
  echo "cross-checks; open items for M. Tenorio."
  echo
  echo "Status: procedure; waits for the OSG GEMC output."
} > "$DEST/README.md"

echo "published -> $DEST"
