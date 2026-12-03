#!/bin/bash
# Stage 2b: PPanGGOLiN partition sensitivity analysis.
#
# The primary partition fixed the number of partitions to K = 3 and disabled
# graph smoothing (-b 0). This script re-partitions COPIES of the pan-genome
# under alternative numbers of partitions, with smoothing on and off, and with
# automatic model selection, so that the stability of the persistent / shell /
# cloud split can be assessed. The pan-genome itself is never written to.
#
# Needs a Linux environment with PPanGGOLiN on PATH. From Windows:
#   wsl.exe -d Ubuntu --exec /bin/bash #     "$PROJ/scripts/genomics/02b_partition_sensitivity.sh"
set -u
# PPanGGOLiN is installed per-user by pip; add its bin directory
PATH="$HOME/.local/bin:$PATH"
export PATH

# Repository root. Override with:
#   PROJ=/path/to/repo bash 02b_partition_sensitivity.sh
PROJ="${PROJ:-$(cd "$(dirname "$0")/../.." && pwd)}"
# Working data directory; see data/README.md.
DATA="${ECC_DATA_ROOT:-$PROJ/work}"
SRC="$DATA/output/pangenome/ppanggolin_148_results/pangenome.h5"
WORK="$DATA/intermediate/partition_sensitivity"
LOG="$DATA/logs"
mkdir -p "$WORK" "$LOG"

if [ ! -f "$SRC" ]; then
  echo "FATAL: missing $SRC" >&2
  exit 1
fi

echo "ppanggolin: $(ppanggolin --version)"
echo "mmseqs    : $(mmseqs version)"

# label | extra flags passed to `ppanggolin partition`
RUNS=(
  "K2_b0|-K 2 -b 0"
  "K3_b0|-K 3 -b 0"
  "K4_b0|-K 4 -b 0"
  "K5_b0|-K 5 -b 0"
  "K6_b0|-K 6 -b 0"
  "K3_b2.5|-K 3 -b 2.5"
  "Kauto_b0|-b 0 -Kmm 2 20"
  "Kauto_b2.5|-b 2.5 -Kmm 2 20"
)

for entry in "${RUNS[@]}"; do
  label="${entry%%|*}"
  flags="${entry#*|}"
  dest="$WORK/$label"
  if [ -f "$dest/partitions/persistent.txt" ]; then
    echo "[02b] $label already done, skipping"
    continue
  fi
  mkdir -p "$dest"
  echo "[02b] === $label : ppanggolin partition $flags --seed 42 ==="
  cp -f "$SRC" "$dest/pangenome.h5"
  if ! ppanggolin partition -p "$dest/pangenome.h5" $flags --seed 42 -c 4 -f \
        > "$LOG/partition_$label.log" 2>&1; then
    echo "[02b] FAILED $label - see $LOG/partition_$label.log" >&2
    tail -5 "$LOG/partition_$label.log" >&2
    rm -f "$dest/pangenome.h5"
    continue
  fi
  if ! ppanggolin write_pangenome -p "$dest/pangenome.h5" -o "$dest" \
        --partitions --stats -f -c 4 >> "$LOG/partition_$label.log" 2>&1; then
    echo "[02b] write_pangenome FAILED $label" >&2
    tail -5 "$LOG/partition_$label.log" >&2
  fi
  # the .h5 copies are large; keep only the exported text results
  rm -f "$dest/pangenome.h5"
  echo "[02b] $label done:"
  for f in "$dest"/partitions/*.txt; do
    [ -e "$f" ] && echo "        $(basename "$f") $(wc -l < "$f")"
  done
done
echo "[02b] ALL_PARTITION_RUNS_COMPLETE"
