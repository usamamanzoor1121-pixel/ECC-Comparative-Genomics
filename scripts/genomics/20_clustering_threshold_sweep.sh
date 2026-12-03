#!/bin/bash
# Stage 20: internally controlled MMseqs2 clustering-threshold sweep.
#
# The primary clustering used MMseqs2 at 80% identity and 80% coverage, but the
# MMseqs2 build was not recorded, so that run cannot be repeated byte for byte.
# This sweep is therefore NOT a reproduction of it: it is an internally
# controlled comparison in which every setting, the 80/80 baseline included, is
# built with one recorded MMseqs2 build, so that differences between settings
# are attributable to the settings alone.
#
# Design: one dimension varied at a time about the 80/80 baseline, every other
# parameter held constant (mode 1, defragmentation on, translation table 11,
# partitioning K = 3, beta = 0, seed 42).
#   identity sweep : 0.50 0.60 0.70 0.80 0.90 0.95   at coverage 0.80
#   coverage sweep : 0.50 0.60 0.70 0.80 0.90        at identity 0.80
#
# Each run is rebuilt from the same annotation inputs that produced the
# primary pan-genome; the primary pangenome.h5 is never read or written.
# Only the flat exports are kept, so peak disk use is one pangenome at a time.
#
# Run from Windows as:
#   wsl.exe -d Ubuntu --exec /bin/bash \
#     "$PROJ/scripts/genomics/20_clustering_threshold_sweep.sh"
set -u
# PPanGGOLiN is installed per-user by pip; add its bin directory
PATH="$HOME/.local/bin:$PATH"
export PATH

# Repository root. Override with:
#   PROJ=/path/to/repo bash 20_clustering_threshold_sweep.sh
PROJ="${PROJ:-$(cd "$(dirname "$0")/../.." && pwd)}"
# Working data directory; see data/README.md.
DATA="${ECC_DATA_ROOT:-$PROJ/work}"
ANNO="$DATA/output/pangenome/anno_148.tsv"
FASTA="$DATA/output/pangenome/fasta_148.tsv"
WORK="$DATA/intermediate/threshold_sweep"
LOG="$DATA/logs"
CPU=6
mkdir -p "$WORK" "$LOG"

[ -f "$ANNO" ] || { echo "FATAL: missing $ANNO" >&2; exit 1; }
[ -f "$FASTA" ] || { echo "FATAL: missing $FASTA" >&2; exit 1; }

{
  echo "ppanggolin_version=$(ppanggolin --version 2>&1)"
  echo "mmseqs_version=$(mmseqs version 2>&1)"
  echo "cpu=$CPU"
  echo "fixed: mode=1 defrag=on translation_table=11 partition_K=3 beta=0 seed=42"
  echo "date=$(date -Iseconds)"
} > "$WORK/sweep_provenance.txt"
cat "$WORK/sweep_provenance.txt"

# label | identity | coverage | which dimension this run varies
RUNS=(
  "id0.50_cov0.80|0.50|0.80|identity"
  "id0.60_cov0.80|0.60|0.80|identity"
  "id0.70_cov0.80|0.70|0.80|identity"
  "id0.80_cov0.80|0.80|0.80|baseline"
  "id0.90_cov0.80|0.90|0.80|identity"
  "id0.95_cov0.80|0.95|0.80|identity"
  "id0.80_cov0.50|0.80|0.50|coverage"
  "id0.80_cov0.60|0.80|0.60|coverage"
  "id0.80_cov0.70|0.80|0.70|coverage"
  "id0.80_cov0.90|0.80|0.90|coverage"
)

for entry in "${RUNS[@]}"; do
  IFS='|' read -r label ident cov dim <<< "$entry"
  dest="$WORK/$label"
  if [ -s "$dest/partitions/persistent.txt" ] && [ -s "$dest/gene_presence_absence.Rtab" ]; then
    echo "[20] $label already done, skipping"
    continue
  fi
  mkdir -p "$dest"
  echo "[20] === $label : identity=$ident coverage=$cov (varying $dim) ==="
  echo "label=$label identity=$ident coverage=$cov dimension=$dim" > "$dest/settings.txt"

  # Each run is built from the annotation inputs, not from a copy of the
  # partitioned pangenome: re-clustering an already-partitioned file leaves
  # stale partition state and PPanGGOLiN refuses to write the graph.
  ok=1
  ppanggolin annotate --anno "$ANNO" --fasta "$FASTA" -o "$dest" \
      --basename pangenome -c "$CPU" -f -d \
      > "$LOG/sweep_$label.log" 2>&1 || ok=0
  if [ "$ok" -eq 1 ]; then
    ppanggolin cluster -p "$dest/pangenome.h5" --identity "$ident" \
        --coverage "$cov" --mode 1 --translation_table 11 -c "$CPU" -f -d \
        >> "$LOG/sweep_$label.log" 2>&1 || ok=0
  fi
  if [ "$ok" -eq 1 ]; then
    ppanggolin graph -p "$dest/pangenome.h5" -f -d \
        >> "$LOG/sweep_$label.log" 2>&1 || ok=0
  fi
  if [ "$ok" -eq 1 ]; then
    ppanggolin partition -p "$dest/pangenome.h5" -K 3 -b 0 --seed 42 \
        -c "$CPU" -f -d >> "$LOG/sweep_$label.log" 2>&1 || ok=0
  fi
  if [ "$ok" -eq 1 ]; then
    ppanggolin write_pangenome -p "$dest/pangenome.h5" -o "$dest" \
        --partitions --stats --families_tsv --Rtab -f -c "$CPU" -d \
        >> "$LOG/sweep_$label.log" 2>&1 || ok=0
  fi

  rm -f "$dest/pangenome.h5"
  if [ "$ok" -eq 0 ]; then
    echo "[20] FAILED $label - see $LOG/sweep_$label.log" >&2
    tail -5 "$LOG/sweep_$label.log" >&2
    echo "FAILED" > "$dest/FAILED.txt"
    continue
  fi
  n_fam=$(wc -l < "$dest/gene_presence_absence.Rtab")
  echo "[20] $label done: $((n_fam - 1)) families; persistent=$(wc -l < "$dest/partitions/persistent.txt") shell=$(wc -l < "$dest/partitions/shell.txt") cloud=$(wc -l < "$dest/partitions/cloud.txt")"
  gzip -f "$dest/gene_families.tsv" 2>/dev/null || true
done
echo "[20] SWEEP_COMPLETE"
