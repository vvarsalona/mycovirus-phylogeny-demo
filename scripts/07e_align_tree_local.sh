#!/bin/bash
# Local (Mac or Linux) replacement for 07e_align_tree.slurm -- runs the
# clades sequentially on your own machine instead of as a Slurm array job.
#
# Optional env vars:
#   CLADES="narna_levi ssDNA"   only run these clades (default: all 9)
#   THREADS=4                   threads per clade (default: all cores)
#
# Unlike the Slurm version, this script genuinely is run from its own
# location (no job scheduler copies it elsewhere first), so resolving its
# own path via BASH_SOURCE is correct and safe here.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
mkdir -p logs

THREADS="${THREADS:-$(sysctl -n hw.ncpu 2>/dev/null || nproc)}"
echo "using ${THREADS} threads per clade"

if [ -n "${CLADES:-}" ]; then
  read -r -a CLADES <<< "$CLADES"
else
  CLADES=(mitovirus_botourmia narna_levi ssRNA_misc ssRNA_neg dsRNA_partiti dsRNA_toti_quad ssDNA hypovirus_fusarivirus endornavirus)
fi

OUT_DIR=results/07_phylogeny/trees
mkdir -p "$OUT_DIR"

for CLADE in "${CLADES[@]}"; do
  IN_FASTA="results/07_phylogeny/clades/${CLADE}.fasta"
  N_SEQ=$(grep -c ">" "$IN_FASTA" || true)
  echo "=== clade=${CLADE} n_seq=${N_SEQ} ==="

  if [ "$N_SEQ" -lt 4 ]; then
    echo "SKIP ${CLADE}: only ${N_SEQ} sequences, not enough for a meaningful bootstrap tree"
    mafft --auto "$IN_FASTA" > "${OUT_DIR}/${CLADE}.aln.fasta" 2>"${OUT_DIR}/${CLADE}.mafft.log" || true
    continue
  fi

  mafft --auto --thread "${THREADS}" "$IN_FASTA" > "${OUT_DIR}/${CLADE}.aln.fasta" 2> "${OUT_DIR}/${CLADE}.mafft.log"

  trimal -in "${OUT_DIR}/${CLADE}.aln.fasta" -out "${OUT_DIR}/${CLADE}.trim.fasta" -automated1

  # ModelFinder (-m MFP) + ultrafast bootstrap (-B 1000) + SH-aLRT (-alrt 1000)
  # -- this is a documented, acceptable deviation from the paper's own 3
  # manually-fixed substitution models; standard bootstrap would be far slower.
  iqtree -s "${OUT_DIR}/${CLADE}.trim.fasta" -m MFP -B 1000 -alrt 1000 -nt "${THREADS}" -pre "${OUT_DIR}/${CLADE}" -redo

  echo "DONE ${CLADE}"
done
