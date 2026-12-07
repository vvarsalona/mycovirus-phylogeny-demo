#!/bin/bash
# Quick test (~3 min of compute, plus environment setup): runs the full
# pipeline for ONE clade, narna_levi (6 of our viruses + 19 paper
# references = 25 sequences), and checks that the binarnavirus result is PASS.
#
#   conda activate mycoviro-phylo
#   bash quick_test.sh
#
# Needs internet access for step 07c (19 GenBank downloads).
set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")"
export CLADES=narna_levi
START=$(date +%s)

step() { echo; echo "######## $* ########"; }

step "07a  extract our RdRp/Rep proteins"
python3 scripts/07a_extract_rdrp.py

step "07c  fetch paper reference proteins from GenBank (narna_levi only)"
python3 scripts/07c_fetch_references.py

step "07d  combine ours + references into one FASTA per clade"
python3 scripts/07d_build_clade_fastas.py

step "07e  align (MAFFT) -> trim (trimAl) -> tree (IQ-TREE)"
bash scripts/07e_align_tree_local.sh > results/07_phylogeny/07e_quick_test.log 2>&1 \
  || { echo "07e failed -- see results/07_phylogeny/07e_quick_test.log"; exit 1; }
grep -E "^(=== clade|DONE|Best-fit model)" results/07_phylogeny/07e_quick_test.log || true

step "07f  root the tree and run the binarnavirus validation"
python3 scripts/07f_validate_and_report.py | tee results/07_phylogeny/validation_report.txt

step "07g  render figure"
python3 scripts/07g_render_trees.py narna_levi

echo
echo "elapsed: $(( $(date +%s) - START )) s"
if grep -q "RESULT: PASS" results/07_phylogeny/validation_report.txt; then
  echo "QUICK TEST PASSED -- compare results/07_phylogeny/figures/narna_levi.tree.png"
  echo "with example_output/narna_levi.tree.png"
else
  echo "QUICK TEST DID NOT PASS -- see results/07_phylogeny/validation_report.txt"
  exit 1
fi
