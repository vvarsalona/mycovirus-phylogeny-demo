# Mycovirus RdRp Phylogeny Demo

Build maximum-likelihood trees for newly discovered fungal viruses (mycoviruses) and
test a published evolutionary claim from:

> Ruiz-Padilla A, Rodríguez-Romero J, Gómez-Cid I, Pacifico D, Ayllón MA. 2021.
> *Novel mycoviruses discovered in the mycovirome of a necrotrophic fungus.*
> mBio 12:e03705-20. https://doi.org/10.1128/mBio.03705-20

This repository covers **one stage** of a larger project that re-ran the paper's
metatranscriptomic pipeline. That pipeline assembled RNA-seq from 29 pooled *Botrytis
cinerea* libraries and curated 91 mycoviruses. Assembly and curation are already done;
their results are provided in [`data/`](data/). Starting from those, you:

1. pick the RdRp (RNA-dependent RNA polymerase) protein from each virus,
2. download the reference proteins the paper used in its own trees,
3. align, trim and build a tree for each virus group (MAFFT → trimAl → IQ-TREE),
4. root the trees and test the paper's key claim: the four *Botrytis cinerea*
   **binarnaviruses** (BcBNV1/2/3/5) form their own clade, separate from true
   narnaviruses and from Matryoshka RNA virus 1.

**Why trees and not just BLAST?** A BLAST hit only says a sequence *resembles* something
in a database. A tree shows where it actually sits relative to known virus families. If
BcBNV1/2/3/5 did not form a separate clade, the paper's proposal of a new genus
(*Binarnavirus*) would be in doubt.

---

## Contents

- [Quick test (~10 min)](#quick-test-10-min)
- [Repository layout](#repository-layout)
- [Inputs: the data you need](#inputs-the-data-you-need)
- [Outputs](#outputs)
- [Setup](#setup)
- [Full pipeline, step by step](#full-pipeline-step-by-step)
- [Expected result and sample figure](#expected-result-and-sample-figure)
- [Runtime](#runtime)
- [Troubleshooting](#troubleshooting)

---

## Quick test (~10 min)

Runs the whole pipeline for a single virus group, `narna_levi` (25 sequences). This is
the group that contains the binarnavirus test. You need conda and an internet
connection.

```bash
git clone <this-repo-url> mycovirus-phylogeny-demo
cd mycovirus-phylogeny-demo

conda env create -f envs/mycoviro-phylo.yml     # ~5 min, one time only
conda activate mycoviro-phylo

bash quick_test.sh                              # ~2 min
```

On an Apple M-series laptop the last step takes **~105 s** and ends with:

```
RESULT: PASS -- binarnavirus clade (BcBNV1/2/3/5, plus only its known non-Botrytis
Binarnavirus-genus relatives) is cleanly separated from true narnaviruses and
Matryoshka RNA virus 1, matching the paper.
...
QUICK TEST PASSED -- compare results/07_phylogeny/figures/narna_levi.tree.png
with example_output/narna_levi.tree.png
```

Then compare your figure with [the sample figure](#expected-result-and-sample-figure).

---

## Repository layout

```
.
├── README.md
├── quick_test.sh                    # one-clade test run (narna_levi), ~2 min
├── data/                            # INPUTS (provided, read-only)
│   ├── curated_viruses.tsv
│   ├── orf_best.fasta
│   └── reference_accessions.tsv
├── scripts/                         # one script per step, run in order
│   ├── 07a_extract_rdrp.py
│   ├── 07c_fetch_references.py
│   ├── 07d_build_clade_fastas.py
│   ├── 07e_align_tree_local.sh      # Mac / Linux laptop
│   ├── 07e_align_tree.slurm         # HPC (Slurm array job, e.g. VT ARC)
│   ├── 07f_validate_and_report.py
│   └── 07g_render_trees.py          # figures
├── envs/
│   ├── mycoviro-phylo.yml           # minimal env for this demo (macOS + Linux)
│   └── mycoviro_arc_full.yml        # full pinned env from the parent project (Linux only)
├── example_output/                  # one reference narna_levi run, for comparison
└── results/                         # OUTPUTS (created when you run; git-ignored)
```

The steps start at "07" because this was stage 7 of the parent pipeline. Step 07b is
the reference accession list, which now lives at `data/reference_accessions.tsv`.

---

## Inputs: the data you need

Everything except the GenBank reference proteins is included in `data/` (~1.2 MB).

| File | What it is | Where it came from |
|---|---|---|
| `data/curated_viruses.tsv` | 106 rows = 91 viruses × their genome segments. Key columns: `virus_id` (VG0001…VG0091), `virus_name`, `segment` (`U` = unsegmented, otherwise e.g. `RNA1`, `RNA3`, `1`), `genome_type`, `rep_global_id` (the contig chosen to represent the segment), `geography` (spain_only / italy_only / shared). | Output of the parent project's curation stage (Trinity assembly → dereplication → BLAST/DIAMOND annotation → manual curation against the paper). |
| `data/orf_best.fasta` | 1,532 predicted protein sequences, one per assembled contig. Headers are `>POOL__TRINITY_contig_id`, matching `rep_global_id` above. | Longest-ORF translation of every viral contig from the same parent pipeline. |
| `data/reference_accessions.tsv` | 251 GenBank nucleotide accessions with `organism_name` and the `clade` (virus group) they belong to. | Copied by hand from the paper's tree figures (Figs 4, 5, 7, 9, 11, 12), i.e. the same reference set the authors used. |
| GenBank (downloaded) | Translated proteins for the 251 accessions above. | Fetched by step 07c with NCBI `efetch`. **Needs internet access.** |

The 9 virus groups (clades), with the paper figure each one reproduces:

| Clade | Ours | Refs | Total | Paper figure |
|---|---:|---:|---:|---|
| `mitovirus_botourmia` | 33 | 34 | 67 | Fig 4 (Mitoviridae + Botourmiaviridae) |
| `narna_levi` | 6 | 19 | 25 | Fig 5 (Narnaviridae/Leviviridae; **binarnavirus test**) |
| `ssRNA_misc` | 11 | 36 | 47 | Fig 7 (alpha-, umbra-, flexi-, tymo-like +ssRNA) |
| `ssRNA_neg` | 14 | 63 | 77 | Fig 9 (−ssRNA viruses) |
| `dsRNA_partiti` | 5 | 27 | 32 | Fig 11A (Partitiviridae + bisegmented dsRNA) |
| `dsRNA_toti_quad` | 6 | 35 | 41 | Fig 11B (Botybirnavirus / Totiviridae / Quadriviridae) |
| `ssDNA` | 3 | 37 | 40 | Fig 12C (Genomoviridae / Geminiviridae) |
| `hypovirus_fusarivirus` | 9 | 0 | 9 | none (supplementary in the paper; our sequences only) |
| `endornavirus` | 2 | 0 | 2 | none (too few sequences for a tree; alignment only) |

---

## Outputs

Everything is written under `results/07_phylogeny/`:

| Path | Made by | Contents |
|---|---|---|
| `our_rdrp_proteins.fasta` | 07a | 89 RdRp/Rep proteins, header `>VG0003\|Botrytis_cinerea_binarnavirus_1\|narna_levi` |
| `our_rdrp_meta.tsv` | 07a | which segment/contig was used per virus, protein length |
| `ref_proteins/<clade>.fasta` | 07c | downloaded reference proteins, header `>ACCESSION\|Organism\|clade\|product` |
| `fetch_references.log` | 07c | per-accession OK/FAIL and which protein was chosen |
| `clades/<clade>.fasta` | 07d | ours (`OUR__` prefix) + references (`REF__` prefix), ready to align |
| `clade_summary.tsv` | 07d | sequence counts per clade |
| `trees/<clade>.aln.fasta` | 07e | MAFFT alignment |
| `trees/<clade>.trim.fasta` | 07e | trimAl-trimmed alignment (input to IQ-TREE) |
| `trees/<clade>.treefile` | 07e | **ML tree** (Newick, unrooted), node labels = `SH-aLRT/UFBoot` |
| `trees/<clade>.iqtree` | 07e | IQ-TREE report: best-fit model, likelihood, ASCII tree |
| `trees/<clade>.contree`, `.log`, ... | 07e | bootstrap consensus tree, run log, other IQ-TREE files |
| `trees/<clade>.rooted.treefile` | 07f | rooted tree, used for the validation |
| `validation_report.txt` | `quick_test.sh` (07f output) | summary table + binarnavirus PASS/FAIL |
| `figures/<clade>.tree.{png,pdf}` | 07g | **tree figure** |

---

## Setup

You need conda ([miniforge](https://github.com/conda-forge/miniforge) recommended).

```bash
conda env create -f envs/mycoviro-phylo.yml
conda activate mycoviro-phylo
```

This installs MAFFT, trimAl, IQ-TREE, NCBI entrez-direct (`efetch`), Biopython and
matplotlib. Check them with:

```bash
mafft --version; trimal --version; iqtree --version | head -1; efetch -version
python3 -c "import Bio, matplotlib; print('biopython', Bio.__version__)"
```

Tested with MAFFT 7.526, trimAl 1.5, IQ-TREE 3.1.4, Biopython 1.88 and matplotlib 3.11
on macOS (Apple Silicon). Older IQ-TREE 2.x versions also work.

**On VT ARC:** run `module load Miniconda3` first, then use the same commands. If a
`python3` from another install (e.g. Homebrew) shadows the env's, call
`"$CONDA_PREFIX/bin/python3"` instead.

---

## Full pipeline, step by step

Run every command **from the repository root**. Each step's output is the next step's
input. To run only some clades, set `CLADES` on steps 07c and 07e, e.g.
`CLADES="narna_levi ssDNA"`. That is how `quick_test.sh` works.

### Step 1 — `07a`: extract one RdRp protein per virus

```bash
python3 scripts/07a_extract_rdrp.py
```

Each curated virus gets a single "marker" protein for tree-building: the RdRp. For the
one ssDNA virus, the replication protein (Rep) is used instead. Unsegmented viruses have
only one predicted protein, so it is used directly. The 12 segmented viruses are
different: the RdRp is not always on the longest segment, so the correct segment is
hard-coded from the paper's text. For example, *Botrytis cinerea* mycovirus 4 has its
RdRp on RNA3, not RNA1. Each virus is also assigned to one of the 9 clades.

**Expect:** `wrote 89 RdRp/Rep proteins ... skipped 2 (no clade assigned)`. The two
skipped entries (a polymycovirus and a plant cucumber mosaic virus) fall outside every
clade in the paper's figures.
**Output:** `our_rdrp_proteins.fasta`, `our_rdrp_meta.tsv`

### Step 2 — `07c`: download the paper's reference proteins

```bash
python3 scripts/07c_fetch_references.py                   # all 251, ~5 min
CLADES=narna_levi python3 scripts/07c_fetch_references.py # 19 only, ~30 s
```

Runs `efetch -db nuccore -id <ACC> -format fasta_cds_aa` for each accession. That
returns every annotated protein in the GenBank record, already translated. When a record
has more than one protein (e.g. a phage genome with coat + replicase), the script keeps
the first one whose product name matches a keyword list (RdRp → polymerase →
replicase → Rep …). If nothing matches, it keeps the longest. Requests are spaced 0.4 s
apart to stay within NCBI's rate limit.

**Needs internet**, so on an HPC run it on a login node, not inside a compute job.
**Expect:** `TOTAL ok=251 fail=0 of 251` (or `ok=19` for narna_levi).
**Output:** `ref_proteins/<clade>.fasta`, `fetch_references.log`

### Step 3 — `07d`: combine ours + references per clade

```bash
python3 scripts/07d_build_clade_fastas.py
```

Merges your proteins (prefixed `OUR__`) and the references (prefixed `REF__`) into one
FASTA per clade. The prefixes let later steps and the figure tell them apart.

**Output:** `clades/<clade>.fasta`, `clade_summary.tsv`

### Step 4 — `07e`: align, trim, build the tree

On a laptop (clades run one after another):

```bash
bash scripts/07e_align_tree_local.sh                   # all 9 clades
CLADES=narna_levi bash scripts/07e_align_tree_local.sh # one clade
THREADS=4 bash scripts/07e_align_tree_local.sh         # limit CPU use
```

On a Slurm cluster (9 clades in parallel as an array job). First edit `--account` and
`--qos` in the script header to match your allocation:

```bash
sbatch scripts/07e_align_tree.slurm      # submit from the repository root
squeue --me
```

Both scripts run the same three commands for each clade:

```bash
mafft --auto --thread $THREADS clades/$CLADE.fasta > trees/$CLADE.aln.fasta
trimal -in trees/$CLADE.aln.fasta -out trees/$CLADE.trim.fasta -automated1
iqtree -s trees/$CLADE.trim.fasta -m MFP -B 1000 -alrt 1000 -nt $THREADS -pre trees/$CLADE -redo
```

- **MAFFT `--auto`** aligns the proteins. For datasets this small it picks the accurate
  L-INS-i strategy.
- **trimAl `-automated1`** removes poorly aligned, gap-heavy columns. RdRp proteins from
  distant families share only a few conserved motifs, and keeping noisy columns hurts
  the tree.
- **IQ-TREE**: `-m MFP` runs ModelFinder to choose the best substitution model by BIC.
  `-B 1000` adds 1000 ultrafast bootstrap replicates (UFBoot) and `-alrt 1000` adds
  1000 SH-aLRT replicates. Every branch gets two support values: trust a branch when
  **SH-aLRT ≥ 80 and UFBoot ≥ 95**. (The paper fixed one model per figure by hand;
  choosing the model automatically is a deliberate change.)
- Clades with fewer than 4 sequences (`endornavirus`) are aligned but get no tree.

**Output:** `trees/<clade>.{aln.fasta,trim.fasta,treefile,iqtree,contree,log,...}`

### Step 5 — `07f`: root the trees and test the binarnavirus claim

```bash
python3 scripts/07f_validate_and_report.py
```

IQ-TREE's trees are **unrooted**. The root you see in a raw `.treefile` is an artefact
of how the file is written, so "is X a clean group?" can't be asked until the tree is
rooted. This script roots each tree the same way the paper's figure does:

| Clade | Rooted on |
|---|---|
| `narna_levi` | Leviviridae phages (MS2, GA, SP, MX1) |
| `ssRNA_misc` | Togaviridae (Chikungunya, Semliki Forest, Sindbis) |
| `ssRNA_neg` | Aspiviridae (Citrus psorosis, Lettuce ring necrosis) |
| `ssDNA` | Circoviridae |
| others | midpoint (no outside group in the reference set) |

It writes `<clade>.rooted.treefile` and then runs the test. It finds the smallest clade
that contains all four BcBNVs and checks that no Matryoshka or true-narnavirus sequence
falls inside it. Two non-*Botrytis* viruses, *Cladosporium tenuissimum* narnavirus 1 and
*Alternaria tenuissima* narnavirus 1, are **expected** inside that clade. The paper
places them in the genus *Binarnavirus* too.

**Output:** a summary table (clade, n sequences, best model, rooting) and the PASS/FAIL
report, printed to the screen.

### Step 6 — `07g`: make the figures

```bash
python3 scripts/07g_render_trees.py                    # every tree built
python3 scripts/07g_render_trees.py narna_levi         # one clade
python3 scripts/07g_render_trees.py --min-support 95   # label only strongly supported branches
```

Draws each rooted tree with matplotlib + Biopython. Your sequences are **red with a
`*`**, references are black, and branches are labelled `SH-aLRT/UFBoot` where UFBoot ≥ 70
(change this with `--min-support`). Rooting follows the same rules as step 5. To draw a
tree from another run directory, use `--trees-dir <dir> --out-dir <dir>`.

> Implementation note: when you reroot a tree in Biopython, support values on the
> branches between the old and new root end up attached to the wrong branch. The script
> stores each support value by the split of tips it describes (splits don't change when
> you reroot) and restores the values after rooting.

**Output:** `figures/<clade>.tree.png` and `.pdf`

---

## Expected result and sample figure

[`example_output/`](example_output/) holds one complete `narna_levi` run for comparison:
the input FASTA, the trimmed alignment, the IQ-TREE report, the unrooted and rooted
trees, the validation report and the figure.

![narna_levi sample tree](example_output/narna_levi.tree.png)

**What to look for:**

- The four red **Botrytis cinerea binarnaviruses** (VG0003/4/5/6) group with
  *Cladosporium tenuissimum* and *Alternaria tenuissima* narnavirus 1 in one clade with
  100/100 support. This is the *Binarnavirus* genus.
- That clade is separate from **Matryoshka RNA virus 1.1/1.2** and from the true
  narnaviruses (*S. cerevisiae* 20S/23S, *Fusarium poae* narnavirus 1, Point-Douro,
  Wilkie 2, and our own *B. cinerea* narnavirus 4, VG0036).
- The phage outgroup splits off at the root.

**Your figure will not be pixel-identical, and that is expected.** MAFFT's multithreaded
iterative refinement is not deterministic. Two runs on the *same* input can give slightly
different alignments, trimAl then keeps a different number of columns, and IQ-TREE may
choose a different model. Three runs on identical input:

| Run | Trimmed sites | Best model (BIC) | Splits differing from `example_output` | Binarnavirus test |
|---|---:|---|---:|---|
| `example_output/` | 494 | PMB+R3 | — | PASS |
| re-run 1 | 301 | Q.PFAM+I+R4 | 3 of 22 | PASS |
| re-run 2 | 837 | BLOSUM62+F+R4 | 1 of 22 | PASS |

The only differences are a few weakly supported branches deep in the tree. Every run
recovered the same 6-tip binarnavirus clade with 100/100 support. For bit-reproducible
alignments, run MAFFT single-threaded (`--thread 1`).

---

## Runtime

Measured on an Apple Silicon Mac using all cores:

| Step | narna_levi only | All 9 clades |
|---|---|---|
| Create conda env (once) | ~5 min | ~5 min |
| 07a, 07d, 07f, 07g | seconds | seconds |
| 07c fetch | ~30 s | ~5 min |
| 07e align + tree | ~1.5 min | ~15–45 min on a laptop; ~10–15 min as a Slurm array |

Per-clade IQ-TREE time grows with the number of sequences: narna_levi (25 sequences)
took 1 min 14 s, ssRNA_misc (47) 2 min 39 s, mitovirus_botourmia (67) 4 min 29 s.
ssRNA_neg (77) is the slowest.

---

## Troubleshooting

- **`efetch: command not found`**: the conda env isn't active, or `entrez-direct`
  didn't install.
- **07c reports `FAIL` lines**: usually a temporary NCBI timeout or rate limit. Re-run
  the script; it is safe to repeat. If the same accession keeps failing, check whether
  it has been replaced on ncbi.nlm.nih.gov.
- **07e fails on clade X**: read `results/07_phylogeny/trees/X.mafft.log` and `X.log`.
  `quick_test.sh` also saves its 07e output to `results/07_phylogeny/07e_quick_test.log`.
- **Slurm job fails immediately**: set `#SBATCH --account=` and `--qos=` in
  `scripts/07e_align_tree.slurm` to your own allocation (`sacctmgr show assoc user=$USER`).
  If your env isn't named `mycoviro-phylo`, submit with
  `sbatch --export=ALL,CONDA_ENV=<name> scripts/07e_align_tree.slurm`.
- **07f prints `DOES NOT MATCH`**: don't assume the pipeline is broken. Read the printed
  list of leaves in the clade. Extra *non*-Botrytis binarnavirus relatives are fine; a
  Matryoshka or true-narnavirus tip inside the clade is a real mismatch. Check first
  that 07c fetched the RdRp protein for each reference (`fetch_references.log`,
  "chose '...'"), then look at the support values on the branches involved.

---

## Questions to discuss

1. Did your binarnavirus test PASS? How strongly supported is that clade?
2. Our *B. cinerea* narnavirus 4 (VG0036) sits with the true narnaviruses and
   Heterobasidion narna-like virus 1 (VG0076) sits on a long branch of its own. What
   does a long branch mean, and how far would you trust its placement?
3. If a tree disagreed with the paper, what would you check before blaming the
   biology: the protein chosen in 07a/07c, the alignment, the trimming, or the rooting?
