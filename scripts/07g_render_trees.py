#!/usr/bin/env python3
"""
Step 6 (optional figure): render each clade's tree to PNG + PDF.

- Our own sequences (OUR__ prefix) are drawn in red with a "*"; the paper's
  GenBank references (REF__ prefix) in black.
- Internal nodes are labelled with IQ-TREE's branch support as
  "SH-aLRT / UFBoot". Only nodes with UFBoot >= --min-support are labelled
  (default 70) to keep the figure readable.
- Trees are rooted exactly as in 07f_validate_and_report.py.

Why the support values are re-mapped: IQ-TREE writes support as a label on
each internal node of an *unrooted* tree. When Biopython re-roots a tree,
nodes on the path to the new root swap parent/child direction, and their
labels end up describing the wrong branch. A support value really belongs to
a *split* of the tips into two groups, and splits don't change when you
re-root. So we record each label by its split before rooting and look it up
again afterwards.

Usage:
    python3 scripts/07g_render_trees.py                 # every tree built
    python3 scripts/07g_render_trees.py narna_levi      # just one clade
    python3 scripts/07g_render_trees.py narna_levi \
        --trees-dir some/other/run/trees --out-dir somewhere   # another run
"""
import argparse
import importlib.util
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Bio import Phylo

ROOT = Path(__file__).resolve().parent.parent
TREES_DIR = ROOT / "results" / "07_phylogeny" / "trees"
FIG_DIR = ROOT / "results" / "07_phylogeny" / "figures"

# reuse 07f's rooting rules so the figure matches the validation exactly
_spec = importlib.util.spec_from_file_location(
    "validate", Path(__file__).resolve().parent / "07f_validate_and_report.py")
validate = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(validate)


def tip_set(clade):
    return frozenset(t.name for t in clade.get_terminals())


def record_supports(tree):
    """split (as the smaller-or-equal side's tip set) -> support label"""
    all_tips = tip_set(tree.root)
    supports = {}
    for node in tree.get_nonterminals():
        if node is tree.root or not node.name:
            continue
        side = tip_set(node)
        supports[side] = node.name
        supports[all_tips - side] = node.name
    return supports


def restore_supports(tree, supports):
    """Return {id(node): support label} for the rooted tree, and clear the
    internal-node names so Phylo.draw doesn't also print them."""
    support_of = {}
    for node in tree.get_nonterminals():
        if node is not tree.root:
            support_of[id(node)] = supports.get(tip_set(node))
        node.name = None
        node.confidence = None
    return support_of


def tip_label(name):
    parts = name.split("|")
    tag = parts[0]
    pretty = parts[1].replace("_", " ") if len(parts) > 1 else ""
    if tag.startswith("OUR__"):
        return f"* {tag[5:]} {pretty}"
    return f"{tag[5:]} {pretty}"


def support_label(name, min_ufboot):
    if not name:
        return None
    try:
        alrt, ufboot = name.split("/")
        if float(ufboot) >= min_ufboot:
            return f"{float(alrt):.0f}/{float(ufboot):.0f}"
    except ValueError:
        pass
    return None


def render(clade, min_support, trees_dir=TREES_DIR, fig_dir=FIG_DIR):
    treefile = trees_dir / f"{clade}.treefile"
    tree = Phylo.read(str(treefile), "newick")
    supports = record_supports(tree)
    rooting = validate.root_tree(clade, tree)
    support_of = restore_supports(tree, supports)
    tree.ladderize()

    for t in tree.get_terminals():
        t.name = tip_label(t.name)

    n = tree.count_terminals()
    fig = plt.figure(figsize=(13, max(6, n * 0.3)))
    ax = fig.add_subplot(1, 1, 1)
    Phylo.draw(
        tree, axes=ax, do_show=False,
        label_func=lambda c: c.name if c.is_terminal() else None,  # full names, no "..."
        label_colors=lambda lbl: "red" if lbl.startswith("*") else "black",
        branch_labels=lambda c: support_label(support_of.get(id(c)), min_support),
    )
    for txt in ax.texts:
        txt.set_fontsize(8)
    if rooting.startswith("rooted on outgroup"):
        og = sorted({name.split("|")[1].replace("_", " ") for name in
                     rooting.split(": ", 1)[1].strip("[]").replace("'", "").split(", ")})
        rooting = "rooted on outgroup: " + ", ".join(og)
    ax.set_title(f"{clade}  ({n} sequences; red * = this study; "
                 f"branch labels = SH-aLRT/UFBoot, shown where UFBoot >= {min_support:g})\n{rooting}",
                 fontsize=9, loc="left", wrap=True)
    ax.set_ylabel("")
    ax.set_yticks([])
    ax.set_xlabel("substitutions per site")
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()

    fig_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(fig_dir / f"{clade}.tree.{ext}", dpi=200)
    plt.close(fig)
    print(f"rendered {clade} -> {fig_dir}/{clade}.tree.{{png,pdf}}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("clades", nargs="*", help="clade names (default: all with a .treefile)")
    ap.add_argument("--min-support", type=float, default=70,
                    help="only label nodes with UFBoot >= this (default 70)")
    ap.add_argument("--trees-dir", type=Path, default=TREES_DIR,
                    help="folder holding <clade>.treefile (default: results/07_phylogeny/trees)")
    ap.add_argument("--out-dir", type=Path, default=FIG_DIR,
                    help="where to write figures (default: results/07_phylogeny/figures)")
    args = ap.parse_args()

    clades = args.clades or sorted(p.name.removesuffix(".treefile")
                                   for p in args.trees_dir.glob("*.treefile")
                                   if not p.name.endswith(".rooted.treefile"))
    if not clades:
        raise SystemExit(f"no .treefile found in {args.trees_dir} -- run step 07e first")
    for clade in clades:
        render(clade, args.min_support, args.trees_dir, args.out_dir)


if __name__ == "__main__":
    main()
