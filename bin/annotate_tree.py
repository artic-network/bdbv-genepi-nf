#!/usr/bin/env python3
"""
Annotate a rooted tree with per-branch nucleotide mutations from IQ-TREE ASR.

Reads the branch_snps.reconstruction.csv (produced by streaming_branch_snps.py
or raccoon) and writes a Nexus tree with FigTree-style annotations on each node:

  [&nucmuts={"T7423C","T7476C"}]

Each annotation describes the mutations on the branch leading TO that node
(i.e., from parent to child).

Usage:
  annotate_tree.py \\
    --tree rooted.treefile \\
    --state input.state \\
    --alignment input.aln \\
    --output annotated.nexus

If --branch-snps is provided, uses that CSV directly instead of running
branch SNP reconstruction.
"""

import argparse
import csv
import os
import re
import sys
from collections import defaultdict

import baltic as bt
from Bio import SeqIO


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--tree", required=True, help="Rooted Newick tree file")
    p.add_argument("--state", required=True, help="IQ-TREE .state file")
    p.add_argument("--alignment", required=True, help="FASTA alignment")
    p.add_argument("--output", required=True, help="Output annotated Nexus tree")
    p.add_argument("--branch-snps", help="Pre-computed branch_snps.reconstruction.csv")
    p.add_argument("--tree-format", default="auto",
                   help="Tree format: newick, nexus, or auto (default: auto)")
    return p.parse_args()


def detect_tree_format(treefile, tree_format="auto"):
    if tree_format and tree_format != "auto":
        return tree_format
    lower = treefile.lower()
    if lower.endswith(".nex") or lower.endswith(".nexus"):
        return "nexus"
    try:
        with open(treefile) as f:
            head = f.read(200).lower()
        if "#nexus" in head or "begin trees;" in head:
            return "nexus"
    except Exception:
        pass
    return "newick"


def load_tree(treefile, tree_format="auto"):
    fmt = detect_tree_format(treefile, tree_format)
    if fmt == "nexus":
        return bt.loadNexus(treefile, absoluteTime=False)
    return bt.loadNewick(treefile, absoluteTime=False)


def ensure_node_label(node):
    label = node.traits.get("label") if hasattr(node, "traits") else None
    if not label:
        label = getattr(node, "name", None)
    if label and "/" in label:
        label = label.split("/", 1)[0]
    if label:
        node.traits["label"] = label
    return label


def read_branch_snps_by_child(branch_snps_csv):
    """Read branch_snps CSV, group mutations by child node.

    Returns dict: child_label -> list of "X1234Y" strings.
    """
    muts_by_child = defaultdict(list)
    with open(branch_snps_csv) as f:
        reader = csv.DictReader(f)
        for row in reader:
            child = row["child"]
            site = row["site"]
            snp = row["snp"]
            parent_base = snp.split("->")[0]
            child_base = snp.split("->")[1]
            muts_by_child[child].append(f"{parent_base}{site}{child_base}")
    return muts_by_child


def run_streaming_branch_snps(treefile, state_file, alignment, outdir):
    """Run streaming branch SNP reconstruction and return the CSV path."""
    import subprocess
    scripts_dir = os.path.dirname(os.path.abspath(__file__))
    streaming_script = os.path.join(scripts_dir, "streaming_branch_snps.py")
    prefix = os.path.splitext(os.path.basename(alignment))[0]
    csv_out = os.path.join(outdir, f"{prefix}.branch_snps.reconstruction.csv")

    if os.path.exists(csv_out):
        return csv_out

    cmd = [
        sys.executable, streaming_script,
        "--tree", treefile,
        "--state", state_file,
        "--alignment", alignment,
        "--outdir", outdir,
        "--prefix", prefix,
    ]
    subprocess.run(cmd, check=True)
    return csv_out


def write_annotated_nexus(treefile, muts_by_child, outfile, tree_format="auto"):
    """Write a Nexus tree with [&nucmuts={...}] annotations on each node."""
    my_tree = load_tree(treefile, tree_format=tree_format)

    for k in my_tree.Objects:
        ensure_node_label(k)
        if getattr(k, "parent", None):
            ensure_node_label(k.parent)

    def annotate_node(node):
        label = node.traits.get("label", "")
        muts = muts_by_child.get(label, [])
        if muts:
            node.traits["nucmuts"] = muts

    for k in my_tree.Objects:
        annotate_node(k)

    # Build Nexus string manually since baltic doesn't natively write annotations
    lines = []
    lines.append("#NEXUS")
    lines.append("Begin taxa;")

    tips = [k for k in my_tree.Objects if k.branchType == "leaf"]
    lines.append(f"  Dimensions ntax={len(tips)};")
    lines.append("  Taxlabels")
    for tip in tips:
        label = tip.traits.get("label", "")
        lines.append(f"    '{label}'")
    lines.append("  ;")
    lines.append("End;")
    lines.append("")
    lines.append("Begin trees;")

    newick_str = _tree_to_newick(my_tree, muts_by_child)
    lines.append(f"  tree tree_1 = [&R] {newick_str};")
    lines.append("End;")

    with open(outfile, "w") as f:
        f.write("\n".join(lines) + "\n")


def _tree_to_newick(tree, muts_by_child):
    """Convert baltic tree to Newick string with FigTree annotations."""
    root = tree.root
    if root is None:
        raise ValueError("Could not find root node")

    def recurse(node):
        label = node.traits.get("label", "")
        muts = muts_by_child.get(label, [])
        annotation = ""
        if muts:
            mut_str = ",".join(f'"{m}"' for m in sorted(muts))
            annotation = f"[&nucmuts={{{mut_str}}}]"

        kids = node.children if hasattr(node, "children") else []
        bl = node.length if hasattr(node, "length") and node.length is not None else 0.0

        if not kids:
            safe_label = f"'{label}'" if label else ""
            return f"{safe_label}{annotation}:{bl:.10f}"
        else:
            child_strs = [recurse(c) for c in kids]
            inner = ",".join(child_strs)
            if label and not label.startswith("Node"):
                safe_label = f"'{label}'"
            else:
                safe_label = label or ""
            return f"({inner}){safe_label}{annotation}:{bl:.10f}"

    return recurse(root)


def main():
    args = parse_args()

    outdir = os.path.dirname(args.output) or "."
    os.makedirs(outdir, exist_ok=True)

    if args.branch_snps and os.path.exists(args.branch_snps):
        branch_snps_csv = args.branch_snps
        print(f"Using pre-computed branch SNPs: {branch_snps_csv}", file=sys.stderr)
    else:
        print(f"Running branch SNP reconstruction...", file=sys.stderr)
        branch_snps_csv = run_streaming_branch_snps(
            args.tree, args.state, args.alignment, outdir)

    print(f"Reading branch SNPs from {branch_snps_csv}...", file=sys.stderr)
    muts_by_child = read_branch_snps_by_child(branch_snps_csv)
    n_annotated = sum(1 for v in muts_by_child.values() if v)
    n_total_muts = sum(len(v) for v in muts_by_child.values())
    print(f"  {n_total_muts} mutations across {n_annotated} branches", file=sys.stderr)

    print(f"Writing annotated Nexus tree...", file=sys.stderr)
    write_annotated_nexus(args.tree, muts_by_child, args.output,
                          tree_format=args.tree_format)
    print(f"Wrote {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
