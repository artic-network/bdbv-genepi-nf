#!/usr/bin/env python3
"""
Branch-SNP reconstruction from IQ-TREE .state files.

Replaces raccoon's get_node_states_all_sites() + map_site_changes_to_branches()
with two engine options:

  numpy (default):
    Reads the .state file with chunked pandas, builds a nodes × sites uint8
    matrix, overlays tip sequences, then does vectorized parent-child
    comparison. ~8 s / ~120 MB peak for 1800 genomes.

  streaming (fallback):
    External merge sort of .state file → line-by-line streaming.
    ~4 min / ~50 MB peak for 1800 genomes.

Both engines produce identical, raccoon-compatible output:
branch_snps.reconstruction.csv and phylo_flags.csv with all four mutation
types (long_branch, adar, convergent_snp, reversion).

Usage:
  streaming_branch_snps.py \\
    --tree rooted.treefile \\
    --state input.state \\
    --alignment input.aln \\
    --outdir output/ \\
    [--engine numpy|streaming] \\
    [--run-adar] [--adar-window 300] [--adar-min-count 3]

Output:
  {outdir}/{prefix}.branch_snps.reconstruction.csv
  {outdir}/{prefix}.phylo_flags.csv
"""

import argparse
import csv
import os
import statistics
import subprocess
import sys
import tempfile
from collections import defaultdict

import numpy as np
import pandas as pd
import baltic as bt
from Bio import SeqIO

BASE_TO_INT = {'-': 0, 'A': 1, 'C': 2, 'G': 3, 'T': 4, 'N': 0}
INT_TO_BASE = {1: 'A', 2: 'C', 3: 'G', 4: 'T'}


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--tree", required=True, help="Rooted Newick tree file")
    p.add_argument("--state", required=True, help="IQ-TREE .state file")
    p.add_argument("--alignment", required=True, help="FASTA alignment")
    p.add_argument("--outdir", required=True, help="Output directory")
    p.add_argument("--prefix", help="Output prefix (default: alignment basename)")
    p.add_argument("--run-adar", action="store_true", help="Run ADAR detection")
    p.add_argument("--adar-window", type=int, default=300,
                   help="ADAR cluster window size (default: 300)")
    p.add_argument("--adar-min-count", type=int, default=3,
                   help="ADAR minimum T>C/A>G count in window (default: 3)")
    p.add_argument("--long-branch-sd", type=float, default=3.0,
                   help="Long branch detection threshold in SDs (default: 3.0)")
    p.add_argument("--warn-threshold", type=float, default=0.10,
                   help="Fraction of tips to trigger a warning (default: 0.10)")
    p.add_argument("--engine", choices=["numpy", "streaming"], default="numpy",
                   help="Branch SNP engine: numpy (~8s, ~120 MB) or streaming (~4 min, ~50 MB) (default: numpy)")
    p.add_argument("--tree-format", default="auto",
                   help="Tree format: newick, nexus, or auto (default: auto)")
    return p.parse_args()


# ── Tree helpers ────────────────────────────────────────────────────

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


def get_tree_info(treefile, tree_format="auto"):
    """Load tree and return parent-child map, tip set, tip heights, and root-to-tip paths."""
    my_tree = load_tree(treefile, tree_format=tree_format)

    pc_map = {}
    tips = set()
    tip_heights = {}

    root_label = None
    for k in my_tree.Objects:
        ensure_node_label(k)
        if getattr(k, "parent", None):
            ensure_node_label(k.parent)
            child = k.traits.get("label")
            parent = k.parent.traits.get("label")
            if child and parent:
                pc_map[child] = parent
        else:
            root_label = k.traits.get("label")
        if k.branchType == "leaf":
            label = k.traits.get("label")
            if label:
                tips.add(label)
                tip_heights[label] = k.height

    # Build root-to-tip paths: for each tip, list of branches (parent_child) from root to tip
    child_to_parent = pc_map
    root_to_tip_paths = {}
    for tip in tips:
        path = []
        node = tip
        while node in child_to_parent:
            parent = child_to_parent[node]
            path.append(f"{parent}_{node}")
            node = parent
        path.reverse()
        root_to_tip_paths[tip] = path

    return pc_map, tips, tip_heights, root_to_tip_paths, root_label


def get_tip_sequences(alignment_path):
    """Return dict: tip_label -> sequence string."""
    seqs = {}
    for rec in SeqIO.parse(alignment_path, "fasta"):
        seqs[rec.id] = str(rec.seq).upper()
    return seqs


# ── Streaming branch-SNP reconstruction ────────────────────────────

def sort_state_file(state_file):
    """Sort .state file by site (column 2) using external merge sort."""
    sorted_tmp = tempfile.NamedTemporaryFile(
        mode='w', suffix='.sorted_state', delete=False,
        dir=os.path.dirname(state_file) or '.'
    )
    sorted_tmp.close()

    print(f"Sorting {state_file} by site (external merge sort)...", file=sys.stderr)
    cmd = (
        f"grep -v '^#' '{state_file}' | "
        f"tail -n +2 | "
        f"sort -t'\t' -k2,2n -S 2G --parallel=4 -T '{os.path.dirname(sorted_tmp.name)}' "
        f"> '{sorted_tmp.name}'"
    )
    subprocess.run(cmd, shell=True, check=True)
    print(f"Sort complete: {sorted_tmp.name}", file=sys.stderr)
    return sorted_tmp.name


def stream_branch_snps(sorted_state_path, parent_child_map, tip_seqs, outfile,
                       root_label=None):
    """Stream through sorted state file, emitting branch SNPs.

    Also captures the root node's sequence if root_label is provided.
    Returns (n_snps, root_sequence) where root_sequence is a dict {site -> base}.
    """
    child_to_parent = parent_child_map
    n_snps = 0
    n_sites_processed = 0
    root_states = {}

    with open(outfile, "w", newline="") as fw:
        writer = csv.writer(fw)
        writer.writerow(["parent", "child", "site", "snp", "dimer"])

        current_site = None
        site_states = {}

        def flush_site(site_num, states):
            nonlocal n_snps

            # Capture root state
            if root_label and root_label in states:
                root_states[int(site_num)] = states[root_label]

            site_idx = int(site_num) - 1
            for tip_label, seq in tip_seqs.items():
                if site_idx < len(seq):
                    base = seq[site_idx]
                    if base in "ACGT":
                        states[tip_label] = base

            rows = []
            for child, parent in child_to_parent.items():
                child_base = states.get(child)
                parent_base = states.get(parent)
                if not child_base or not parent_base:
                    continue
                if child_base not in "ACGT" or parent_base not in "ACGT":
                    continue
                if child_base != parent_base:
                    snp = f"{parent_base}->{child_base}"
                    dimer = ""
                    rows.append([parent, child, site_num, snp, dimer])

            for row in rows:
                writer.writerow(row)
                n_snps += 1

        with open(sorted_state_path) as f:
            for line in f:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 3:
                    continue
                node, site, state = parts[0], parts[1], parts[2]
                if node == "Node":
                    continue

                if site != current_site:
                    if current_site is not None:
                        flush_site(current_site, site_states)
                        n_sites_processed += 1
                        if n_sites_processed % 1000 == 0:
                            print(f"  Processed {n_sites_processed} sites, {n_snps} SNPs...",
                                  file=sys.stderr)
                    current_site = site
                    site_states = {}

                if state in "ACGT":
                    site_states[node] = state

        if current_site is not None:
            flush_site(current_site, site_states)
            n_sites_processed += 1

    print(f"Done: {n_sites_processed} sites, {n_snps} branch SNPs", file=sys.stderr)
    return n_snps, root_states


# ── Numpy branch-SNP reconstruction ──────────────────────────────

def numpy_branch_snps(state_file, pc_map, alignment_path, outfile, root_label=None):
    """Build a nodes × sites matrix via chunked pandas, then vectorize comparison.

    Returns (n_snps, root_states) matching the stream_branch_snps interface.
    """
    node_set = set(pc_map.keys()) | set(pc_map.values())
    node_list = sorted(node_set)
    node_idx = {n: i for i, n in enumerate(node_list)}
    n_nodes = len(node_list)

    n_sites = 0
    for rec in SeqIO.parse(alignment_path, "fasta"):
        n_sites = len(rec.seq)
        break

    matrix = np.zeros((n_nodes, n_sites), dtype=np.uint8)

    print(f"Reading state file (chunked)...", file=sys.stderr)
    for chunk in pd.read_csv(state_file, sep='\t', comment='#',
                             usecols=['Node', 'Site', 'State'],
                             dtype={'Node': 'category', 'Site': np.int32,
                                    'State': 'category'},
                             chunksize=2_000_000):
        ni = chunk['Node'].map(node_idx).values
        si = chunk['Site'].values - 1
        sv = chunk['State'].map(BASE_TO_INT).fillna(0).astype(np.uint8).values
        valid = ~np.isnan(ni.astype(float)) & (si >= 0) & (si < n_sites) & (sv > 0)
        matrix[ni[valid].astype(np.int32), si[valid]] = sv[valid]

    # Overlay tip sequences from alignment
    np_base = np.zeros(256, dtype=np.uint8)
    for c, v in ((ord('A'), 1), (ord('C'), 2), (ord('G'), 3), (ord('T'), 4)):
        np_base[c] = v
    for rec in SeqIO.parse(alignment_path, "fasta"):
        ni = node_idx.get(rec.id)
        if ni is None:
            continue
        seq_bytes = np.frombuffer(str(rec.seq).upper().encode(), dtype=np.uint8)
        mapped = np_base[seq_bytes[:n_sites]]
        mask = mapped > 0
        matrix[ni, :len(mapped)][mask] = mapped[mask]

    # Vectorized parent-child comparison
    child_keys = [c for c in pc_map if c in node_idx and pc_map[c] in node_idx]
    ci = np.array([node_idx[c] for c in child_keys])
    pi = np.array([node_idx[pc_map[c]] for c in child_keys])

    child_states = matrix[ci]
    parent_states = matrix[pi]
    snp_mask = (child_states > 0) & (parent_states > 0) & (child_states != parent_states)
    edge_idx, site_idx = np.nonzero(snp_mask)
    n_snps = len(edge_idx)

    print(f"Writing {n_snps} branch SNPs...", file=sys.stderr)
    with open(outfile, "w", newline="") as fw:
        writer = csv.writer(fw)
        writer.writerow(["parent", "child", "site", "snp", "dimer"])
        for i in range(n_snps):
            ei, si = edge_idx[i], site_idx[i]
            p_base = INT_TO_BASE[parent_states[ei, si]]
            c_base = INT_TO_BASE[child_states[ei, si]]
            writer.writerow([pc_map[child_keys[ei]], child_keys[ei],
                             str(si + 1), f"{p_base}->{c_base}", ""])

    root_states = {}
    if root_label and root_label in node_idx:
        ri = node_idx[root_label]
        for s in range(n_sites):
            v = matrix[ri, s]
            if v > 0:
                root_states[s + 1] = INT_TO_BASE[v]

    return n_snps, root_states


# ── QC detection functions ──────────────────────────────────────────

def read_branch_snps(branch_snps_csv):
    """Read branch_snps CSV into a dict: branch -> [(site, snp, dimer), ...]."""
    branch_snp_dict = defaultdict(list)
    with open(branch_snps_csv) as f:
        reader = csv.DictReader(f)
        for row in reader:
            branch = f"{row['parent']}_{row['child']}"
            branch_snp_dict[branch].append((row['site'], row['snp'], row['dimer']))
    return branch_snp_dict


def detect_long_branches(tip_heights, sd_threshold=3.0):
    """Flag tips with root-to-tip distance > mean + sd_threshold * SD."""
    if not tip_heights:
        return {}
    heights = list(tip_heights.values())
    mean_val = statistics.mean(heights)
    std_val = statistics.pstdev(heights)
    if std_val == 0:
        return {}
    flags = {}
    for name, height in tip_heights.items():
        if height > mean_val + (sd_threshold * std_val):
            flags[name] = height
    return flags, mean_val, std_val


def detect_convergence(branch_snp_dict, parent_child_map):
    """Detect convergent SNPs: same (site, mutation) on >=2 independent branches.

    Returns list of phylo_flags rows and a dict of site -> set of branches.
    """
    snp_to_branches = defaultdict(set)
    for branch, snps in branch_snp_dict.items():
        for site, snp, dimer in snps:
            snp_to_branches[(site, snp)].add(branch)

    rows = []
    convergent_sites = {}
    for (site, snp), branches in snp_to_branches.items():
        if len(branches) > 1:
            convergent_sites[site] = branches
            for branch in branches:
                rows.append({
                    "site": site,
                    "mutation_type": "convergent_snp",
                    "present_in": branch,
                    "mask_boolean": True,
                })
    return rows, convergent_sites


def detect_reversions(branch_snp_dict, root_to_tip_paths, tips, root_states):
    """Detect reversions: a site mutated twice along a root-to-tip path.

    Returns list of phylo_flags rows and a dict of site -> set of tip names.
    """
    rows = []
    reversion_sites = defaultdict(set)

    for tip in tips:
        path = root_to_tip_paths.get(tip, [])
        snp_to_branch = {}
        path_sites = set()

        for branch in path:
            for site, snp, dimer in branch_snp_dict.get(branch, []):
                if site in path_sites:
                    reversion_sites[site].add(tip)
                    rows.append({
                        "site": site,
                        "mutation_type": "reversion",
                        "present_in": tip,
                        "mask_boolean": True,
                    })
                snp_to_branch[site] = branch
                path_sites.add(site)

    return rows, reversion_sites


def classify_snp_for_edit(snp):
    if snp in ("A->G", "T->C"):
        return "adar"
    return None


def has_adar_cluster(sites, window, min_count):
    if len(sites) < min_count:
        return False
    sites = sorted(sites)
    for i in range(len(sites) - min_count + 1):
        if sites[i + min_count - 1] - sites[i] <= window:
            return True
    return False


def detect_adar(branch_snp_dict, adar_window, adar_min_count):
    """Detect ADAR editing: T>C/A>G clusters within a sliding window on a branch."""
    adar_rows = []
    adar_sites_by_branch = defaultdict(list)

    for branch, snps in branch_snp_dict.items():
        for site, snp, dimer in snps:
            edit_type = classify_snp_for_edit(snp)
            if edit_type == "adar":
                try:
                    adar_sites_by_branch[branch].append(int(site))
                except ValueError:
                    continue

    for branch, sites in adar_sites_by_branch.items():
        if has_adar_cluster(sites, adar_window, adar_min_count):
            for site in sorted(sites):
                adar_rows.append({
                    "site": str(site),
                    "mutation_type": "adar",
                    "present_in": branch,
                    "mask_boolean": True,
                })

    return adar_rows


# ── Output ──────────────────────────────────────────────────────────

def write_phylo_flags(outfile, rows):
    """Write raccoon-compatible phylo_flags CSV, merging rows at the same (site, type)."""
    merged = {}
    order = []
    for row in rows:
        site = row["site"]
        mtype = row["mutation_type"]
        key = (site, mtype)
        if key not in merged:
            merged[key] = {
                "site": site,
                "mutation_type": mtype,
                "present_in": set(),
                "mask_boolean": False,
            }
            order.append(key)
        merged[key]["present_in"].add(row["present_in"])
        merged[key]["mask_boolean"] = merged[key]["mask_boolean"] or row["mask_boolean"]

    with open(outfile, "w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=["site", "mutation_type", "present_in", "mask_boolean"],
            lineterminator="\n"
        )
        writer.writeheader()
        for key in order:
            entry = merged[key]
            writer.writerow({
                "site": entry["site"],
                "mutation_type": entry["mutation_type"],
                "present_in": ";".join(sorted(entry["present_in"])),
                "mask_boolean": entry["mask_boolean"],
            })


# ── Main ────────────────────────────────────────────────────────────

def main():
    args = parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    prefix = args.prefix or os.path.splitext(os.path.basename(args.alignment))[0]

    # Load tree topology — parent-child map, tips, heights, root-to-tip paths
    print(f"Loading tree topology from {args.tree}...", file=sys.stderr)
    pc_map, tips, tip_heights, root_to_tip_paths, root_label = get_tree_info(
        args.tree, tree_format=args.tree_format)
    print(f"  {len(pc_map)} edges, {len(tips)} tips", file=sys.stderr)

    branch_snps_out = os.path.join(args.outdir, f"{prefix}.branch_snps.reconstruction.csv")

    if args.engine == "numpy":
        print(f"Numpy branch SNP reconstruction...", file=sys.stderr)
        n_snps, root_states = numpy_branch_snps(
            args.state, pc_map, args.alignment, branch_snps_out,
            root_label=root_label)
        print(f"Wrote {branch_snps_out}", file=sys.stderr)
    else:
        # Streaming fallback: external sort + line-by-line
        print(f"Loading alignment from {args.alignment}...", file=sys.stderr)
        tip_seqs = get_tip_sequences(args.alignment)
        print(f"  {len(tip_seqs)} sequences", file=sys.stderr)

        sorted_state = sort_state_file(args.state)
        try:
            print(f"Streaming branch SNP reconstruction...", file=sys.stderr)
            n_snps, root_states = stream_branch_snps(
                sorted_state, pc_map, tip_seqs, branch_snps_out,
                root_label=root_label)
            print(f"Wrote {branch_snps_out}", file=sys.stderr)
        finally:
            if os.path.exists(sorted_state):
                os.unlink(sorted_state)
                print(f"Cleaned up {sorted_state}", file=sys.stderr)

    # Read branch SNPs for QC checks
    branch_snp_dict = read_branch_snps(branch_snps_out)

    all_rows = []

    # Long branches (always run)
    print("Detecting long branches...", file=sys.stderr)
    lb_result = detect_long_branches(tip_heights, sd_threshold=args.long_branch_sd)
    if lb_result:
        long_branch_flags, lb_mean, lb_std = lb_result
        for tip_name in sorted(long_branch_flags):
            all_rows.append({
                "site": "",
                "mutation_type": "long_branch",
                "present_in": tip_name,
                "mask_boolean": True,
            })
        print(f"  {len(long_branch_flags)} long branch tips (>{args.long_branch_sd}σ)",
              file=sys.stderr)
    else:
        long_branch_flags, lb_mean, lb_std = {}, 0, 0

    # ADAR detection (if requested)
    if args.run_adar:
        print(f"Detecting ADAR editing (window={args.adar_window}, "
              f"min_count={args.adar_min_count})...", file=sys.stderr)
        adar_rows = detect_adar(branch_snp_dict, args.adar_window, args.adar_min_count)
        all_rows.extend(adar_rows)
        print(f"  {len(adar_rows)} ADAR-flagged sites across "
              f"{len(set(r['present_in'] for r in adar_rows))} branches", file=sys.stderr)

    # Convergent SNPs (always run)
    print("Detecting convergent SNPs...", file=sys.stderr)
    conv_rows, convergent_sites = detect_convergence(branch_snp_dict, pc_map)
    all_rows.extend(conv_rows)
    print(f"  {len(convergent_sites)} convergent sites across "
          f"{len(conv_rows)} branch occurrences", file=sys.stderr)

    # Reversions (always run)
    print("Detecting reversions...", file=sys.stderr)
    rev_rows, reversion_sites = detect_reversions(
        branch_snp_dict, root_to_tip_paths, tips, root_states)
    all_rows.extend(rev_rows)
    print(f"  {len(reversion_sites)} reversion sites across "
          f"{len(rev_rows)} tip occurrences", file=sys.stderr)

    # Count terminal branch SNPs for long branch reporting
    tip_snp_counts = {}
    for branch, snps in branch_snp_dict.items():
        parts = branch.split("_", 1)
        if len(parts) == 2:
            child = parts[1]
            if child in tips:
                tip_snp_counts[child] = len(snps)

    # Write phylo_flags
    flags_out = os.path.join(args.outdir, f"{prefix}.phylo_flags.csv")
    write_phylo_flags(flags_out, all_rows)
    print(f"Wrote {flags_out}", file=sys.stderr)

    # Summary
    n_tips = len(tips)
    print(f"\nSummary ({n_tips} tips):", file=sys.stderr)
    print(f"  Branch SNPs: {n_snps}", file=sys.stderr)
    print(f"  Long branches: {len(long_branch_flags)}", file=sys.stderr)
    if args.run_adar:
        print(f"  ADAR sites: {len(set(r['site'] for r in adar_rows))}", file=sys.stderr)
    print(f"  Convergent sites: {len(convergent_sites)}", file=sys.stderr)
    print(f"  Reversion sites: {len(reversion_sites)}", file=sys.stderr)


if __name__ == "__main__":
    main()
