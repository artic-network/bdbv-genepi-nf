// Tree annotated with the mutations on each branch (FigTree-style Nexus). annotate_tree.py gets the branch SNPs
// by running the numpy engine of streaming_branch_snps.py on the ancestral-state file, which reads that file
// in chunks, so memory use stays small however large the file is.
process annotate_tree {

  input:
    tuple path(alignment), path(treefile), path(statefile)
    val prefix

  output:
    path "${prefix}.annotated.nexus"

  script:
    """
    export MPLCONFIGDIR=\$PWD/.mpl
    annotate_tree.py --tree ${treefile} --state ${statefile} --alignment ${alignment} --output ${prefix}.annotated.nexus
    """
}
