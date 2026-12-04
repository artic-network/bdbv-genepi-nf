// Branch-SNP reconstruction and ADAR identification from the IQ-TREE ancestral states (bin/streaming_branch_snps.py,
// numpy engine). It replaces raccoon tree-qc and writes the same two files. It needs about 120 MB for 1800 genomes,
// where raccoon needed tens of GB. Its output folder is named branch_snps_output.
process branch_snps {

  input:
    tuple path(alignment), path(treefile), path(statefile)

  output:
    tuple path("branch_snps_output/*.phylo_flags.csv"), path("branch_snps_output/*.branch_snps.reconstruction.csv"), emit: flags
    path "branch_snps_output/**"

  script:
    """
    export MPLCONFIGDIR=\$PWD/.mpl
    streaming_branch_snps.py --tree ${treefile} --state ${statefile} --alignment ${alignment} --outdir branch_snps_output --prefix ${alignment} --run-adar --engine numpy
    """
}

process adar_mask {

  input:
    tuple path(alignment), path(treefile), path(statefile)
    tuple path(phylo_flags), path(branch_snps)
    val prefix

  output:
    path "${prefix}.aln", emit: aln
    path "${prefix}.adar_report.txt", emit: report
    path "${prefix}.adar_exclusions.txt", optional: true

  script:
    """
    mask_adar_sites.py -a ${alignment} -r ${phylo_flags} -t ${treefile} -s ${statefile} --mode ${params.adar_mode} -p ${prefix}
    """
}

process qc_phylo {

  input:
    tuple path(phylo_flags), path(branch_snps)
    path metadata
    path qc_basic_report

  output:
    path "qc_report_phylo.txt"

  script:
    """
    phylo_qc_report.py -f ${phylo_flags} -b ${branch_snps} -m ${metadata} --basic-qc ${qc_basic_report} -o qc_report_phylo.txt
    """
}
