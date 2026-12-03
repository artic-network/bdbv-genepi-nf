// raccoon and adar_mask read the whole IQ-TREE ancestral-state file (.state, which grows with the number of
// sequences: ~0.9 MB per sequence). Measured peaks are 4-5.4 times its size (1.7 GB and 1.3 GB for a 315 MB file;
// a 1.55 GiB file was killed at 8 GB). The first request is 8 times the file size (at least 4 GB), so it grows
// with the data, and each retry multiplies it. It is capped at the machine's memory by process.resourceLimits in
// nextflow.config. bin/check_state_memory.sh stops the task at once when Docker has less memory than the input needs.
// The memory directive is written inline (no helper function) to keep to the strict Nextflow syntax.
process raccoon {

  memory { "${Math.max(4096, Math.round(statefile.size() / 1048576.0) * 8) * task.attempt} MB" }

  input:
    tuple path(alignment), path(treefile), path(statefile)

  output:
    tuple path("raccoon_output/*.phylo_flags.csv"), path("raccoon_output/*.branch_snps.reconstruction.csv"), emit: flags
    path "raccoon_output/**"

  script:
    """
    check_state_memory.sh ${statefile}
    export XDG_CACHE_HOME=\$PWD/.cache
    raccoon tree-qc -t ${treefile} --alignment ${alignment} --asr-state ${statefile} --run-adar -d raccoon_output
    """
}

process adar_mask {

  memory { "${Math.max(4096, Math.round(statefile.size() / 1048576.0) * 8) * task.attempt} MB" }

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
    check_state_memory.sh ${statefile}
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
