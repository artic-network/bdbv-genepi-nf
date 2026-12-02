// raccoon and adar_mask read the whole IQ-TREE ancestral-state file (.state, which grows with the number of
// sequences: ~0.9 MB per sequence), and need about 4-5 times its size in memory (measured: 1.7 GB and 1.3 GB
// for a 315 MB file). The request is 8 times the file size, at least 4 GB, and grows with each retry. Sizing it
// from the input matters because -resume starts a failed task again at attempt 1. It is never more than the
// machine's memory, because Nextflow stops the run if a task asks for more than that.
def stateMemory(statefile, attempt) {
    def wanted = Math.max(4096L, (statefile.size() * 8L / 1048576L) as long) * attempt
    def machine = (java.lang.management.ManagementFactory.operatingSystemMXBean.totalMemorySize / 1048576L) as long
    return "${Math.min(wanted, machine)} MB"
}

process raccoon {

  memory { stateMemory(statefile, task.attempt) }

  input:
    tuple path(alignment), path(treefile), path(statefile)

  output:
    tuple path("raccoon_output/*.phylo_flags.csv"), path("raccoon_output/*.branch_snps.reconstruction.csv"), emit: flags
    path "raccoon_output/**"

  script:
    """
    export XDG_CACHE_HOME=\$PWD/.cache
    raccoon tree-qc -t ${treefile} --alignment ${alignment} --asr-state ${statefile} --run-adar -d raccoon_output
    """
}

process adar_mask {

  memory { stateMemory(statefile, task.attempt) }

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
