// raccoon and adar_mask read the whole IQ-TREE ancestral-state file (.state, which grows with the number of
// sequences: ~0.9 MB per sequence). Measured peaks are 4-5.4 times its size (1.7 GB and 1.3 GB for a 315 MB file;
// a 1.55 GiB file was killed at 8 GB). The request is 8 times the file size, at least 4 GB, from the first attempt:
// running out of memory is not transient, so these two steps are not retried (see errorStrategy below).
def stateMegabytes(statefile) {
    return Math.round(statefile.size() / 1048576.0)
}

def stateMemory(statefile) {
    def mb = Math.max(4096, stateMegabytes(statefile) * 8)
    return "${mb} MB"
}

// Run at the start of the task. A container asked for more memory than Docker (or the machine) has is only
// killed (exit 137) after minutes of work, so compare first. The check uses 6 times the file size, just above
// the largest measured need, so a run that would fit is never stopped. /proc/meminfo inside a container shows
// the total memory of Docker Desktop's VM.
def checkStateMemory(statefile) {
    def need = stateMegabytes(statefile) * 6
    return """
    avail_mb=\$(awk '/^MemTotal:/ {print int(\$2 / 1024)}' /proc/meminfo)
    if [ "\$avail_mb" -lt ${need} ]; then
      echo "ERROR: this step needs about ${need} MB of memory for the ${stateMegabytes(statefile)} MB ancestral-state file, but Docker (or this machine) has only \$avail_mb MB." >&2
      echo "Increase the memory available to Docker (Docker Desktop: Settings > Resources > Memory) to at least ${need + 2048} MB and run again with resume." >&2
      exit 1
    fi
    """
}

process raccoon {

  memory { stateMemory(statefile) }
  errorStrategy 'finish'

  input:
    tuple path(alignment), path(treefile), path(statefile)

  output:
    tuple path("raccoon_output/*.phylo_flags.csv"), path("raccoon_output/*.branch_snps.reconstruction.csv"), emit: flags
    path "raccoon_output/**"

  script:
    """
    ${checkStateMemory(statefile)}
    export XDG_CACHE_HOME=\$PWD/.cache
    raccoon tree-qc -t ${treefile} --alignment ${alignment} --asr-state ${statefile} --run-adar -d raccoon_output
    """
}

process adar_mask {

  memory { stateMemory(statefile) }
  errorStrategy 'finish'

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
    ${checkStateMemory(statefile)}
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
