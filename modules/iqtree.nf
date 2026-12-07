// iqtree1: ML tree + ModelFinder (or fixed --model). Ancestral states come later (iqtree_asr), on the rooted tree.
process iqtree_initial {

  input:
    path alignment

  output:
    path "${alignment}.treefile", emit: tree
    path "best_model.txt", emit: model
    path "${alignment}.iqtree"

  script:
    model = params.model ?: "MFP"
    """
    iqtree3 -T AUTO -s ${alignment} -m ${model} -czb -redo -seed ${params.seed}
    if [ "${model}" = "MFP" ]; then
        sed -n 's/^Best-fit model according to BIC:[[:space:]]*//p' ${alignment}.iqtree > best_model.txt
        [ -s best_model.txt ] || { echo "ERROR: could not find best-fit model in ${alignment}.iqtree" >&2; exit 1; }
    else
        echo "${model}" > best_model.txt
    fi
    """
}

// Ancestral state reconstruction on the temporally rooted initial tree. Rooting first gives every branch a
// direction (parent to child), which ADAR identification needs.
process iqtree_asr {

  input:
    path alignment
    path rooted_tree
    val model

  output:
    tuple path(alignment), path("${alignment}.asr.treefile"), path("${alignment}.asr.state"), emit: asr
    path "${alignment}.asr.iqtree"

  script:
    // A fixed thread count, not -T AUTO: with the rooted tree (-te) IQ-TREE's automatic thread test crashes
    // ("malloc_consolidate(): invalid chunk size", or a segmentation fault) and can then hang. Fixed counts of 1 and 4
    // threads ran fine on the same input. Four threads, or fewer on a smaller machine.
    """
    iqtree3 -T \$(( \$(nproc) < 4 ? \$(nproc) : 4 )) -s ${alignment} -te ${rooted_tree} -m ${model} --ancestral -redo -seed ${params.seed} --prefix ${alignment}.asr
    [ -s ${alignment}.asr.treefile ] || cp ${rooted_tree} ${alignment}.asr.treefile
    """
}

// Imported as iqtree_adar (iqtree2) and iqtree_final (iqtree3); extra flags come from ext.args
process iqtree {

  input:
    path alignment
    val model

  output:
    path "${alignment}.treefile", emit: tree
    path "${alignment}.iqtree"

  script:
    args = task.ext.args ?: ""
    """
    iqtree3 -T AUTO -s ${alignment} -m ${model} -czb -redo -seed ${params.seed} ${args}
    """
}
