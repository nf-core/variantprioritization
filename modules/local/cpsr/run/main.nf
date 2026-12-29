process CPSR_RUN {
    tag "${meta.patient}.${meta.sample}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'oras://ghcr.io/sigven/pcgr:2.2.5.singularity'
        : 'nf-core/pcgr:2.2.5'}"

    input:
    tuple val(meta), path(vcf), path(tbi)
    path pcgr_dir
    path vep_cache

    output:
    tuple val(meta), path("${prefix}"), emit: cpsr_reports
    tuple val("${task.process}"), val('cpsr'),  eval("cpsr --version | sed 's/cpsr //g'"), topic: versions, emit: versions_cpsr

    when:
    task.ext.when == null || task.ext.when

    script:
    def genome   = task.ext.genome ?: ''
    def args     = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"
    def completion_marker = args.tokenize().contains('--no_reporting') ? 'Finished cpsr-summarise' : 'Finished CPSR!'
    """
    export XDG_CACHE_HOME=/tmp
    export XDG_DATA_HOME=/tmp
    export QUARTO_PRINT_STACK=true

    mkdir -p ${prefix}

    cpsr \\
        --input_vcf ${vcf} \\
        --vep_dir ${vep_cache} \\
        --refdata_dir ${pcgr_dir} \\
        --output_dir ${prefix} \\
        --genome_assembly ${genome} \\
        --sample_id ${prefix} \\
        ${args} \\
        2>&1 | tee cpsr.log

    # Work around upstream pcgr/utils.py check_subprocess() exiting 0 on subprocess failures (including OOM kills).
    if ! grep -Fq "${completion_marker}" cpsr.log || [ ! -s "${prefix}/${prefix}.cpsr.${genome}.conf.yaml" ]; then
        if grep -Eq '(^Killed\$|[[:space:]]Killed\$|Cannot allocate memory|MemoryError|std::bad_alloc)' cpsr.log; then
            echo "ERROR: CPSR subprocess was killed (likely out of memory)." >&2
            exit 137
        fi
        echo "ERROR: CPSR exited 0 without completing (missing '${completion_marker}' or expected outputs)." >&2
        exit 1
    fi
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p ${prefix}
    """
}
