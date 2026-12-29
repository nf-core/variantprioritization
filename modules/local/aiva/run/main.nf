process AIVA_RUN {
    tag "${meta.id}"
    label 'process_single'

    // Keeps the API key out of .command.sh. Stub runs have no key.
    secret { workflow.stubRun ? [] : ['AIVA_LLM_API_KEY'] }

    conda "${moduleDir}/environment.yml"
    container "docker.io/mhspl/aiva-agent:1.0.2"

    input:
    tuple val(meta), path(vcfs, stageAs: 'vcf/*'), path(tbis, stageAs: 'vcf/*'), path(cnas, stageAs: 'cna/*'), path(reports, stageAs: 'reports/*'), path(clinical, stageAs: 'clinical_information.txt'), path(prompt, stageAs: 'aiva_prompt.txt')
    path template, stageAs: 'report_template.html'

    output:
    tuple val(meta), path("*.aiva.html"), emit: html
    tuple val(meta), path("*.aiva.md"), emit: summary
    tuple val("${task.process}"), val('aiva'), eval("aiva_agent --version | sed 's/^aiva_agent //'"), topic: versions, emit: versions_aiva

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def reporter = meta.status == 'somatic' ? 'PCGR' : 'CPSR'
    """
    export LLM_API_KEY="\${AIVA_LLM_API_KEY}"
    # Containers run as the calling user, whose HOME is often not writable
    [ -w "\${HOME:-/}" ] || export HOME="\$PWD"

    # AIVA limits an alias to 32 characters, so number the VCFs instead of using their names
    printf 'alias\\tpath\\n' > manifest.tsv
    views=""
    n=0
    for vcf in vcf/*.vcf.gz reports/*/*.pass.vcf.gz; do
        [ -f "\$vcf" ] || continue
        n=\$((n + 1))
        case "\$vcf" in
            vcf/*) alias="input_\$n" ;;
            *) alias="${reporter.toLowerCase()}_\$n" ;;
        esac
        printf '%s\\t%s\\n' "\$alias" "\$vcf" >> manifest.tsv
        views="\${views:+\$views,}\$alias=\$vcf"
    done

    cp aiva_prompt.txt prompt.txt
    if [ -f clinical_information.txt ]; then
        { echo; echo "## Clinical information for patient ${meta.patient}"; echo; cat clinical_information.txt; } >> prompt.txt
    fi
    cat <<'END_OF_CONTEXT' >> prompt.txt

    ## Where your inputs are

    You are running in nf-core/variantprioritization ${workflow.manifest.version} for the ${meta.status} samples of patient ${meta.patient}. Genome: ${meta.genome}. Assay: ${meta.assay}. Samples: ${meta.samples}.

    Your working directory holds:

    - manifest.tsv: the VCF views you can query, with the alias and path of each. Read it first.
    - vcf/: the normalised and filtered input VCFs.
    - reports/: the ${reporter} results, one folder per sample. The annotated VCF of each folder is also a view.
    - cna/: allele-specific copy-number segments, when the run analysed copy number.
    - report_template.html: the report template.

    Fill in report_template.html following the instructions in its comments, and write the finished report to ${prefix}.aiva.html in your working directory. Then answer with a short Markdown summary of the report. Refer to files by name, never by their full path.
    END_OF_CONTEXT

    aiva_agent \\
        --vcf "\$views" \\
        --prompt-file prompt.txt \\
        --workdir . \\
        --state-dir ./.aiva \\
        --output ${prefix}.aiva.md \\
        ${args}

    if [ ! -s ${prefix}.aiva.html ]; then
        echo "AIVA finished without writing ${prefix}.aiva.html" >&2
        exit 1
    fi
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.aiva.html
    touch ${prefix}.aiva.md
    """
}
