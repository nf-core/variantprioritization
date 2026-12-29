//
// INTERPRETATION: AIVA agent over the variants and the PCGR or CPSR results of each patient
//

include { AIVA_RUN } from '../../../modules/local/aiva/run'

workflow INTERPRET_AIVA {
    take:
    ch_germline        // channel: [ val(meta), vcf, tbi ]
    ch_somatic         // channel: [ val(meta), vcf, tbi, cna ]
    ch_cpsr_reports    // channel: [ val(meta), directory ]
    ch_pcgr_reports    // channel: [ val(meta), directory ]
    germline_prompt    //    file: prompt for germline samples
    somatic_prompt     //    file: prompt for somatic samples
    report_template    //    file: HTML report template
    clinical_info      //     map: patient -> clinical information file
    genome             //  string: genome assembly
    assay              //  string: sequencing assay, or null

    main:
    // One run per patient and status, as CPSR and PCGR report germline and somatic samples separately
    ch_reports = ch_cpsr_reports
        .mix(ch_pcgr_reports)
        .map { meta, report -> [[meta.patient, meta.status], report] }
        .groupTuple()

    ch_aiva_input = ch_germline
        .map { meta, vcf, tbi -> [meta, vcf, tbi, []] }
        .mix(ch_somatic)
        .map { meta, vcf, tbi, cna -> [[meta.patient, meta.status], [meta, vcf, tbi, cna]] }
        .groupTuple()
        .join(ch_reports, failOnDuplicate: true, failOnMismatch: true)
        .map { key, samples, reports ->
            def (patient, status) = key
            // Sorted, so that -resume sees the same task inputs whatever order the samples finish in
            def sorted = samples.toSorted { a, b -> a[1].name <=> b[1].name }
            def meta = [
                id: "${patient}.${status}",
                patient: patient,
                status: status,
                genome: genome,
                assay: assay ?: 'not stated',
                samples: sorted.collect { sample -> describeSample(sample[0]) }.join('; '),
            ]
            [
                meta,
                sorted.collect { sample -> sample[1] },
                sorted.collect { sample -> sample[2] },
                sorted.collect { sample -> sample[3] }.flatten(),
                reports.toSorted { a, b -> a.name <=> b.name },
                clinical_info[patient] ?: [],
                status == 'somatic' ? somatic_prompt : germline_prompt,
            ]
        }

    AIVA_RUN(ch_aiva_input, report_template)

    emit:
    html    = AIVA_RUN.out.html    // channel: [ val(meta), html ]
    summary = AIVA_RUN.out.summary // channel: [ val(meta), md ]
}

// One sample with what the samplesheet says about it
def describeSample(meta) {
    def details = [
        meta.tool ? "caller ${meta.tool}" : null,
        meta.sex ? "sex ${meta.sex}" : null,
        meta.tumor_site != null ? "PCGR tumor site ${meta.tumor_site}" : null,
        meta.tumor_purity ? "tumor purity ${meta.tumor_purity}" : null,
        meta.tumor_ploidy ? "tumor ploidy ${meta.tumor_ploidy}" : null,
    ].findAll { detail -> detail }
    return details ? "${meta.sample} (${details.join(', ')})" : "${meta.sample}"
}
