//
// INTERPRETATION: AIVA agent over the variants and the PCGR or CPSR results of each patient
//

include { samplesheetToList } from 'plugin/nf-schema'
include { AIVA_RUN          } from '../../../modules/local/aiva/run'

workflow INTERPRET_AIVA {
    take:
    ch_germline     // channel: [ val(meta), vcf, tbi ]
    ch_somatic      // channel: [ val(meta), vcf, tbi, cna ]
    ch_cpsr_reports // channel: [ val(meta), directory ]
    ch_pcgr_reports // channel: [ val(meta), directory ]
    clinical_info   //    path: CSV with the clinical information of each patient, or null
    germline_prompt //    path: prompt for germline samples, or null for the default
    somatic_prompt  //    path: prompt for somatic samples, or null for the default
    report_template //    path: HTML report template, or null for the default

    main:
    def clinical_files = clinical_info
        ? samplesheetToList(clinical_info, "${projectDir}/assets/schema_aiva_clinical_info.json").collectEntries()
        : [:]
    def prompts = [
        germline: file(germline_prompt ?: "${projectDir}/assets/aiva/germline_prompt.txt", checkIfExists: true),
        somatic: file(somatic_prompt ?: "${projectDir}/assets/aiva/somatic_prompt.txt", checkIfExists: true),
    ]
    def template = file(report_template ?: "${projectDir}/assets/aiva/report_template.html", checkIfExists: true)

    // One run per patient and status, as CPSR and PCGR report germline and somatic samples separately.
    // Sorted, so that -resume sees the same inputs whatever order the samples finish in.
    ch_reports = ch_cpsr_reports
        .mix(ch_pcgr_reports)
        .map { meta, report -> [meta.subMap(['patient', 'status']), report] }
        .groupTuple(sort: 'hash')

    ch_aiva_input = ch_germline
        .map { meta, vcf, tbi -> [meta, vcf, tbi, []] }
        .mix(ch_somatic)
        .map { meta, vcf, tbi, cna -> [meta.subMap(['patient', 'status']), sampleDetails(meta), vcf, tbi, cna] }
        .groupTuple(sort: 'hash')
        .join(ch_reports, failOnDuplicate: true, failOnMismatch: true)
        .map { key, samples, vcfs, tbis, cnas, reports ->
            [
                key + [id: "${key.patient}.${key.status}", samples: samples],
                vcfs,
                tbis,
                cnas.flatten(),
                reports,
                clinical_files[key.patient] ?: [],
                prompts[key.status],
            ]
        }

    AIVA_RUN(ch_aiva_input, template)

    emit:
    html    = AIVA_RUN.out.html    // channel: [ val(meta), html ]
    summary = AIVA_RUN.out.summary // channel: [ val(meta), md ]
}

// What the samplesheet says about a sample. PCGR treats a tumor site of 0 as not given, so it is left out with the empty fields.
def sampleDetails(meta) {
    return meta
        .subMap(['sample', 'tool', 'sex', 'tumor_site', 'tumor_purity', 'tumor_ploidy'])
        .findAll { _field, value -> value }
}
