#!/usr/bin/env bash
set -euo pipefail
if [[ "${1:-}" == "--version" ]]; then
    echo "pcgr 2.2.5"
    exit 0
fi
mode="ok"
outdir=""
sample_id=""
genome=""
args=("$@")
for ((i=0; i<${#args[@]}; i++)); do
    case "${args[$i]}" in
        --output_dir) outdir="${args[$((i+1))]}" ;;
        --sample_id)  sample_id="${args[$((i+1))]}" ;;
        --genome_assembly) genome="${args[$((i+1))]}" ;;
        --mock-fail)  mode="fail" ;;
        --mock-oom)   mode="oom" ;;
    esac
done
case "$mode" in
    ok)
        echo "sample_id: ${sample_id}" > "${outdir}/${sample_id}.pcgr.${genome}.conf.yaml"
        echo "2026-12-29 00:00:00 - pcgr-writer - INFO - Finished PCGR!"
        ;;
    fail)
        echo "2026-12-29 00:00:00 - pcgr-writer - ERROR - simulated failure"
        ;;
    oom)
        echo "2026-12-29 00:00:00 - pcgr-report-generation - INFO - Loading reference datasets"
        echo "Killed"
        ;;
esac
exit 0
