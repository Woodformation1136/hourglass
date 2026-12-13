# Standalone QC report. Run from the repository root.
import json
from utils import functions

configfile: "config/config.json"

QC_SAMPLES = [
    "ptr_tenx_batch1", "ptr_tenx_batch2",
    "ptr_tenx_tsv1", "ptr_tenx_tsv2", "ptr_tenx_tsv3",
    "ptr_tenx_tsv4", "ptr_tenx_tsv5",
    "egr_nextseq_batch1", "egr_nextseq_batch2", "egr_tenx_batch1",
    "lch_tenx_batch1",
]
QC_VALIDATION_SAMPLES = ["tar_nextseq_batch1"]
QC_QI_REPLICATES = ["1-7", "3-7", "4-7"]
QC_QI = "rawdata/Qi_spatial/stall_fin_cnameChecked.Rdata"
QC_VISIUM = "rawdata/Quanzi_Visium/spaceranger_count_TenX_stemQuanzi2024_v3/outs/filtered_feature_bc_matrix.h5"
QC_LABEL_DIR = "outputs/Hourglass/transfer_cell_label"
QC_OUTPUT = "outputs/QC_summary"

rule report_sample_qc:
    container: "docker://chiaenu/rstudio-seurat:5.0.0-spacexr-slingshot2.4.0-dtw-sccore-dosnow"
    threads: 1
    resources:
        mem_mb=20000,
        runtime=30
    input:
        rmd="notebooks/QC_summary.Rmd",
        config="config/config.json",
        matrices=[
            functions.query(config["samples"], "name", sample)["results_old"]["10x"].rstrip("/")
            + "/outs/filtered_feature_bc_matrix.h5"
            for sample in QC_SAMPLES + QC_VALIDATION_SAMPLES
        ],
        labels=expand(QC_LABEL_DIR + "/{sample}/cell_label.csv",
                      sample=QC_SAMPLES + QC_VALIDATION_SAMPLES),
        qi=QC_QI,
        visium=QC_VISIUM
    output:
        html=QC_OUTPUT + "/QC_summary.html",
        csv=QC_OUTPUT + "/QC_summary.csv"
    params:
        render=json.dumps({
            "path_config": "config/config.json",
            "sample_ids": QC_SAMPLES,
            "validation_sample_ids": QC_VALIDATION_SAMPLES,
            "path_cell_label_dir": QC_LABEL_DIR,
            "path_qi": QC_QI,
            "qi_replicates": QC_QI_REPLICATES,
            "path_visium": QC_VISIUM,
            "path_summary": QC_OUTPUT + "/QC_summary.csv",
        })
    log:
        "logs/QC_summary.log"
    shell:
        """
        Rscript -e 'args <- commandArgs(TRUE); rmarkdown::render(
            args[1],
            output_dir = dirname(args[2]),
            output_file = basename(args[2]),
            knit_root_dir = getwd(),
            params = jsonlite::fromJSON(args[3])
        )' {input.rmd:q} {output.html:q} {params.render:q} > {log:q} 2>&1
        """
