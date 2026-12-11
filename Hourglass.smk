from utils import functions
N_PERMUTATIONS = 9999
N_BOOTSTRAPS = 1000
N_PERMUTATIONS_DEBUG = 500
N_BOOTSTRAPS_DEBUG = 100

wildcard_constraints:
    sample="(lch|ptr|egr|tar)_(tenx|nextseq)_(batch|tsv)[0-9]",
    sample1="lch_(tenx|nextseq)_(batch|tsv)[0-9]",
    sample2="(ptr|egr|tar)_(tenx|nextseq)_(batch|tsv)[0-9]",
    sample_qi="ptr_bmkgene_(1-7|4-7|3-7)",
    intra_workflow="Intra-species-hourglass(_protoplasting-excluded|_protoplasting-regressed)?",
    inter_workflow="Inter-species-hourglass(_protoplasting-excluded|_protoplasting-regressed)?"

def ref_query_map(sample):
    mapping = {
        "egr_tenx_batch1": "egr_nextseq_batch1",
        "egr_nextseq_batch1": "egr_nextseq_batch1",
        "egr_nextseq_batch2": "egr_nextseq_batch1",
        "lch_tenx_batch1": "lch_tenx_batch1",
        "ptr_tenx_batch1": "ptr_tenx_batch1",
        "ptr_tenx_batch2": "ptr_tenx_batch1",
        "ptr_tenx_tsv1": "ptr_tenx_batch1",
        "ptr_tenx_tsv2": "ptr_tenx_batch1",
        "ptr_tenx_tsv3": "ptr_tenx_batch1",
        "ptr_tenx_tsv4": "ptr_tenx_batch1",
        "ptr_tenx_tsv5": "ptr_tenx_batch1",
        "tar_nextseq_batch1": "tar_nextseq_batch1",
        "tar_nextseq_batch2": "tar_nextseq_batch1",
        "tar_tenx_batch1": "tar_nextseq_batch1"
    }
    try:
        return mapping[sample]
    except KeyError:
        raise ValueError(f"Unknown sample: {sample}")

rule transfer_cell_label:
    container: "docker://chiaenu/rstudio-seurat:5.0.0-spacexr-slingshot2.4.0-dtw-sccore-dosnow"
    threads: 1
    resources:
        mem_mb=20000,
        runtime=10
    input:
        rmd="notebooks/Transfer_cell_label.Rmd",
        cell_label_map=lambda wildcards: "config/cell_label/%s.csv" % (ref_query_map(wildcards.sample)),
        path_10x_reference=lambda wildcards: functions.query(config["samples"], "name", ref_query_map(wildcards.sample))["results_old"]["10x"],
        path_10x_query=lambda wildcards: functions.query(config["samples"], "name", wildcards.sample)["results_old"]["10x"],
    output:
        path_outdir=directory("outputs/Hourglass/transfer_cell_label/{sample}/"),
        path_html="outputs/Hourglass/transfer_cell_label/{sample}/transfer_cell_label_{sample}.html",
        path_cell_label="outputs/Hourglass/transfer_cell_label/{sample}/cell_label.csv"
    params:
        reference_sample_id=lambda wildcards: ref_query_map(wildcards.sample),
        query_sample_id="{sample}",
        reference_cluster_names=lambda wildcards: f"config/cell_label/{ref_query_map(wildcards.sample)}.csv",
        n_pcs=30,
        resolution=0.8,
        prediction_score_threshold=0.50,
        prediction_margin_threshold=0.10,
        label_mode="cell",
        path_intermediate="outputs/Hourglass/transfer_cell_label/{sample}/rmd_intermediate/"
    log:
        "logs/Hourglass/transfer_cell_label/{sample}.log"
    shell:
        """
        Rscript -e "rmarkdown::render(
            '{input.rmd}',
            output_dir = '{output.path_outdir}',
            output_file = basename('{output.path_html}'),
            intermediates_dir = '{params.path_intermediate}',
            knit_root_dir = '~',
            params = list(
                reference_sample_id = '{params.reference_sample_id}',
                query_sample_id = '{params.query_sample_id}',
                path_10x_reference = '{input.path_10x_reference}',
                path_10x_query = '{input.path_10x_query}',
                reference_cluster_names = '{params.reference_cluster_names}',
                n_pcs = {params.n_pcs},
                resolution = {params.resolution},
                prediction_score_threshold = {params.prediction_score_threshold},
                prediction_margin_threshold = {params.prediction_margin_threshold},
                label_mode = '{params.label_mode}',
                path_cell_label = '{output.path_cell_label}'
            )
        )" > {log} 2>&1
        """

# def cell_label_samples(wildcards):
#     try:
#         samples = {
#             "ptr": [
#                 "ptr_tenx_batch1", # reference
#                 "ptr_tenx_batch2",
#                 "ptr_tenx_tsv1",
#                 "ptr_tenx_tsv2",
#                 "ptr_tenx_tsv3",
#                 "ptr_tenx_tsv4",
#                 "ptr_tenx_tsv5"
#             ],
#             "egr": {
#                 "egr_tenx_batch1", # reference 
#                 "egr_nextseq_batch1",
#                 "egr_nextseq_batch2"
#             }
#         }[wildcards.species]
#         return {
#             "samples": samples,
#             "path_10x": [functions.query(config["samples"], "name", s)["results_old"]["10x"] for s in samples]
#         }
        
#     except KeyError:
#         raise ValueError(f"No corresponding samples were defined for species: {wildcards.species}")

# rule cell_labelling:
#     container: "docker://chiaenu/rstudio-seurat:5.0.0-spacexr-slingshot2.4.0-dtw-sccore-dosnow"
#     threads: 8
#     resources:
#         mem_mb=40,
#         runtime=120
#     input:
#         rmd="notebooks/_Consensus_cell_labelling_{species}.Rmd",
#         path_10x=lambda wildcards: cell_label_samples(wildcards)["path_10x"],
#         path_reference_label_mapping=lambda wildcards: 
#             "outputs/Hourglass/transfer_cell_label/%s/cell_label.csv" % (
#                 cell_label_samples(wildcards)["samples"][0]
#             )
#     output:
#         sample_manifest=temp("outputs/Hourglass/cell_labelling/{species}/sample-manifest.csv")
#     params:
#         samples=lambda wildcards: cell_label_samples(wildcards)["samples"]
#     log:
#         "logs/Hourglass/cell_labelling/{species}.log"
#     shell:
#         """
#         # write sample-manifest
#         mkdir -p $(dirname {output.sample_manifest})
#         echo Writing sample manifest to {output.sample_manifest} > {log}

#         samples=({params.samples})
#         path_10x=({input.path_10x})
#         echo 'sample,path_10x' > {output.sample_manifest}
#         for i in "${{!samples[@]}}"; do
#             echo "${{samples[i]}},${{path_10x[i]}}" >> "{output.sample_manifest}" 2>> {log}
#         done
#         """

rule intra_species_hourglass:
    container: "docker://chiaenu/rstudio-seurat:5.0.0-spacexr-slingshot2.4.0-dtw-sccore-dosnow"
    threads: 38
    resources:
        mem_mb=200000,
        runtime=1200
    input:
        rmd="notebooks/{intra_workflow}.Rmd",
        rscripts=[
            "notebooks/scripts/hourglass_analysis.R",
            "notebooks/scripts/parallel_processing.R"
        ],
        path_10x=lambda wildcards: functions.query(config["samples"], "name", wildcards.sample)["results_old"]["10x"],
        path_cell_label="outputs/Hourglass/transfer_cell_label/{sample}/cell_label.csv",
    output:
        outdir=directory("outputs/Hourglass/{intra_workflow}/{sample}/{metric}"),
        html="outputs/Hourglass/{intra_workflow}/{sample}/{metric}/{sample}-{metric}.html",
        rdata="outputs/Hourglass/{intra_workflow}/{sample}/{metric}/{sample}-{metric}.rdata",
        key_data="outputs/Hourglass/{intra_workflow}/{sample}/{metric}/{sample}-{metric}-key_data.csv",
        key_summary="outputs/Hourglass/{intra_workflow}/{sample}/{metric}/{sample}-{metric}-key_summary.csv"
    params:
        individual_id="{sample}", # currently, individual_id is the same as sample name.
        condition="control", # currently, condition is set to control for all samples.
        batch=lambda wildcards: wildcards.sample.split("_")[-1], # currently, batch is set to the last part of the sample name.
        keep_only_transfer_pass="TRUE", # currently, only keep cells that pass the transfer cell label step.
        n_bins=10,
        n_permutation=N_PERMUTATIONS,
        n_bootstrap=N_BOOTSTRAPS,
        window_dtw=0.5,
        metric="{metric}",
        path_intermediate="outputs/Hourglass/{intra_workflow}/{sample}/{metric}/rmd_intermediate/",
        path_debug_figure="test-Hourglass/{intra_workflow}/mean/{sample}-{metric}.png"
    log:
        "logs/Hourglass/{intra_workflow}/{sample}/{metric}.log"
    shell:
        """
        Rscript -e "rmarkdown::render(
            '{input.rmd}',
            output_dir = '{output.outdir}',
            output_file = basename('{output.html}'),
            intermediates_dir = '{params.path_intermediate}',
            knit_root_dir = '~',
            clean = TRUE,
            envir = new.env(parent = globalenv()),
            params = list(
                sample_id = '{wildcards.sample}',
                individual_id = '{params.individual_id}',
                condition = '{params.condition}',
                batch = '{params.batch}',
                path_10x = '{input.path_10x}',
                path_cell_label = '{input.path_cell_label}',
                keep_only_transfer_pass = as.logical(toupper('{params.keep_only_transfer_pass}')),
                n_bins = {params.n_bins},
                n_permutation = {params.n_permutation},
                n_bootstrap = {params.n_bootstrap},
                n_parallel = {threads},
                window_dtw = {params.window_dtw},
                metric = '{params.metric}',
                path_key_data = '{output.key_data}',
                path_key_summary = '{output.key_summary}',
                path_image = '{output.rdata}',
                path_debug_figure = '{params.path_debug_figure}'
            )
        )" > {log} 2>&1 
        """

rule intra_species_hourglass_qi:
    container: "docker://chiaenu/rstudio-seurat:5.0.0-spacexr-slingshot2.4.0-dtw-sccore-dosnow"
    threads: 38
    resources:
        mem_mb=200000,
        runtime=1200
    input:
        rmd="notebooks/Intra-species-hourglass_Qi.Rmd",
        rscripts=[
            "notebooks/scripts/hourglass_analysis.R",
            "notebooks/scripts/parallel_processing.R"
        ],
        path_rdata_in="rawdata/Qi_spatial/stall_fin_cnameChecked.Rdata",
        path_ray_middle_markers="test/Hourglass/Consensus_cell_labelling_ptr/Ray Precursor.csv",
        path_orthogroup="outputs/ortholog_info.csv"
    output:
        outdir=directory("outputs/Hourglass/Intra-species-hourglass/{sample_qi}/{metric}"),
        html="outputs/Hourglass/Intra-species-hourglass/{sample_qi}/{metric}/{sample_qi}-{metric}.html",
        rdata="outputs/Hourglass/Intra-species-hourglass/{sample_qi}/{metric}/{sample_qi}-{metric}.rdata",
        key_data="outputs/Hourglass/Intra-species-hourglass/{sample_qi}/{metric}/{sample_qi}-{metric}-key_data.csv",
        key_summary="outputs/Hourglass/Intra-species-hourglass/{sample_qi}/{metric}/{sample_qi}-{metric}-key_summary.csv"
    params:
        individual_id="{sample_qi}", # currently, individual_id is the same as sample name.
        condition="control", # currently, all samples were from control conditions.
        batch=lambda wildcards: wildcards.sample_qi.split("_")[-1], # currently, batch is set to the last part of the sample name.
        assay="RNA",
        n_bins=10,
        n_permutation=N_PERMUTATIONS,
        n_bootstrap=N_BOOTSTRAPS,
        window_dtw=0.5,
        metric="{metric}",
        path_intermediate="outputs/Hourglass/Intra-species-hourglass/{sample_qi}/{metric}/rmd_intermediate/",
        path_debug_figure="test-Hourglass/Intra-species-hourglass_Qi/mean/{sample_qi}-{metric}.png"
    log:
        "logs/Hourglass/Intra-species-hourglass_Qi/{sample_qi}/{metric}.log"
    shell:
        """
        Rscript -e "rmarkdown::render(
            '{input.rmd}',
            output_dir = '{output.outdir}',
            output_file = basename('{output.html}'),
            intermediates_dir = '{params.path_intermediate}',
            knit_root_dir = '~',
            clean = TRUE,
            envir = new.env(parent = globalenv()),
            params = list(
                sample_id = '{wildcards.sample_qi}',
                biorep_id = '{params.batch}',
                individual_id = '{params.individual_id}',
                condition = '{params.condition}',
                batch = '{params.batch}',
                assay = '{params.assay}',
                path_rdata_in = '{input.path_rdata_in}',
                path_ray_middle_markers = '{input.path_ray_middle_markers}',
                path_orthogroup = '{input.path_orthogroup}',
                path_outdir = '{output.outdir}',
                n_bins = {params.n_bins},
                n_permutation = {params.n_permutation},
                n_bootstrap = {params.n_bootstrap},
                n_parallel = {threads},
                window_dtw = {params.window_dtw},
                metric = '{params.metric}',
                path_key_data = '{output.key_data}',
                path_key_summary = '{output.key_summary}',
                path_image = '{output.rdata}',
                path_debug_figure = '{params.path_debug_figure}'
            )
        )" > {log} 2>&1 
        """

rule inter_species_hourglass:
    container: "docker://chiaenu/rstudio-seurat:5.0.0-spacexr-slingshot2.4.0-dtw-sccore-dosnow"
    threads: 30
    resources:
        mem_mb=190000,
        runtime=1200
    input:
        rmd="notebooks/{inter_workflow}.Rmd",
        rscripts=[
            "notebooks/scripts/hourglass_analysis.R",
            "notebooks/scripts/parallel_processing.R"
        ],
        path_10x_1=lambda wildcards: functions.query(config["samples"], "name", wildcards.sample1)["results_old"]["10x"],
        path_10x_2=lambda wildcards: functions.query(config["samples"], "name", wildcards.sample2)["results_old"]["10x"],
        path_cell_label_1="outputs/Hourglass/transfer_cell_label/{sample1}/cell_label.csv",
        path_cell_label_2="outputs/Hourglass/transfer_cell_label/{sample2}/cell_label.csv",
        orthogroup_table="outputs/ortholog_info.csv"
    output:
        outdir=directory("outputs/Hourglass/{inter_workflow}/{sample1}/{sample2}/{metric}"),
        html="outputs/Hourglass/{inter_workflow}/{sample1}/{sample2}/{metric}/{sample1}-{sample2}-{metric}.html",
        rdata="outputs/Hourglass/{inter_workflow}/{sample1}/{sample2}/{metric}/{sample1}-{sample2}-{metric}.rdata",
        key_data="outputs/Hourglass/{inter_workflow}/{sample1}/{sample2}/{metric}/{sample1}-{sample2}-{metric}-key_data.csv",
        key_summary="outputs/Hourglass/{inter_workflow}/{sample1}/{sample2}/{metric}/{sample1}-{sample2}-{metric}-key_summary.csv",
        orthogroups="outputs/Hourglass/{inter_workflow}/{sample1}/{sample2}/{metric}/{sample1}-{sample2}-{metric}-key_summary-orthogroups.csv"
    params:
        individual_id_1="{sample1}",
        individual_id_2="{sample2}",
        condition_1="control",
        condition_2="control",
        batch_1=lambda wildcards: wildcards.sample1.split("_")[-1],
        batch_2=lambda wildcards: wildcards.sample2.split("_")[-1],
        keep_only_transfer_pass="TRUE",
        n_bins=10,
        n_permutation=N_PERMUTATIONS,
        n_bootstrap=N_BOOTSTRAPS,
        window_dtw=0.5,
        metric="{metric}",
        path_intermediate="outputs/Hourglass/{inter_workflow}/{sample1}/{sample2}/{metric}/rmd_intermediate/",
        path_debug_figure="test-Hourglass/{inter_workflow}/mean/{sample1}-{sample2}-{metric}.png"
    log:
        "logs/Hourglass/{inter_workflow}/{sample1}/{sample2}/{metric}.log"
    shell:
        """
        Rscript -e "
        project_dir <- getwd()
        rmarkdown::render(
            '{input.rmd}',
            output_dir = '{output.outdir}',
            output_file = basename('{output.html}'),
            intermediates_dir = '{params.path_intermediate}',
            knit_root_dir = project_dir,
            clean = TRUE,
            envir = new.env(parent = globalenv()),
            params = list(
                sample_id_1 = '{wildcards.sample1}',
                sample_id_2 = '{wildcards.sample2}',
                individual_id_1 = '{params.individual_id_1}',
                individual_id_2 = '{params.individual_id_2}',
                condition_1 = '{params.condition_1}',
                condition_2 = '{params.condition_2}',
                batch_1 = '{params.batch_1}',
                batch_2 = '{params.batch_2}',
                path_10x_1 = '{input.path_10x_1}',
                path_10x_2 = '{input.path_10x_2}',
                path_cell_label_1 = '{input.path_cell_label_1}',
                path_cell_label_2 = '{input.path_cell_label_2}',
                path_orthogroups = '{input.orthogroup_table}',
                keep_only_transfer_pass = as.logical(toupper('{params.keep_only_transfer_pass}')),
                n_bins = {params.n_bins},
                n_permutation = {params.n_permutation},
                n_bootstrap = {params.n_bootstrap},
                n_parallel = {threads},
                window_dtw = {params.window_dtw},
                metric = '{params.metric}',
                path_key_data = '{output.key_data}',
                path_key_summary = '{output.key_summary}',
                path_image = '{output.rdata}',
                path_debug_figure = '{params.path_debug_figure}'
            )
        )" > {log:q} 2>&1
        """


# ------------------------------------------------------------------------------
rule intra_species_summary:
    container: "docker://chiaenu/rstudio-seurat:5.0.0-spacexr-slingshot2.4.0-dtw-sccore-dosnow"
    threads: 1
    resources:
        mem_mb=4000,
        runtime=15
    input:
        rmd="notebooks/Intra-species-summary.Rmd",
        key_data=expand(
            "outputs/Hourglass/{intra_workflow}/{sample}/{metric}/{sample}-{metric}-key_data.csv",
            intra_workflow=lambda wildcards: wildcards.intra_workflow,
            sample=[
                "egr_tenx_batch1",
                "egr_nextseq_batch1",
                "egr_nextseq_batch2",
                "lch_tenx_batch1",
                "ptr_tenx_batch1",
                "ptr_tenx_batch2",
                "ptr_tenx_tsv1",
                "ptr_tenx_tsv2",
                "ptr_tenx_tsv3",
                "ptr_tenx_tsv4",
                "ptr_tenx_tsv5",
            ],
            metric=[
                "spearman",
                "pearson",
                "Jensen-Shannon"
            ]
        )
    output:
        summary="outputs/Hourglass-intra/{intra_workflow}/summary.csv",
        html="outputs/Hourglass-intra/{intra_workflow}/summary.html",
        samples="outputs/Hourglass-intra/{intra_workflow}/sample_summary.csv",
        null="outputs/Hourglass-intra/{intra_workflow}/joint_null.csv",
        audit="outputs/Hourglass-intra/{intra_workflow}/audit.csv",
        filenames="outputs/Hourglass-intra/{intra_workflow}/filenames.txt"
    log:
        "logs/Hourglass-intra/{intra_workflow}/summary.log"
    shell:
        r"""
        mkdir -p "$(dirname {log:q})" "$(dirname {output.filenames:q})"
        # Store canonical paths, one per line, for easy Rmd debugging.
        printf '%s\n' {input.key_data:q} | while IFS= read -r file; do
            echo "$file"
        done > {output.filenames:q}

        Rscript -e "
            project_dir <- getwd()
            input_rmd <- '{input.rmd}'
            manifest_path <- '{output.filenames}'
            summary_path <- file.path(project_dir, '{output.summary}')
            output_html <- basename('{output.html}')
            outdir <- dirname(summary_path)
            intermediates <- file.path(outdir, 'rmd_intermediate')
            dir.create(intermediates, recursive = TRUE, showWarnings = FALSE)

            render_params <- list(
                path_filenames = manifest_path,
                path_summary = summary_path,
                analysis_id = '{wildcards.intra_workflow}'
            )
            rmarkdown::render(
                input = input_rmd,
                output_dir = outdir,
                output_file = output_html,
                intermediates_dir = intermediates,
                knit_root_dir = project_dir,
                clean = TRUE,
                envir = new.env(parent = globalenv()),
                params = render_params
            )
        " > {log:q} 2>&1
        """


rule inter_species_summary:
    container: "docker://chiaenu/rstudio-seurat:5.0.0-spacexr-slingshot2.4.0-dtw-sccore-dosnow"
    threads: 1
    resources:
        mem_mb=4000,
        runtime=15
    wildcard_constraints:
        inter_workflow="[^/]+"
    input:
        rmd="notebooks/Inter-species-summary.Rmd",
        key_data=expand(
            "outputs/Hourglass/{inter_workflow}/{sample1}/{sample2}/{metric}/{sample1}-{sample2}-{metric}-key_data.csv",
            inter_workflow=lambda wildcards: wildcards.inter_workflow,
            sample1=["lch_tenx_batch1"], 
            sample2=[
                "egr_nextseq_batch1",
                "egr_nextseq_batch2",
                "egr_tenx_batch1",
                "ptr_tenx_batch1",
                "ptr_tenx_batch2",
                "ptr_tenx_tsv1",
                "ptr_tenx_tsv2",
                "ptr_tenx_tsv3",
                "ptr_tenx_tsv4",
                "ptr_tenx_tsv5"
            ], 
            metric=[
                "spearman",
                "pearson",
                # "Jensen-Shannon"
            ]
        )
    output:
        summary="outputs/Hourglass-inter/{inter_workflow}/summary.csv",
        html="outputs/Hourglass-inter/{inter_workflow}/summary.html",
        pairs="outputs/Hourglass-inter/{inter_workflow}/pair_summary.csv",
        null="outputs/Hourglass-inter/{inter_workflow}/joint_null.csv",
        audit="outputs/Hourglass-inter/{inter_workflow}/audit.csv",
        filenames="outputs/Hourglass-inter/{inter_workflow}/filenames.txt"
    params:
        permuted_side="both",
        shared_query_mode="synchronized"
    log:
        "logs/Hourglass-inter/{inter_workflow}/summary.log"
    shell:
        r"""
        mkdir -p "$(dirname {log:q})" "$(dirname {output.filenames:q})"
        # Store canonical paths, one per line, for easy Rmd debugging.
        printf '%s\n' {input.key_data:q} | while IFS= read -r file; do
            echo "$file"
        done > {output.filenames:q}

        Rscript -e "
            project_dir <- normalizePath(getwd(), mustWork = TRUE)
            input_rmd <- normalizePath('{input.rmd}', mustWork = TRUE)
            manifest_path <- normalizePath('{output.filenames}', mustWork = TRUE)
            summary_path <- file.path(project_dir, '{output.summary}')
            output_html <- basename('{output.html}')
            outdir <- dirname(summary_path)
            intermediates <- file.path(outdir, 'rmd_intermediate')
            dir.create(intermediates, recursive = TRUE, showWarnings = FALSE)

            render_params <- list(
                path_filenames = manifest_path,
                path_summary = summary_path,
                analysis_id = '{wildcards.inter_workflow}',
                permuted_side = '{params.permuted_side}',
                shared_query_mode = '{params.shared_query_mode}'
            )
            rmarkdown::render(
                input = input_rmd,
                output_dir = outdir,
                output_file = output_html,
                intermediates_dir = intermediates,
                knit_root_dir = project_dir,
                clean = TRUE,
                envir = new.env(parent = globalenv()),
                params = render_params
            )
        " > {log:q} 2>&1
        """


rule qi_hourglass_summary:
    container: "docker://chiaenu/rstudio-seurat:5.0.0-spacexr-slingshot2.4.0-dtw-sccore-dosnow"
    threads: 1
    resources:
        mem_mb=4000,
        runtime=15
    input:
        rmd="notebooks/Qi-hourglass-summary.Rmd",
        key_data=expand(
            "outputs/Hourglass/Intra-species-hourglass/{sample_qi}/{metric}/{sample_qi}-{metric}-key_data.csv",
            sample_qi=[
                "ptr_bmkgene_1-7",
                "ptr_bmkgene_3-7",
                "ptr_bmkgene_4-7"
            ],
            metric=[
                "spearman",
                "pearson",
                "Jensen-Shannon"
            ]
        )
    output:
        summary="outputs/Hourglass-Qi/summary.csv",
        html="outputs/Hourglass-Qi/summary.html",
        samples="outputs/Hourglass-Qi/sample_summary.csv",
        null="outputs/Hourglass-Qi/joint_null.csv",
        audit="outputs/Hourglass-Qi/audit.csv",
        filenames="outputs/Hourglass-Qi/filenames.txt"
    params:
        analysis_id="Intra-species-hourglass_Qi",
        sample_prefix="ptr_bmkgene"
    log:
        "logs/Hourglass-Qi/Intra-species-hourglass/summary_qi.log"
    shell:
        r"""
        mkdir -p "$(dirname {log:q})" "$(dirname {output.filenames:q})"
        # Store canonical paths, one per line, for easy Rmd debugging.
        printf '%s\n' {input.key_data:q} | while IFS= read -r file; do
            echo "$file"
        done > {output.filenames:q}

        Rscript -e "
            project_dir <- normalizePath(getwd(), mustWork = TRUE)
            input_rmd <- normalizePath('{input.rmd}', mustWork = TRUE)
            manifest_path <- normalizePath('{output.filenames}', mustWork = TRUE)
            summary_path <- file.path(project_dir, '{output.summary}')
            output_html <- basename('{output.html}')
            outdir <- dirname(summary_path)
            intermediates <- file.path(outdir, 'rmd_intermediate')
            dir.create(intermediates, recursive = TRUE, showWarnings = FALSE)

            render_params <- list(
                path_filenames = manifest_path,
                path_summary = summary_path,
                analysis_id = '{params.analysis_id}',
                sample_prefix = '{params.sample_prefix}'
            )
            rmarkdown::render(
                input = input_rmd,
                output_dir = outdir,
                output_file = output_html,
                intermediates_dir = intermediates,
                knit_root_dir = project_dir,
                clean = TRUE,
                envir = new.env(parent = globalenv()),
                params = render_params
            )
        " > {log:q} 2>&1
        """

SAMPLES_CELL_LABEL = [
    "egr_tenx_batch1",
    "egr_nextseq_batch1",
    "egr_nextseq_batch2",
    "lch_tenx_batch1",
    "ptr_tenx_batch1",
    "ptr_tenx_batch2",
    "ptr_tenx_tsv1",
    "ptr_tenx_tsv2",
    "ptr_tenx_tsv3",
    "ptr_tenx_tsv4",
    "ptr_tenx_tsv5",
    "tar_nextseq_batch1",
]


CELL_LABEL_CANDIDATES = [
    "Ray Organizer",
    "Ray Precursor",
    "Ray",
    "Fusiform Organizer",
    "Fusiform Early Precursor",
    "Fusiform Intermediate Precursor",
    "Fiber",
    "Vessel",
]


rule validate_cell_label:
    container:
        "docker://chiaenu/rstudio-seurat:5.0.0-spacexr-slingshot2.4.0-dtw-sccore-dosnow"
    threads: 2
    resources:
        mem_mb=8000,
        runtime=120
    input:
        rmd="notebooks/Validate_cell_labels.Rmd",
        helper="notebooks/scripts/cell_label_validation.R",
        path_10x=lambda wildcards: [
            functions.query(config["samples"], "name", sample)["results_old"]["10x"]
            for sample in SAMPLES_CELL_LABEL
        ],
        path_cell_label=expand(
            "outputs/Hourglass/transfer_cell_label/{sample}/cell_label.csv",
            sample=SAMPLES_CELL_LABEL
        ),
        path_known_markers="test/marker_panel_cell_type_order.csv",
        path_orthogroup="outputs/ortholog_info.csv",
        path_shuai_orthogroups="references/Shuai_orthogroups/Orthogroups.txt",
        path_mapping_overrides="test/marker_mapping_overrides.csv",
        path_consensus=expand(
            "test/Hourglass/Consensus_cell_labelling_ptr/{cell_label}.csv",
            cell_label=CELL_LABEL_CANDIDATES
        )
    output:
        outdir=directory("outputs/Hourglass/Validate_cell_labels/"),
        html="outputs/Hourglass/Validate_cell_labels/Validate_cell_labels.html"
    params:
        sample_id=SAMPLES_CELL_LABEL,
        # Optional explicit metadata; omitted IDs remain separate sample profiles.
        bio_id=[
            config.get("cell_label_bio_ids", {}).get(sample) or "__sample__"
            for sample in SAMPLES_CELL_LABEL
        ],
        tmp="test/Hourglass/Validate_cell_labels/sample_info.csv",
        path_intermediate="outputs/Hourglass/Validate_cell_labels/rmd_intermediate/",
        path_debug_figure="test-Hourglass/Validate_cell_labels/",
        path_consensus_dir="test/Hourglass/Consensus_cell_labelling_ptr/",
        reference_sample="ptr_tenx_batch1",
        reuse_results="FALSE",  # Use "TRUE" to summarize the existing RDS without reloading counts.
        make_dotplots="FALSE"   # Full gene-by-gene plots are an optional audit.
    log:
        "logs/Hourglass/Validate_cell_labels/validate_cell_labels.log"
    shell:
        r"""
        # Prepare directories.
        mkdir -p \
            "$(dirname {params.tmp:q})" \
            "$(dirname {log:q})" \
            {output.outdir:q} \
            {params.path_intermediate:q} \
            {params.path_debug_figure:q}

        # Write the sample manifest in the same order as the input lists.
        sample_ids=({params.sample_id:q})
        paths_10x=({input.path_10x:q})
        label_paths=({input.path_cell_label:q})
        bio_ids=({params.bio_id:q})

        test "${{#sample_ids[@]}}" -eq "${{#paths_10x[@]}}"
        test "${{#sample_ids[@]}}" -eq "${{#label_paths[@]}}"
        test "${{#sample_ids[@]}}" -eq "${{#bio_ids[@]}}"

        csv_column() {{
            for value in "$@"; do
                if [[ "$value" == "__sample__" ]]; then value=""; fi
                value="${{value//\"/\"\"}}"
                printf '"%s"\n' "$value"
            done
        }}

        printf 'sample_id,path_10x,path_cell_label,bio_id\n' > {params.tmp:q}
        paste -d ',' \
            <(csv_column "${{sample_ids[@]}}") \
            <(csv_column "${{paths_10x[@]}}") \
            <(csv_column "${{label_paths[@]}}") \
            <(csv_column "${{bio_ids[@]}}") \
            >> {params.tmp:q}

        # Render from the repository root, not the home directory.
        Rscript -e "
            root <- normalizePath(getwd(), mustWork = TRUE)

            rmarkdown::render(
                input = file.path(root, '{input.rmd}'),
                output_dir = file.path(root, '{output.outdir}'),
                output_file = basename('{output.html}'),
                intermediates_dir = file.path(root, '{params.path_intermediate}'),
                knit_root_dir = root,
                clean = TRUE,
                envir = new.env(parent = globalenv()),
                params = list(
                    project_root = root,
                    path_helper = '{input.helper}',
                    path_known_markers = '{input.path_known_markers}',
                    path_orthogroup = '{input.path_orthogroup}',
                    path_shuai_orthogroups = '{input.path_shuai_orthogroups}',
                    path_mapping_overrides = '{input.path_mapping_overrides}',
                    path_sample_info = '{params.tmp}',
                    path_output = '{params.path_debug_figure}',
                    path_consensus_dir = '{params.path_consensus_dir}',
                    reference_sample = '{params.reference_sample}',
                    similarity_plot_scope = 'reference',
                    dot_min_size = 0.6,
                    dot_low_colour = 'grey90',
                    summary_pseudocount = 0.1,
                    summary_rows_per_page = 24,
                    make_sample_heatmaps = TRUE,
                    make_dotplots = {params.make_dotplots},
                    reuse_results = {params.reuse_results}
                )
            )
        " > {log:q} 2>&1
        """
