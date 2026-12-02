# Standalone plotting workflow. Run from the project root:
# snakemake -s Plotting.smk ...
# Do not include Hourglass.smk. All existing analysis results and raw data
# paths are read-only params, never producer dependencies of this DAG.
import json
from pathlib import Path

from utils import functions

configfile: "config/config.json"

PLOT_ROOT = "outputs/Plotting"
INTRA = f"{PLOT_ROOT}/Intra-species-hourglass"
CACHE = f"{PLOT_ROOT}/observed_cache"
SPECIES = f"{PLOT_ROOT}/species_hourglass"
MARKERS = f"{PLOT_ROOT}/Ptr_marker_gene"
VALIDATION = f"{PLOT_ROOT}/validation"
PTR = "ptr_tenx_batch1"
EXAMPLE = f"{INTRA}/{PTR}/example"
STATISTICS = f"{INTRA}/{PTR}/statistics"
STAGES = f"{INTRA}/{PTR}/stages"

# Reject symlink redirects before Snakemake can remove or recreate outputs.
for root in [PLOT_ROOT, "logs/Plotting"]:
    if Path(root).resolve() != Path.cwd() / root:
        raise ValueError(f"{root} must not be redirected by a symlink")
    for path in Path(root).rglob("*"):
        if path.is_symlink():
            raise ValueError(f"Remove symlink from plotting tree: {path}")

SAMPLES = config.get(
    "plotting_samples",
    [
        "ptr_tenx_batch1",
        "ptr_tenx_batch2",
        "ptr_tenx_tsv1",
        "ptr_tenx_tsv2",
        "ptr_tenx_tsv3",
        "ptr_tenx_tsv4",
        "ptr_tenx_tsv5",
        "egr_nextseq_batch1",
        "egr_nextseq_batch2",
        "egr_tenx_batch1",
        "lch_tenx_batch1",
    ],
)
CONTAINER = (
    "docker://chiaenu/rstudio-seurat:"
    "5.0.0-spacexr-slingshot2.4.0-dtw-sccore-dosnow"
)
RENDER = "notebooks/scripts/render_plotting.R"
IO_HELPERS = [
    "notebooks/scripts/plotting_io.R",
    "notebooks/scripts/plotting_result_io.R",
    RENDER,
]
HELPERS = IO_HELPERS + [
    "notebooks/scripts/plotting_helper.R",
    "notebooks/scripts/plotting_hourglass.R",
]
PREP_RMD = "notebooks/Plotting/prepare_observed_plotting.Rmd"
INTRA_RMD = "notebooks/Plotting/plotting_Intra-species-hourglass.Rmd"
SPECIES_RMD = "notebooks/Plotting/plotting_Species-hourglass.Rmd"
VALIDATION_SCRIPT = "notebooks/scripts/validate_plotting_observed.R"
EXAMPLE_SVGS = [
    "Ptr1_UMAP.svg",
    "Ptr1_Pseudotime_BAD1CD.svg",
    "Ptr1_Pseudotime_93A8AC.svg",
    "Ptr1_Pseudotime_CACAAA.svg",
    "Ptr1_Pseudotime_A2AEBB.svg",
    "Ptr1_composition.svg",
    "Ptr1_composition_ray.svg",
    "Ptr1_composition_fusiform.svg",
    "Ptr1_DTW_spearman.svg",
    "Ptr1_aligned_similarity_spearman.svg",
]
STATISTICS_SVGS = [
    "Ptr1_permutation_H.svg",
    "Ptr1_bootstrap_H.svg",
    "Ptr1_bootstrap_H_interval.svg",
    "Ptr1_bootstrap_H_and_interval.svg",
]
STAGE_SVGS = ["Ptr1_permutation_stage.svg", "Ptr1_bootstrap_stage.svg"]
SPECIES_SVGS = [
    f"{sp}_{kind}_spearman_pearson.svg"
    for sp in ["Ptr", "Egr", "Lch", "Qi"]
    for kind in ["permutation", "bootstrap"]
]


def key_data(sample, metric):
    # Exact case and path from the uploaded Hourglass.smk.
    return (
        f"outputs/Hourglass/Intra-species-hourglass/{sample}/{metric}/"
        f"{sample}-{metric}-key_data.csv"
    )


def observed_params(sample):
    sample_config = functions.query(config["samples"], "name", sample)
    params = {
        "sample_id": sample,
        "path_10x": sample_config["results_old"]["10x"],
        "path_cell_label": f"outputs/Hourglass/transfer_cell_label/{sample}/cell_label.csv",
        "path_key_spearman": key_data(sample, "spearman"),
        "path_key_pearson": key_data(sample, "pearson"),
        "keep_only_transfer_pass": True,
        "n_bins": 10,
        "window_mid": 3,
        "window_dtw": 0.5,
        "open.begin": True,
        "open.end": True,
    }
    score_params = config.get("plotting_sample_score_params", {})
    for field in ["score_columns", "score_labels"]:
        if field in score_params:
            params[field] = score_params[field]
    params.update(config.get("plotting_observed_params", {}))
    params.update(config.get("plotting_observed_by_sample", {}).get(sample, {}))
    params["sample_id"] = sample
    return json.dumps(params)


def saved_score_params(overrides=None):
    # The actual key_data CSVs use data_type (confirmed in the exported validation report).
    # Keep these overrides separate from observed_params so adding this target
    # does not invalidate the existing reconstructed observed caches.
    common = config.get("plotting_sample_score_params", {})
    overrides = overrides or {}
    columns = {
        "kind": "data_type",
        **common.get("score_columns", {}),
        **overrides.get("score_columns", {}),
    }
    return {**common, **overrides, "score_columns": columns}


def intra_params(sample, plot_set):
    params = dict(config.get(f"plotting_{plot_set}_params", {}))
    if plot_set in ("statistics", "stages"):
        params = saved_score_params(params)
    params.update(
        sample_id=sample,
        plot_set=plot_set,
        path_observed_cache=f"{CACHE}/{sample}/observed_plotting.rds",
        path_key_data=params.get("path_key_data", key_data(sample, "spearman")),
    )
    return json.dumps(params)


rule all:
    input:
        expand(INTRA + "/{sample}/core/plotting.html", sample=SAMPLES)


# Explicit files rather than just the rendered HTML reports: a deleted SVG
# is visible to the DAG even if the corresponding report is still present.
PPT_SVGS = (
    expand(INTRA + "/{sample}/core/RP_marker_{sample}.svg", sample=SAMPLES)
    + expand(INTRA + "/{sample}/core/FuEP_marker_{sample}.svg", sample=SAMPLES)
    + expand(
        INTRA + "/{sample}/core/aligned_similarity_{sample}_spearman_pearson.svg",
        sample=SAMPLES,
    )
    + [f"{EXAMPLE}/{name}" for name in EXAMPLE_SVGS]
    + [f"{STATISTICS}/{name}" for name in STATISTICS_SVGS]
    + [f"{STAGES}/{name}" for name in STAGE_SVGS]
    + [f"{SPECIES}/{name}" for name in SPECIES_SVGS]
    + [f"{MARKERS}/FuEP.svg"]
)
PPT_REPORTS = (
    expand(INTRA + "/{sample}/core/plotting.html", sample=SAMPLES)
    + expand(INTRA + "/{sample}/core/plot_data_similarity.csv", sample=SAMPLES)
    + expand(INTRA + "/{sample}/core/plot_data_RP_marker.csv", sample=SAMPLES)
    + expand(INTRA + "/{sample}/core/plot_data_FuEP_marker.csv", sample=SAMPLES)
    + [
        f"{EXAMPLE}/plotting.html",
        f"{STATISTICS}/plotting.html",
        f"{STATISTICS}/Ptr1_observed_H.csv",
        f"{STAGES}/plotting.html",
        f"{SPECIES}/plotting.html",
        f"{SPECIES}/observed_mean_H.csv",
        f"{MARKERS}/plotting.html",
    ]
)
VALIDATION_REPORTS = expand(VALIDATION + "/{sample}/observed_score_check.csv", sample=SAMPLES)


rule all_ppt:
    input:
        PPT_SVGS,
        PPT_REPORTS,
        VALIDATION_REPORTS,


# Keep the earlier full-figure target as an alias.
rule all_figures:
    input:
        PPT_SVGS,
        PPT_REPORTS,
        VALIDATION_REPORTS,


# Only the four figure sets missing from the uploaded Plotting.zip.
# This target never depends on observed-cache preparation.
rule remaining_ppt:
    input:
        [f"{STATISTICS}/{name}" for name in STATISTICS_SVGS],
        [f"{STAGES}/{name}" for name in STAGE_SVGS],
        [f"{SPECIES}/{name}" for name in SPECIES_SVGS],
        f"{MARKERS}/FuEP.svg",
        f"{STATISTICS}/Ptr1_observed_H.csv",
        f"{SPECIES}/observed_mean_H.csv",


rule validate_plotting_observed:
    input:
        VALIDATION_REPORTS


rule prepare_hourglass_observed:
    container: CONTAINER
    threads: 2
    resources:
        mem_mb=32000,
        runtime=60
    input:
        rmd=PREP_RMD,
        helpers=IO_HELPERS,
        analysis_functions="notebooks/scripts/hourglass_analysis.R",
    output:
        html=CACHE + "/{sample}/plotting.html",
        cache=CACHE + "/{sample}/observed_plotting.rds",
        validation=CACHE + "/{sample}/observed_score_check.csv",
    wildcard_constraints:
        sample=r"(lch|ptr|egr)_(tenx|nextseq)_(batch|tsv)[0-9]+"
    params:
        outdir=lambda wc: f"{CACHE}/{wc.sample}",
        render_params=lambda wc: observed_params(wc.sample),
    log:
        "logs/Plotting/observed_cache/{sample}.log"
    shell:
        """
        Rscript notebooks/scripts/render_plotting.R \\
            {input.rmd:q} {params.outdir:q} {params.render_params:q} \\
            > {log:q} 2>&1
        """


rule plot_intra_species_hourglass:
    container: CONTAINER
    threads: 1
    resources:
        mem_mb=8000,
        runtime=20
    input:
        rmd=INTRA_RMD,
        helpers=HELPERS,
        cache=CACHE + "/{sample}/observed_plotting.rds",
    output:
        html=INTRA + "/{sample}/core/plotting.html",
        marker=INTRA + "/{sample}/core/RP_marker_{sample}.svg",
        fuep=INTRA + "/{sample}/core/FuEP_marker_{sample}.svg",
        similarity=INTRA + "/{sample}/core/aligned_similarity_{sample}_spearman_pearson.svg",
        data=INTRA + "/{sample}/core/plot_data_similarity.csv",
        marker_data=INTRA + "/{sample}/core/plot_data_RP_marker.csv",
        fuep_data=INTRA + "/{sample}/core/plot_data_FuEP_marker.csv",
    wildcard_constraints:
        sample=r"(lch|ptr|egr)_(tenx|nextseq)_(batch|tsv)[0-9]+"
    params:
        outdir=lambda wc: f"{INTRA}/{wc.sample}/core",
        render_params=lambda wc: intra_params(wc.sample, "core"),
    log:
        "logs/Plotting/Intra-species-hourglass/{sample}/core.log"
    shell:
        """
        Rscript notebooks/scripts/render_plotting.R \\
            {input.rmd:q} {params.outdir:q} {params.render_params:q} \\
            > {log:q} 2>&1
        """


rule plot_ptr_example:
    container: CONTAINER
    threads: 1
    resources:
        mem_mb=8000,
        runtime=20
    input:
        rmd=INTRA_RMD,
        helpers=HELPERS,
        cache=f"{CACHE}/{PTR}/observed_plotting.rds",
    output:
        html=f"{EXAMPLE}/plotting.html",
        svgs=[f"{EXAMPLE}/{name}" for name in EXAMPLE_SVGS],
    params:
        outdir=EXAMPLE,
        render_params=lambda wc: intra_params(PTR, "example"),
    log:
        "logs/Plotting/Intra-species-hourglass/ptr_tenx_batch1/example.log"
    shell:
        """
        Rscript notebooks/scripts/render_plotting.R \\
            {input.rmd:q} {params.outdir:q} {params.render_params:q} \\
            > {log:q} 2>&1
        """


rule plot_ptr_statistics:
    container: CONTAINER
    threads: 1
    resources:
        mem_mb=4000,
        runtime=20
    input:
        rmd=INTRA_RMD,
        helpers=HELPERS,
    output:
        html=f"{STATISTICS}/plotting.html",
        svgs=[f"{STATISTICS}/{name}" for name in STATISTICS_SVGS],
        summary=f"{STATISTICS}/Ptr1_observed_H.csv",
    params:
        outdir=STATISTICS,
        render_params=lambda wc: intra_params(PTR, "statistics"),
    log:
        "logs/Plotting/Intra-species-hourglass/ptr_tenx_batch1/statistics.log"
    shell:
        """
        Rscript notebooks/scripts/render_plotting.R \\
            {input.rmd:q} {params.outdir:q} {params.render_params:q} \\
            > {log:q} 2>&1
        """


rule plot_ptr_stages:
    container: CONTAINER
    threads: 1
    resources:
        mem_mb=4000,
        runtime=20
    input:
        rmd=INTRA_RMD,
        helpers=HELPERS,
    output:
        html=f"{STAGES}/plotting.html",
        svgs=[f"{STAGES}/{name}" for name in STAGE_SVGS],
    params:
        outdir=STAGES,
        render_params=lambda wc: intra_params(PTR, "stages"),
    log:
        "logs/Plotting/Intra-species-hourglass/ptr_tenx_batch1/stages.log"
    shell:
        """
        Rscript notebooks/scripts/render_plotting.R \\
            {input.rmd:q} {params.outdir:q} {params.render_params:q} \\
            > {log:q} 2>&1
        """


rule plot_species_hourglass:
    container: CONTAINER
    threads: 1
    resources:
        mem_mb=8000,
        runtime=20
    input:
        rmd=SPECIES_RMD,
        helpers=HELPERS,
    output:
        html=f"{SPECIES}/plotting.html",
        svgs=[f"{SPECIES}/{name}" for name in SPECIES_SVGS],
        summary=f"{SPECIES}/observed_mean_H.csv",
    params:
        outdir=SPECIES,
        render_params=lambda wc: json.dumps(config.get("plotting_species_params", {})),
    log:
        "logs/Plotting/species_hourglass.log"
    shell:
        """
        Rscript notebooks/scripts/render_plotting.R \\
            {input.rmd:q} {params.outdir:q} {params.render_params:q} \\
            > {log:q} 2>&1
        """


rule plot_ptr_marker_gene:
    container: CONTAINER
    threads: 1
    resources:
        mem_mb=32000,
        runtime=60
    input:
        rmd="notebooks/Plotting.Rmd",
        helpers=HELPERS,
    output:
        html=f"{MARKERS}/plotting.html",
        fuep=f"{MARKERS}/FuEP.svg",
    params:
        outdir=MARKERS,
        render_params=lambda wc: json.dumps({
            **config.get("plotting_marker_params", {}),
            "marker_sets": ["Fusiform Early Precursor"],
        }),
    log:
        "logs/Plotting/Ptr_marker_gene.log"
    shell:
        """
        Rscript notebooks/scripts/render_plotting.R \\
            {input.rmd:q} {params.outdir:q} {params.render_params:q} \\
            > {log:q} 2>&1
        """


rule validate_hourglass_observed:
    container: CONTAINER
    threads: 1
    resources:
        mem_mb=2000,
        runtime=10
    input:
        script=VALIDATION_SCRIPT,
        io="notebooks/scripts/plotting_io.R",
        result_io="notebooks/scripts/plotting_result_io.R",
        cache=CACHE + "/{sample}/observed_plotting.rds",
    output:
        validation=VALIDATION + "/{sample}/observed_score_check.csv",
    wildcard_constraints:
        sample=r"(lch|ptr|egr)_(tenx|nextseq)_(batch|tsv)[0-9]+"
    params:
        key_spearman=lambda wc: key_data(wc.sample, "spearman"),
        key_pearson=lambda wc: key_data(wc.sample, "pearson"),
        score_params=lambda wc: json.dumps(saved_score_params()),
    log:
        "logs/Plotting/validation/{sample}.log"
    shell:
        """
        Rscript {input.script:q} \\
            {wildcards.sample:q} {input.cache:q} \\
            {params.key_spearman:q} {params.key_pearson:q} \\
            {params.score_params:q} {output.validation:q} \\
            > {log:q} 2>&1
        """
