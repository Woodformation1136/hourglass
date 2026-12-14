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
LCH = "lch_tenx_batch1"
INTER = f"{PLOT_ROOT}/Inter-species-hourglass"
INTER_CACHE = f"{PLOT_ROOT}/inter_observed_cache"
INTER_EXAMPLE = f"{INTER}/{LCH}/{PTR}/example"
INTER_STATISTICS = f"{INTER}/{LCH}/{PTR}/statistics"
EXAMPLE = f"{INTRA}/{PTR}/example"
PSEUDOTIME_DEC4 = f"{INTRA}/{PTR}/pseudotime_dec4"
PSEUDOTIME_DEC6 = f"{INTRA}/{PTR}/pseudotime_dec6"
UMAP_DEC7 = f"{PLOT_ROOT}/Figures_20261207"
DTW_DEC7 = f"{UMAP_DEC7}/DTW"
INTER_DTW_DEC7 = f"{DTW_DEC7}/Inter-species"
DTW_DEC9 = f"{PLOT_ROOT}/Figures_20261209/Intra-species"
INTER_DTW_DEC9 = f"{PLOT_ROOT}/Figures_20261209/Inter-species"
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
INTER_PREP_RMD = "notebooks/Plotting/prepare_inter_species_plotting.Rmd"
INTER_RMD = "notebooks/Plotting/plotting_Inter-species-hourglass.Rmd"
POOLED_RMD = "notebooks/Plotting/plotting_Pooled-hourglass.Rmd"
INTER_HELPERS = HELPERS + ["notebooks/scripts/plotting_inter_hourglass.R"]
UMAP_DEC7_RMD = "notebooks/Plotting/plotting_UMAP_dec7.Rmd"

# The exact ordered pairs requested by inter_species_summary in Hourglass.smk.
INTER_REFERENCES = [
    "egr_nextseq_batch1",
    "egr_nextseq_batch2",
    "egr_tenx_batch1",
    "ptr_tenx_batch1",
    "ptr_tenx_batch2",
    "ptr_tenx_tsv1",
    "ptr_tenx_tsv2",
    "ptr_tenx_tsv3",
    "ptr_tenx_tsv4",
    "ptr_tenx_tsv5",
]
INTER_SAMPLES = [LCH] + INTER_REFERENCES
INTER_EXAMPLE_SVGS = [
    "Lch1_UMAP.svg",
    "Ptr1_UMAP.svg",
    "Lch1-Ptr1_composition.svg",
    "Lch1-Ptr1_DTW_spearman.svg",
    "Lch1-Ptr1_aligned_similarity_spearman.svg",
    "Lch1_FuEP_marker.svg",
    "Ptr1_FuEP_marker.svg",
]
INTER_STATISTICS_SVGS = [
    "Lch1-Ptr1_permutation_stage.svg",
    "Lch1-Ptr1_bootstrap_stage.svg",
    "Lch1-Ptr1_permutation_H.svg",
    "Lch1-Ptr1_bootstrap_H.svg",
    "Lch1-Ptr1_bootstrap_H_interval.svg",
    "Lch1-Ptr1_bootstrap_H_and_interval.svg",
]
INTRA_EXCLUDED = "Intra-species-hourglass_protoplasting-excluded"
INTER_WORKFLOWS = [
    "Inter-species-hourglass",
    "Inter-species-hourglass_protoplasting-excluded",
]
INTRA_EXCLUDED_SVGS = [
    f"{sp}_{kind}_spearman_pearson.svg"
    for sp in ["Ptr", "Egr", "Lch"]
    for kind in ["permutation", "bootstrap"]
]
INTER_POOLED_SVGS = [
    f"{pair}_{kind}_spearman_pearson.svg"
    for pair in ["Lch-Ptr", "Lch-Egr"]
    for kind in ["permutation", "bootstrap"]
]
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
PSEUDOTIME_DEC4_SVGS = [
    "Ptr1_Pseudotime_01_45062E_7E7F9A_235789.svg",
    "Ptr1_Pseudotime_02_45062E_7E7F9A_465C69.svg",
    "Ptr1_Pseudotime_03_45062E_7E7F9A_334139.svg",
    "Ptr1_Pseudotime_04_45062E_7E7F9A_390099.svg",
    "Ptr1_Pseudotime_05_390099_7E7F9A_45062E.svg",
    "Ptr1_Pseudotime_06_235789_7E7F9A_45062E.svg",
]
PSEUDOTIME_DEC6_SVGS = [
    "Ptr1_Pseudotime_01_45062E_FEF0F9.svg",
    "Ptr1_Pseudotime_02_FFFD82_434371.svg",
    "Ptr1_Pseudotime_03_233D4D_E0CA3C.svg",
    "Ptr1_Pseudotime_04_C0C999_FD96A9.svg",
    "Ptr1_Pseudotime_05_ECFEAA_36ED2E.svg",
    "Ptr1_Pseudotime_06_DDFFD9_ECC8AE.svg",
    "Ptr1_Pseudotime_07_08415C_CC2936.svg",
    "Ptr1_Pseudotime_08_F46036_2E294E.svg",
    "Ptr1_Pseudotime_09_984447_ADD9F4.svg",
]
UMAP_DEC7_SVGS = [
    f"{prefix}_{suffix}.svg"
    for prefix in ["Intra_Ptr1", "Inter_Lch1", "Inter_Ptr1"]
    for suffix in ["UMAP", "Pseudotime_984447_ADD9F4", "Pseudotime_ADD9F4_984447"]
]
DTW_DEC7_SVGS = [
    "Ptr1_DTW_spearman_border_F2F2F2.svg",
    "Ptr1_DTW_spearman_border_FFFFFF.svg",
]
INTER_DTW_DEC7_SVGS = [
    "Lch1-Ptr1_DTW_spearman_border_F2F2F2.svg",
    "Lch1-Ptr1_DTW_spearman_border_FFFFFF.svg",
]
DTW_DEC9_SVGS = [
    "Ptr1_DTW_spearman_with_axes.svg",
    "Ptr1_DTW_spearman_without_axes.svg",
]
INTER_DTW_DEC9_SVGS = [
    "Lch1-Ptr1_DTW_spearman_with_axes.svg",
    "Lch1-Ptr1_DTW_spearman_without_axes.svg",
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
    params.update(config.get("plotting_observed_params", {}))
    params.update(config.get("plotting_observed_by_sample", {}).get(sample, {}))
    params["sample_id"] = sample
    return json.dumps(params)


def saved_score_params(overrides=None):
    return {
        **config.get("plotting_sample_score_params", {}),
        **(overrides or {}),
    }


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


def inter_observed_params(sample):
    sample_config = functions.query(config["samples"], "name", sample)
    return json.dumps({
        "sample_id": sample,
        "path_10x": sample_config["results_old"]["10x"],
        "path_cell_label": f"outputs/Hourglass/transfer_cell_label/{sample}/cell_label.csv",
        "path_orthogroups": "outputs/ortholog_info.csv",
        "keep_only_transfer_pass": True,
        "n_bins": 10,
        "window_mid": 3,
    })


def inter_params(sample1, sample2, plot_set):
    return json.dumps({
        "sample_id_1": sample1,
        "sample_id_2": sample2,
        "plot_set": plot_set,
        "path_cache_1": f"{INTER_CACHE}/{sample1}/observed_plotting.rds",
        "path_cache_2": f"{INTER_CACHE}/{sample2}/observed_plotting.rds",
        "n_bins": 10,
        "window_dtw": 0.5,
        "open.begin": False,
        "open.end": False,
    })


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
    + [f"{MARKERS}/FuEP.svg", f"{MARKERS}/RP.svg"]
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

# 3 Dec requests: updated existing statistical panels and marker dot plots,
# plus the inter-species observed examples and all saved pooled variants.
DEC3_OUTPUTS = (
    [f"{STATISTICS}/{name}" for name in STATISTICS_SVGS]
    + [f"{STATISTICS}/plotting.html", f"{STATISTICS}/Ptr1_observed_H.csv"]
    + [f"{SPECIES}/{name}" for name in SPECIES_SVGS]
    + [f"{SPECIES}/plotting.html", f"{SPECIES}/observed_mean_H.csv"]
    + [f"{MARKERS}/FuEP.svg", f"{MARKERS}/RP.svg", f"{MARKERS}/plotting.html"]
    + expand(INTER + "/markers/{sample}/FuEP_marker_{sample}.svg", sample=INTER_SAMPLES)
    + expand(INTER + "/markers/{sample}/plotting.html", sample=INTER_SAMPLES)
    + expand(INTER + "/markers/{sample}/plot_data_FuEP_marker.csv", sample=INTER_SAMPLES)
    + expand(
        INTER + f"/{LCH}/{{sample2}}/core/aligned_similarity_spearman_pearson.svg",
        sample2=INTER_REFERENCES,
    )
    + expand(INTER + f"/{LCH}/{{sample2}}/core/plotting.html", sample2=INTER_REFERENCES)
    + expand(
        INTER + f"/{LCH}/{{sample2}}/core/plot_data_similarity.csv",
        sample2=INTER_REFERENCES,
    )
    + expand(
        INTER + f"/{LCH}/{{sample2}}/core/observed_score_check.csv",
        sample2=INTER_REFERENCES,
    )
    + [f"{INTER_EXAMPLE}/{name}" for name in INTER_EXAMPLE_SVGS]
    + [
        f"{INTER_EXAMPLE}/plotting.html",
        f"{INTER_EXAMPLE}/plot_data_similarity.csv",
        f"{INTER_EXAMPLE}/plot_data_composition.csv",
        f"{INTER_EXAMPLE}/observed_score_check.csv",
    ]
    + [f"{INTER_STATISTICS}/{name}" for name in INTER_STATISTICS_SVGS]
    + [f"{INTER_STATISTICS}/plotting.html", f"{INTER_STATISTICS}/Lch1-Ptr1_observed_H.csv"]
    + [f"{SPECIES}/{INTRA_EXCLUDED}/{name}" for name in INTRA_EXCLUDED_SVGS]
    + [
        f"{SPECIES}/{INTRA_EXCLUDED}/plotting.html",
        f"{SPECIES}/{INTRA_EXCLUDED}/observed_mean_H.csv",
    ]
    + [
        f"{SPECIES}/{workflow}/{name}"
        for workflow in INTER_WORKFLOWS
        for name in INTER_POOLED_SVGS + ["plotting.html", "observed_mean_H.csv"]
    ]
)


rule all_ppt_dec3:
    input:
        DEC3_OUTPUTS


DEC4_OUTPUTS = [
    f"{PSEUDOTIME_DEC4}/{name}" for name in PSEUDOTIME_DEC4_SVGS
] + [f"{PSEUDOTIME_DEC4}/plotting.html"]


rule all_ppt_dec4:
    input:
        DEC4_OUTPUTS


DEC6_OUTPUTS = [
    f"{PSEUDOTIME_DEC6}/{name}" for name in PSEUDOTIME_DEC6_SVGS
] + [f"{PSEUDOTIME_DEC6}/plotting.html"]


rule all_ppt_dec6:
    input:
        DEC6_OUTPUTS


DEC7_OUTPUTS = (
    [f"{UMAP_DEC7}/{name}" for name in UMAP_DEC7_SVGS]
    + [f"{UMAP_DEC7}/plotting.html"]
    + [f"{DTW_DEC7}/{name}" for name in DTW_DEC7_SVGS]
    + [f"{DTW_DEC7}/plotting.html"]
    + [f"{INTER_DTW_DEC7}/{name}" for name in INTER_DTW_DEC7_SVGS]
    + [
        f"{INTER_DTW_DEC7}/plotting.html",
        f"{INTER_DTW_DEC7}/plot_data_similarity.csv",
        f"{INTER_DTW_DEC7}/observed_score_check.csv",
    ]
)


rule all_ppt_dec7:
    input:
        DEC7_OUTPUTS


DEC9_OUTPUTS = (
    [f"{DTW_DEC9}/{name}" for name in DTW_DEC9_SVGS]
    + [f"{DTW_DEC9}/plotting.html"]
    + [f"{INTER_DTW_DEC9}/{name}" for name in INTER_DTW_DEC9_SVGS]
    + [
        f"{INTER_DTW_DEC9}/plotting.html",
        f"{INTER_DTW_DEC9}/plot_data_similarity.csv",
        f"{INTER_DTW_DEC9}/observed_score_check.csv",
    ]
)


rule all_ppt_dec9:
    input:
        DEC9_OUTPUTS


# Only figures affected by the revised inter-species alignment and its
# saved statistical results. The 9 Dec DTW SVGs are the manuscript versions;
# the 7 Dec alternatives and intra-species figures are intentionally excluded.
REVISED_INTER_PPT_OUTPUTS = (
    expand(
        INTER + f"/{LCH}/{{sample2}}/core/aligned_similarity_spearman_pearson.svg",
        sample2=INTER_REFERENCES,
    )
    + [
        f"{INTER_EXAMPLE}/Lch1-Ptr1_DTW_spearman.svg",
        f"{INTER_EXAMPLE}/Lch1-Ptr1_aligned_similarity_spearman.svg",
    ]
    + [f"{INTER_DTW_DEC9}/{name}" for name in INTER_DTW_DEC9_SVGS]
    + [f"{INTER_STATISTICS}/{name}" for name in INTER_STATISTICS_SVGS]
    + [
        f"{SPECIES}/{workflow}/{name}"
        for workflow in INTER_WORKFLOWS
        for name in INTER_POOLED_SVGS
    ]
)


rule replot_inter_species_ppt:
    input:
        REVISED_INTER_PPT_OUTPUTS


rule all_ppt:
    input:
        PPT_SVGS,
        PPT_REPORTS,
        VALIDATION_REPORTS,
        DEC3_OUTPUTS,
        DEC4_OUTPUTS,
        DEC6_OUTPUTS,
        DEC7_OUTPUTS,
        DEC9_OUTPUTS,


# Keep the earlier full-figure target as an alias.
rule all_figures:
    input:
        PPT_SVGS,
        PPT_REPORTS,
        VALIDATION_REPORTS,
        DEC3_OUTPUTS,
        DEC4_OUTPUTS,
        DEC6_OUTPUTS,
        DEC7_OUTPUTS,
        DEC9_OUTPUTS,


# Only the four figure sets missing from the uploaded Plotting.zip.
# This target never depends on observed-cache preparation.
rule remaining_ppt:
    input:
        [f"{STATISTICS}/{name}" for name in STATISTICS_SVGS],
        [f"{STAGES}/{name}" for name in STAGE_SVGS],
        [f"{SPECIES}/{name}" for name in SPECIES_SVGS],
        f"{MARKERS}/FuEP.svg",
        f"{MARKERS}/RP.svg",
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


rule plot_ptr_pseudotime_dec4:
    container: CONTAINER
    threads: 1
    resources:
        mem_mb=8000,
        runtime=20
    input:
        rmd=INTRA_RMD,
        helpers=HELPERS,
    output:
        html=f"{PSEUDOTIME_DEC4}/plotting.html",
        svgs=[f"{PSEUDOTIME_DEC4}/{name}" for name in PSEUDOTIME_DEC4_SVGS],
    params:
        outdir=PSEUDOTIME_DEC4,
        # Recolour the existing cache only; do not invoke its producer rule.
        render_params=lambda wc: intra_params(PTR, "pseudotime_dec4"),
    log:
        "logs/Plotting/Intra-species-hourglass/ptr_tenx_batch1/pseudotime_dec4.log"
    shell:
        """
        Rscript notebooks/scripts/render_plotting.R \\
            {input.rmd:q} {params.outdir:q} {params.render_params:q} \\
            > {log:q} 2>&1
        """


rule plot_ptr_pseudotime_dec6:
    container: CONTAINER
    threads: 1
    resources:
        mem_mb=8000,
        runtime=20
    input:
        rmd=INTRA_RMD,
        helpers=HELPERS,
    output:
        html=f"{PSEUDOTIME_DEC6}/plotting.html",
        svgs=[f"{PSEUDOTIME_DEC6}/{name}" for name in PSEUDOTIME_DEC6_SVGS],
    params:
        outdir=PSEUDOTIME_DEC6,
        # Recolour the existing cache only; do not invoke its producer rule.
        render_params=lambda wc: intra_params(PTR, "pseudotime_dec6"),
    log:
        "logs/Plotting/Intra-species-hourglass/ptr_tenx_batch1/pseudotime_dec6.log"
    shell:
        """
        Rscript notebooks/scripts/render_plotting.R \\
            {input.rmd:q} {params.outdir:q} {params.render_params:q} \\
            > {log:q} 2>&1
        """


rule plot_umap_dec7:
    container: CONTAINER
    threads: 1
    resources:
        mem_mb=8000,
        runtime=20
    input:
        rmd=UMAP_DEC7_RMD,
        helpers=INTER_HELPERS,
    output:
        html=f"{UMAP_DEC7}/plotting.html",
        svgs=[f"{UMAP_DEC7}/{name}" for name in UMAP_DEC7_SVGS],
    params:
        outdir=UMAP_DEC7,
        # Read existing caches only, without invoking their producer rules.
        render_params=json.dumps({
            "path_cache_intra_ptr": f"{CACHE}/{PTR}/observed_plotting.rds",
            "path_cache_inter_lch": f"{INTER_CACHE}/{LCH}/observed_plotting.rds",
            "path_cache_inter_ptr": f"{INTER_CACHE}/{PTR}/observed_plotting.rds",
        }),
    log:
        "logs/Plotting/Figures_20261207.log"
    shell:
        """
        Rscript notebooks/scripts/render_plotting.R \\
            {input.rmd:q} {params.outdir:q} {params.render_params:q} \\
            > {log:q} 2>&1
        """


rule plot_ptr_dtw_dec7:
    container: CONTAINER
    threads: 1
    resources:
        mem_mb=8000,
        runtime=20
    input:
        rmd=INTRA_RMD,
        helpers=HELPERS,
    output:
        html=f"{DTW_DEC7}/plotting.html",
        svgs=[f"{DTW_DEC7}/{name}" for name in DTW_DEC7_SVGS],
    params:
        outdir=DTW_DEC7,
        # Read the existing cache only; do not invoke its producer rule.
        render_params=lambda wc: intra_params(PTR, "dtw_dec7"),
    log:
        "logs/Plotting/Figures_20261207/DTW.log"
    shell:
        """
        Rscript notebooks/scripts/render_plotting.R \\
            {input.rmd:q} {params.outdir:q} {params.render_params:q} \\
            > {log:q} 2>&1
        """


rule plot_ptr_dtw_dec9:
    container: CONTAINER
    threads: 1
    resources:
        mem_mb=8000,
        runtime=20
    input:
        rmd=INTRA_RMD,
        helpers=HELPERS,
    output:
        html=f"{DTW_DEC9}/plotting.html",
        svgs=[f"{DTW_DEC9}/{name}" for name in DTW_DEC9_SVGS],
    params:
        outdir=DTW_DEC9,
        # Read the existing cache only; do not invoke its producer rule.
        render_params=lambda wc: intra_params(PTR, "dtw_dec9"),
    log:
        "logs/Plotting/Figures_20261209/DTW.log"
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
        rp=f"{MARKERS}/RP.svg",
    params:
        outdir=MARKERS,
        render_params=lambda wc: json.dumps({
            **config.get("plotting_marker_params", {}),
            "marker_sets": ["Fusiform Early Precursor", "Ray Precursor"],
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
    log:
        "logs/Plotting/validation/{sample}.log"
    shell:
        """
        Rscript {input.script:q} \\
            {wildcards.sample:q} {input.cache:q} \\
            {params.key_spearman:q} {params.key_pearson:q} \\
            {output.validation:q} \\
            > {log:q} 2>&1
        """


# ------------------------------------------------------------------------------
# Inter-species plotting: original analysis outputs are read-only. The only
# expensive new computation is the observed fusiform-to-fiber trajectory,
# cached once per sample and shared by all ordered pairs and metrics.

rule prepare_inter_hourglass_observed:
    container: CONTAINER
    threads: 2
    resources:
        mem_mb=32000,
        runtime=60
    input:
        rmd=INTER_PREP_RMD,
        helpers=IO_HELPERS,
        analysis_functions="notebooks/scripts/hourglass_analysis.R",
    output:
        html=INTER_CACHE + "/{sample}/plotting.html",
        cache=INTER_CACHE + "/{sample}/observed_plotting.rds",
    wildcard_constraints:
        sample="|".join(INTER_SAMPLES)
    params:
        outdir=lambda wc: f"{INTER_CACHE}/{wc.sample}",
        render_params=lambda wc: inter_observed_params(wc.sample),
    log:
        "logs/Plotting/inter_observed_cache/{sample}.log"
    shell:
        """
        Rscript notebooks/scripts/render_plotting.R \\
            {input.rmd:q} {params.outdir:q} {params.render_params:q} \\
            > {log:q} 2>&1
        """


rule plot_inter_marker_profile:
    container: CONTAINER
    threads: 1
    resources:
        mem_mb=4000,
        runtime=20
    input:
        rmd=INTER_RMD,
        helpers=INTER_HELPERS,
        cache=INTER_CACHE + "/{sample}/observed_plotting.rds",
    output:
        html=INTER + "/markers/{sample}/plotting.html",
        marker=INTER + "/markers/{sample}/FuEP_marker_{sample}.svg",
        data=INTER + "/markers/{sample}/plot_data_FuEP_marker.csv",
    wildcard_constraints:
        sample="|".join(INTER_SAMPLES)
    params:
        outdir=lambda wc: f"{INTER}/markers/{wc.sample}",
        render_params=lambda wc: inter_params(wc.sample, PTR, "marker"),
    log:
        "logs/Plotting/Inter-species-hourglass/markers/{sample}.log"
    shell:
        """
        Rscript notebooks/scripts/render_plotting.R \\
            {input.rmd:q} {params.outdir:q} {params.render_params:q} \\
            > {log:q} 2>&1
        """


rule plot_inter_species_hourglass:
    container: CONTAINER
    threads: 1
    resources:
        mem_mb=8000,
        runtime=20
    input:
        rmd=INTER_RMD,
        helpers=INTER_HELPERS,
        analysis_functions="notebooks/scripts/hourglass_analysis.R",
        cache1=f"{INTER_CACHE}/{LCH}/observed_plotting.rds",
        cache2=INTER_CACHE + "/{sample2}/observed_plotting.rds",
    output:
        html=INTER + f"/{LCH}/{{sample2}}/core/plotting.html",
        similarity=INTER + f"/{LCH}/{{sample2}}/core/aligned_similarity_spearman_pearson.svg",
        data=INTER + f"/{LCH}/{{sample2}}/core/plot_data_similarity.csv",
        validation=INTER + f"/{LCH}/{{sample2}}/core/observed_score_check.csv",
    wildcard_constraints:
        sample2="|".join(INTER_REFERENCES)
    params:
        outdir=lambda wc: f"{INTER}/{LCH}/{wc.sample2}/core",
        render_params=lambda wc: inter_params(LCH, wc.sample2, "core"),
    log:
        f"logs/Plotting/Inter-species-hourglass/{LCH}/{{sample2}}/core.log"
    shell:
        """
        Rscript notebooks/scripts/render_plotting.R \\
            {input.rmd:q} {params.outdir:q} {params.render_params:q} \\
            > {log:q} 2>&1
        """


rule plot_inter_example:
    container: CONTAINER
    threads: 1
    resources:
        mem_mb=8000,
        runtime=20
    input:
        rmd=INTER_RMD,
        helpers=INTER_HELPERS,
        analysis_functions="notebooks/scripts/hourglass_analysis.R",
        cache1=f"{INTER_CACHE}/{LCH}/observed_plotting.rds",
        cache2=f"{INTER_CACHE}/{PTR}/observed_plotting.rds",
    output:
        html=f"{INTER_EXAMPLE}/plotting.html",
        svgs=[f"{INTER_EXAMPLE}/{name}" for name in INTER_EXAMPLE_SVGS],
        data=f"{INTER_EXAMPLE}/plot_data_similarity.csv",
        composition=f"{INTER_EXAMPLE}/plot_data_composition.csv",
        validation=f"{INTER_EXAMPLE}/observed_score_check.csv",
    params:
        outdir=INTER_EXAMPLE,
        render_params=lambda wc: inter_params(LCH, PTR, "example"),
    log:
        f"logs/Plotting/Inter-species-hourglass/{LCH}/{PTR}/example.log"
    shell:
        """
        Rscript notebooks/scripts/render_plotting.R \\
            {input.rmd:q} {params.outdir:q} {params.render_params:q} \\
            > {log:q} 2>&1
        """


rule plot_inter_dtw_dec7:
    container: CONTAINER
    threads: 1
    resources:
        mem_mb=8000,
        runtime=20
    input:
        rmd=INTER_RMD,
        helpers=INTER_HELPERS,
        analysis_functions="notebooks/scripts/hourglass_analysis.R",
    output:
        html=f"{INTER_DTW_DEC7}/plotting.html",
        svgs=[f"{INTER_DTW_DEC7}/{name}" for name in INTER_DTW_DEC7_SVGS],
        data=f"{INTER_DTW_DEC7}/plot_data_similarity.csv",
        validation=f"{INTER_DTW_DEC7}/observed_score_check.csv",
    params:
        outdir=INTER_DTW_DEC7,
        # Read the existing sample caches; do not invoke their producer rules.
        render_params=lambda wc: inter_params(LCH, PTR, "dtw_dec7"),
    log:
        "logs/Plotting/Figures_20261207/DTW_inter.log"
    shell:
        """
        Rscript notebooks/scripts/render_plotting.R \\
            {input.rmd:q} {params.outdir:q} {params.render_params:q} \\
            > {log:q} 2>&1
        """


rule plot_inter_dtw_dec9:
    container: CONTAINER
    threads: 1
    resources:
        mem_mb=8000,
        runtime=20
    input:
        rmd=INTER_RMD,
        helpers=INTER_HELPERS,
        analysis_functions="notebooks/scripts/hourglass_analysis.R",
        cache1=f"{INTER_CACHE}/{LCH}/observed_plotting.rds",
        cache2=f"{INTER_CACHE}/{PTR}/observed_plotting.rds",
    output:
        html=f"{INTER_DTW_DEC9}/plotting.html",
        svgs=[f"{INTER_DTW_DEC9}/{name}" for name in INTER_DTW_DEC9_SVGS],
        data=f"{INTER_DTW_DEC9}/plot_data_similarity.csv",
        validation=f"{INTER_DTW_DEC9}/observed_score_check.csv",
    params:
        outdir=INTER_DTW_DEC9,
        # Cache producers are dependencies: DTW cannot start before they finish.
        render_params=lambda wc: inter_params(LCH, PTR, "dtw_dec9"),
    log:
        "logs/Plotting/Figures_20261209/DTW_inter.log"
    shell:
        """
        Rscript notebooks/scripts/render_plotting.R \\
            {input.rmd:q} {params.outdir:q} {params.render_params:q} \\
            > {log:q} 2>&1
        """


rule plot_inter_statistics:
    container: CONTAINER
    threads: 1
    resources:
        mem_mb=4000,
        runtime=20
    input:
        rmd=INTER_RMD,
        helpers=INTER_HELPERS,
    output:
        html=f"{INTER_STATISTICS}/plotting.html",
        svgs=[f"{INTER_STATISTICS}/{name}" for name in INTER_STATISTICS_SVGS],
        summary=f"{INTER_STATISTICS}/Lch1-Ptr1_observed_H.csv",
    params:
        outdir=INTER_STATISTICS,
        render_params=lambda wc: inter_params(LCH, PTR, "statistics"),
    log:
        f"logs/Plotting/Inter-species-hourglass/{LCH}/{PTR}/statistics.log"
    shell:
        """
        Rscript notebooks/scripts/render_plotting.R \\
            {input.rmd:q} {params.outdir:q} {params.render_params:q} \\
            > {log:q} 2>&1
        """


rule plot_species_hourglass_excluded:
    container: CONTAINER
    threads: 1
    resources:
        mem_mb=8000,
        runtime=20
    input:
        rmd=POOLED_RMD,
        helpers=INTER_HELPERS,
    output:
        html=f"{SPECIES}/{INTRA_EXCLUDED}/plotting.html",
        svgs=[f"{SPECIES}/{INTRA_EXCLUDED}/{name}" for name in INTRA_EXCLUDED_SVGS],
        summary=f"{SPECIES}/{INTRA_EXCLUDED}/observed_mean_H.csv",
    params:
        outdir=f"{SPECIES}/{INTRA_EXCLUDED}",
        render_params=lambda wc: json.dumps({"analysis_id": INTRA_EXCLUDED}),
    log:
        f"logs/Plotting/species_hourglass/{INTRA_EXCLUDED}.log"
    shell:
        """
        Rscript notebooks/scripts/render_plotting.R \\
            {input.rmd:q} {params.outdir:q} {params.render_params:q} \\
            > {log:q} 2>&1
        """


rule plot_inter_pooled_hourglass:
    container: CONTAINER
    threads: 1
    resources:
        mem_mb=8000,
        runtime=20
    input:
        rmd=POOLED_RMD,
        helpers=INTER_HELPERS,
    output:
        html=SPECIES + "/{inter_workflow}/plotting.html",
        svgs=[SPECIES + "/{inter_workflow}/" + name for name in INTER_POOLED_SVGS],
        summary=SPECIES + "/{inter_workflow}/observed_mean_H.csv",
    wildcard_constraints:
        inter_workflow=r"Inter-species-hourglass(_protoplasting-excluded)?"
    params:
        outdir=lambda wc: f"{SPECIES}/{wc.inter_workflow}",
        render_params=lambda wc: json.dumps({"analysis_id": wc.inter_workflow}),
    log:
        "logs/Plotting/species_hourglass/{inter_workflow}.log"
    shell:
        """
        Rscript notebooks/scripts/render_plotting.R \\
            {input.rmd:q} {params.outdir:q} {params.render_params:q} \\
            > {log:q} 2>&1
        """
