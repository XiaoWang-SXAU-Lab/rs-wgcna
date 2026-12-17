//! Internal worker: runs a single WGCNA pipeline step.
//!
//! Usage:
//!   rs-wgcna-worker --job-dir <dir> --step <filter|soft_threshold|network> [--threads N]
//!
//! The job directory holds the uploaded inputs and per-step outputs (which also
//! serve as the step-by-step cache). Progress is written to `<job-dir>/progress.json`.

use std::collections::BTreeMap;
use std::io::Write;
use std::path::{Path, PathBuf};

use faer::Mat;
use serde::{Deserialize, Serialize};

use rs_wgcna::correlation::pearson;
use rs_wgcna::clustering::{cmeans, cmeans_validity, kmeans, kmeans_wss, relabel_by_size};
use rs_wgcna::eigengene::module_eigengene;
use rs_wgcna::filter::{
    low_expression_mask, normalize, top_genes_by, FilterMethod, NormalizeMethod,
};
use rs_wgcna::hclust::{hclust_average, HClust};
use rs_wgcna::io::{read_expression, read_trait_aligned, write_expression};
use rs_wgcna::kme::kme;
use rs_wgcna::kwithin::full_module_kwithin;
use rs_wgcna::hub_priority::{aggregate_priority, rank_round, RankRound};
use rs_wgcna::module_trait::module_trait_cor;
use rs_wgcna::network::{NetworkType, TomDenom, TomType};
use rs_wgcna::pipeline::blockwise_modules_with_tree;
use rs_wgcna::resampling::{resample_indices, Resampling, SplitMix64};
use rs_wgcna::sft::{pick_soft_threshold, scale_free_check};
use rs_wgcna::progress::{Reporter, Throttled};
use rs_wgcna::pipeline::blockwise_modules_with_tree_and_progress;
use std::sync::Arc;
use rs_wgcna::stats::pearson_vec;
use rs_wgcna::tom::tom_from_cor;

// ---------------------------------------------------------------------------
// Parameters (read from <job-dir>/params.json)
// ---------------------------------------------------------------------------

#[derive(Debug, Deserialize, Default)]
struct Params {
    #[serde(default)]
    filter: FilterParams,
    #[serde(default)]
    soft_threshold: SoftThresholdParams,
    #[serde(default)]
    network: NetworkParams,
    #[serde(default)]
    module_trait: ModuleTraitParams,
    #[serde(default)]
    module_detail: ModuleDetailParams,
    #[serde(default)]
    hub: HubParams,
    #[serde(default)]
    rean: ReanParams,
    #[serde(default)]
    hub_priority: HubPriorityParams,
    #[serde(default)]
    focused_features: FocusedFeaturesParams,
    #[serde(default)]
    overview: OverviewParams,
    #[serde(default)]
    cluster: ClusterParams,
}

#[derive(Debug, Deserialize)]
#[serde(default)]
struct FilterParams {
    data_type: String, // count | expected_count | normalized_count | peak_area | protein_abundance
    normalize_method: String, // raw | log10p1 | log
    n_keep: usize,
    filter_method: String, // mad | var
    sample_percentage: f64,
    cutoff: f64,
    exclude_samples: Vec<String>,
}

impl Default for FilterParams {
    fn default() -> Self {
        FilterParams {
            data_type: "count".into(),
            normalize_method: "log10p1".into(),
            n_keep: 8000,
            filter_method: "mad".into(),
            sample_percentage: 0.0,
            cutoff: 1.0,
            exclude_samples: Vec::new(),
        }
    }
}

#[derive(Debug, Deserialize)]
#[serde(default)]
struct SoftThresholdParams {
    network_type: String, // unsigned | signed | signed hybrid
    rsquared_cut: f64,
}

impl Default for SoftThresholdParams {
    fn default() -> Self {
        SoftThresholdParams {
            network_type: "unsigned".into(),
            rsquared_cut: 0.85,
        }
    }
}

#[derive(Debug, Deserialize)]
#[serde(default)]
struct NetworkParams {
    power: f64,
    network_type: String,
    tom_type: String,
    tom_denom: String,
    min_module_size: usize,
    merge_cut_height: f64,
    deep_split: usize,
    detect_cut_height: f64,
}

impl Default for NetworkParams {
    fn default() -> Self {
        NetworkParams {
            power: 6.0,
            network_type: "unsigned".into(),
            tom_type: "signed".into(),
            tom_denom: "min".into(),
            min_module_size: 30,
            merge_cut_height: 0.25,
            deep_split: 2,
            detect_cut_height: 0.995,
        }
    }
}

#[derive(Debug, Deserialize)]
#[serde(default)]
struct ModuleTraitParams {
    trait_source: String, // "uploaded"（上传的 trait 表）| "sample_info"（由 sample_info 生成）
    trait_column: String, // sample_info 中用于 one-hot 的列，如 "group" / "condition" / "time_h"
}

impl Default for ModuleTraitParams {
    fn default() -> Self {
        ModuleTraitParams {
            trait_source: "uploaded".into(),
            trait_column: String::new(),
        }
    }
}

#[derive(Debug, Deserialize)]
#[serde(default)]
struct ModuleDetailParams {
    select_module: String,
    select_trait: String,
}

impl Default for ModuleDetailParams {
    fn default() -> Self {
        ModuleDetailParams {
            select_module: String::new(),
            select_trait: String::new(),
        }
    }
}

#[derive(Debug, Deserialize)]
#[serde(default)]
struct HubParams {
    select_module: String,
    select_trait: String,
    kme_cutoff: f64,
    gs_cutoff: f64,
    weight_threshold: f64,
    power: f64,
    top_n_neighbors: usize,
    max_hubs: usize,
}

impl Default for HubParams {
    fn default() -> Self {
        HubParams {
            select_module: String::new(),
            select_trait: String::new(),
            kme_cutoff: 0.8,
            gs_cutoff: 0.0,
            weight_threshold: 0.02,
            power: 6.0,
            top_n_neighbors: 20,
            max_hubs: 30,
        }
    }
}

// ReanParams drives the R-EAN (Reliability- and Evidence-Aware Network) analysis.
// The first implemented metric is edge_stability: bootstrap-resampled TOM edge
// existence frequency over the hub-network node set.
#[derive(Debug, Deserialize)]
#[serde(default)]
struct ReanParams {
    select_module: String,
    n_bootstraps: usize,
    seed: u64,
}

impl Default for ReanParams {
    fn default() -> Self {
        ReanParams {
            select_module: String::new(),
            n_bootstraps: 100,
            seed: 42,
        }
    }
}

#[derive(Debug, Deserialize)]
#[serde(default)]
struct HubPriorityParams {
    select_module: String,
    n_bootstraps: usize,
    seed: u64,
    top_k: usize,
    resampling: String, // "iid" | "stratified"
    strata_column: String,
    design_confirmed: bool,
    trait_source: String, // "none" for the MVP
    trait_column: String,
    trait_kind: String,
    trait_reference: String,
    trait_comparison: String,
    tie_tol: f64,
}

impl Default for HubPriorityParams {
    fn default() -> Self {
        HubPriorityParams {
            select_module: String::new(),
            n_bootstraps: 200,
            seed: 42,
            top_k: 10,
            resampling: "iid".into(),
            strata_column: String::new(),
            design_confirmed: false,
            trait_source: "none".into(),
            trait_column: String::new(),
            trait_kind: "none".into(),
            trait_reference: String::new(),
            trait_comparison: String::new(),
            tie_tol: 1e-9,
        }
    }
}


// Focused features: a user-supplied gene or gene set drives a local co-expression
// subnetwork. No trait or module-trait result is required. It is independent of
// the hub step and may span several modules (node colour is the module colour).
#[derive(Debug, Deserialize)]
#[serde(default)]
struct FocusedFeaturesParams {
    genes: String,
    top_neighbors: usize,
    weight_threshold: f64,
    max_nodes: usize,
}

impl Default for FocusedFeaturesParams {
    fn default() -> Self {
        FocusedFeaturesParams {
            genes: String::new(),
            top_neighbors: 20,
            weight_threshold: 0.02,
            max_nodes: 400,
        }
    }
}

// OverviewParams drives the "module overview" network: it keeps the top-P% of
// within-module edges (per module) and the top-P% of cross-module edges, so
// small modules keep their strongest edges instead of being wiped out by a
// global weight threshold.
#[derive(Debug, Deserialize)]
#[serde(default)]
struct OverviewParams {
    edge_percentile: f64, // keep top P% of edges per module / cross-module (0-100)
}

impl Default for OverviewParams {
    fn default() -> Self {
        OverviewParams { edge_percentile: 10.0 }
    }
}

// ClusterParams drives the KMeans / fuzzy c-means comparison.
#[derive(Debug, Deserialize)]
#[serde(default)]
struct ClusterParams {
    method: String, // kmeans | cmeans
    k: usize,       // 0 = auto (elbow / validity)
    seed: u64,
    kmax: usize,
}

impl Default for ClusterParams {
    fn default() -> Self {
        ClusterParams {
            method: "kmeans".into(),
            k: 0,
            seed: 42,
            kmax: 12,
        }
    }
}

// ---------------------------------------------------------------------------
// Output types
// ---------------------------------------------------------------------------

#[derive(Serialize)]
struct SftOutput {
    power_estimate: Option<f64>,
    power_source: String, // "estimate"（R² 达标）| "experience"（经验兜底）
    network_type: String,
    fit_indices: Vec<FitIndex>,
    scale_free_check: ScaleFreeCheckOutput,
}

#[derive(Serialize)]
struct ScaleFreeCheckOutput {
    power: f64,
    hist_mids: Vec<f64>,
    hist_counts: Vec<f64>,
    log_k: Vec<f64>,
    log_p: Vec<f64>,
    intercept: f64,
    slope: f64,
    adj_r2: f64,
}

#[derive(Serialize)]
struct FitIndex {
    power: f64,
    rsq: f64,
    slope: f64,
    truncated_rsq: f64,
    mean_k: f64,
    median_k: f64,
    max_k: f64,
}

#[derive(Serialize)]
struct ModulesOutput {
    genes: Vec<String>,
    colors: Vec<String>,
    module_sizes: BTreeMap<String, usize>,
    dendrogram: DendrogramOutput,
}

#[derive(Serialize)]
struct DendrogramOutput {
    merge: Vec<(i32, i32)>,
    height: Vec<f64>,
    order: Vec<i32>,
}

impl From<&HClust> for DendrogramOutput {
    fn from(h: &HClust) -> Self {
        DendrogramOutput {
            merge: h.merge.clone(),
            height: h.height.clone(),
            order: h.order.clone(),
        }
    }
}

/// Minimal view of step3_modules.json needed by downstream steps.
#[derive(Deserialize, Default)]
struct ModulesJson {
    #[serde(default)]
    genes: Vec<String>,
    #[serde(default)]
    colors: Vec<String>,
}

#[derive(Serialize, Deserialize)]
struct MtaitOutput {
    modules: Vec<String>,
    traits: Vec<String>,
    cor: Vec<Vec<f64>>,
    p: Vec<Vec<f64>>,
    eigengenes: Vec<Vec<f64>>,
    genes: Vec<String>,
    kme: Vec<Vec<f64>>,
}

#[derive(Serialize)]
struct DetailOutput {
    module: String,
    trait_name: String,
    genes: Vec<String>,
    gs: Vec<f64>,
    mm: Vec<f64>,
    expression: Vec<Vec<f64>>,
    eigengene: Vec<f64>,
    samples: Vec<String>,
}

#[derive(Serialize)]
struct HubGene {
    gene: String,
    kme: f64,
    gs: f64,
    /// Standard kWithin: sum of adjacency over the full module (non-diagonal).
    module_kwithin: f64,
}

#[derive(Serialize)]
struct NetNode {
    id: String,
    color: String,
    kme: f64,
    gs: f64,
    degree: usize,
    /// Sum of all non-diagonal TOM weights within the extracted node set. This is
    /// NOT the standard WGCNA "kWithin"; it is scoped to the extracted node set.
    extracted_tom_strength: f64,
    /// Standard kWithin: sum of adjacency over the full module (non-diagonal).
    module_kwithin: f64,
    /// Scientific hub (passes the |kME| / conditional |GS| 判定).
    is_hub: bool,
    /// Network seed (top max_hubs of the scientific hubs; the network is built around these).
    is_seed: bool,
}

#[derive(Serialize)]
struct NetEdge {
    source: String,
    target: String,
    weight: f64,
}

#[derive(Serialize)]
struct NetworkOutput {
    nodes: Vec<NetNode>,
    edges: Vec<NetEdge>,
}

#[derive(Serialize)]
struct HubOutput {
    module: String,
    trait_name: String,
    hub_genes: Vec<HubGene>,
    network: NetworkOutput,
    // Metadata so the UI can distinguish worker-emitted edges from display-level
    // sparsification, and be explicit that the TOM used here is a candidate-pool
    // approximation rather than a submatrix of the full-network TOM.
    raw_edge_count: usize,
    node_count: usize,
    used_threshold: f64,
    tom_scope: String,
    tom_pool_size: usize,
    weight_type: String,
    network_type: String,
    power: f64,
    edge_set_completeness: String,
    selected_trait: String,
    selected_trait_significant: bool,
    // The full candidate pool (gene ids) on which TOM was computed, so R-EAN can
    // bootstrap on the exact same scope.
    candidate_gene_ids: Vec<String>,
    tom_type: String,
    tom_denom: String,
}

#[derive(Serialize)]
struct ReanEdge {
    source: String,
    target: String,
    /// Number of valid bootstrap replicates where this edge passed the threshold.
    pass_count: usize,
    /// pass_count / valid_network_replicates; null when there are no valid replicates.
    stability: Option<f64>,
}

#[derive(Serialize)]
struct ReanOutput {
    module: String,
    n_bootstraps: usize,
    attempted: usize,
    valid: usize,
    invalid: usize,
    invalid_reasons: Vec<ReanInvalidReason>,
    seed: u64,
    threshold: f64,
    power: f64,
    network_type: String,
    tom_type: String,
    tom_denom: String,
    scope: String,
    edges: Vec<ReanEdge>,
}

#[derive(Serialize, Deserialize)]
struct ReanInvalidReason {
    reason: String,
    count: usize,
}

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

fn write_progress(job_dir: &Path, step: &str, status: &str, progress: f64, message: &str) {
    let p = job_dir.join("progress.json");
    if let Ok(mut f) = std::fs::File::create(&p) {
        let json = serde_json::json!({
            "step": step,
            "status": status, // running | done | error
            "progress": progress,
            "message": message,
        });
        let _ = writeln!(f, "{json}");
    }
}

// A missing params.json means "use defaults". A params.json that exists but does
// not parse is an error: silently falling back to defaults would produce a
// "done" run with different numbers than the user selected.
fn read_params(job_dir: &Path) -> Result<Params, String> {
    let path = job_dir.join("params.json");
    match std::fs::read_to_string(&path) {
        Ok(s) => serde_json::from_str(&s)
            .map_err(|e| format!("invalid params.json ({}): {e}", path.display())),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(Params::default()),
        Err(e) => Err(format!("cannot read params.json ({}): {e}", path.display())),
    }
}

fn parse_norm(s: &str) -> NormalizeMethod {
    match s {
        "raw" => NormalizeMethod::Raw,
        "log" => NormalizeMethod::Log,
        "log2p1" => NormalizeMethod::Log2p1,
        "log10" => NormalizeMethod::Log10,
        "log2" => NormalizeMethod::Log2,
        _ => NormalizeMethod::Log10p1,
    }
}

fn parse_filter_method(s: &str) -> FilterMethod {
    match s {
        "var" => FilterMethod::Var,
        _ => FilterMethod::Mad,
    }
}

fn parse_network_type(s: &str) -> NetworkType {
    NetworkType::from_str(s).unwrap_or_else(|_| panic!("无法解析 network_type: '{s}'"))
}

fn parse_tom_type(s: &str) -> TomType {
    TomType::from_str(s).unwrap_or_else(|_| panic!("无法解析 tom_type: '{s}'"))
}

fn parse_tom_denom(s: &str) -> TomDenom {
    TomDenom::from_str(s).unwrap_or_else(|_| panic!("无法解析 tom_denom: '{s}'"))
}

fn read_filtered(job_dir: &Path) -> rs_wgcna::io::ExpData {
    let p = job_dir.join("step1_filtered.tsv");
    read_expression(p.to_str().unwrap()).expect("read step1_filtered.tsv")
}

// ---------------------------------------------------------------------------
// Steps
// ---------------------------------------------------------------------------

fn run_filter(job_dir: &Path, params: &FilterParams) {
    write_progress(job_dir, "filter", "running", 0.0, "normalizing...");
    let mut exp = read_expression(job_dir.join("expr.tsv").to_str().unwrap()).expect("read expr.tsv");
    let n_genes_before = exp.n_genes();
    let n_samples_before = exp.n_samples();

    // Remove excluded (outlier) samples before filtering.
    if !params.exclude_samples.is_empty() {
        let keep_cols: Vec<usize> = (0..exp.n_samples())
            .filter(|&j| !params.exclude_samples.iter().any(|s| *s == exp.samples[j]))
            .collect();
        let mut data = Mat::<f64>::zeros(exp.n_genes(), keep_cols.len());
        let mut samples = Vec::with_capacity(keep_cols.len());
        for (c, &j) in keep_cols.iter().enumerate() {
            for g in 0..exp.n_genes() {
                data[(g, c)] = exp.data[(g, j)];
            }
            samples.push(exp.samples[j].clone());
        }
        exp.data = data;
        exp.samples = samples;
    }

    // vst（DESeq2 方差稳定变换，纯 Rust）用于 raw count；其余用元素级归一化。
    let norm = if params.normalize_method == "vst" {
        rs_wgcna::vst::vst_transform(&exp.data)
    } else {
        normalize(&exp.data, parse_norm(&params.normalize_method))
    };

    write_progress(job_dir, "filter", "running", 0.4, "filtering low-expression genes...");
    // Low-expression filter runs on RAW counts (before normalization), per the
    // WGCNA FAQ recommendation: a gene is noise if its raw count is below
    // `cutoff` in more than `sample_percentage` fraction of samples.
    let keep: Vec<bool> = if params.sample_percentage > 0.0 {
        low_expression_mask(&exp.data, params.cutoff, params.sample_percentage)
    } else {
        vec![true; exp.n_genes()]
    };
    let n_genes_after_low = keep.iter().filter(|&&k| k).count();

    write_progress(job_dir, "filter", "running", 0.7, "selecting top genes...");
    // Select top-N by MAD/Var among the kept genes.
    let (filtered, filtered_genes) = {
        let kept_idx: Vec<usize> = (0..exp.n_genes()).filter(|&i| keep[i]).collect();
        let g = kept_idx.len();
        let n = norm.ncols();
        let mut kept_mat = Mat::<f64>::zeros(g, n);
        for (r, &i) in kept_idx.iter().enumerate() {
            for j in 0..n {
                kept_mat[(r, j)] = norm[(i, j)];
            }
        }
        let kept_names: Vec<String> = kept_idx.iter().map(|&i| exp.genes[i].clone()).collect();
        let top = top_genes_by(&kept_mat, params.n_keep.min(g), parse_filter_method(&params.filter_method));
        let mut out = Mat::<f64>::zeros(top.len(), n);
        let mut out_names = Vec::with_capacity(top.len());
        for (r, &ti) in top.iter().enumerate() {
            for j in 0..n {
                out[(r, j)] = kept_mat[(ti, j)];
            }
            out_names.push(kept_names[ti].clone());
        }
        (out, out_names)
    };

    write_expression(
        job_dir.join("step1_filtered.tsv").to_str().unwrap(),
        &filtered,
        &filtered_genes,
        &exp.samples,
    )
    .expect("write step1_filtered.tsv");

    let mut f = std::fs::File::create(job_dir.join("step1_genes.txt")).expect("create genes.txt");
    for gi in &filtered_genes {
        writeln!(f, "{gi}").unwrap();
    }

    // Sample clustering tree (average-linkage on Euclidean sample distance).
    write_progress(job_dir, "filter", "running", 0.9, "clustering samples...");
    let ns = filtered.ncols();
    let mut diss = Mat::<f64>::zeros(ns, ns);
    for i in 0..ns {
        for j in 0..ns {
            let mut s = 0.0;
            for g in 0..filtered.nrows() {
                let d = filtered[(g, i)] - filtered[(g, j)];
                s += d * d;
            }
            diss[(i, j)] = s.sqrt();
        }
    }
    let tree = hclust_average(&diss);

    let out = serde_json::json!({
        "n_genes_before": n_genes_before,
        "n_genes_after_low": n_genes_after_low,
        "n_genes_final": filtered_genes.len(),
        "n_samples_before": n_samples_before,
        "n_samples": exp.samples.len(),
        "samples": exp.samples,
        "sample_tree": { "merge": tree.merge, "height": tree.height, "order": tree.order },
    });
    write_json(job_dir, "step1_filter.json", &out);

    write_progress(
        job_dir,
        "filter",
        "done",
        1.0,
        &format!("kept {} genes", filtered_genes.len()),
    );
}

/// WGCNA FAQ 经验 power 值：R² 未达标（powerEstimate 为 NA）时兜底。
/// 样本数越少，经验 power 越大（相关性估计噪声更大，需更强幂次）。
fn experience_power(n_samples: usize, nt: NetworkType) -> f64 {
    let signed = matches!(nt, NetworkType::Signed | NetworkType::SignedHybrid);
    if n_samples < 20 {
        if signed { 18.0 } else { 9.0 }
    } else if n_samples < 30 {
        if signed { 16.0 } else { 8.0 }
    } else if n_samples < 40 {
        if signed { 14.0 } else { 7.0 }
    } else {
        if signed { 12.0 } else { 6.0 }
    }
}

fn run_soft_threshold(job_dir: &Path, params: &SoftThresholdParams, threads: usize) {
    write_progress(job_dir, "soft_threshold", "running", 0.2, "computing correlation...");
    let exp = read_filtered(job_dir);
    let nt = parse_network_type(&params.network_type);
    let cor = pearson(&exp.data, threads).expect("correlation");

    write_progress(job_dir, "soft_threshold", "running", 0.7, "scanning powers...");
    // 扫满 1..=20 全部 power，不提前停止。
    let power_vector: Vec<f64> = (1..=20).map(|p| p as f64).collect();
    // One report per power (20 in total); the 0.70..0.98 range is the scan.
    let (power_estimate, rows) = rs_wgcna::sft::pick_soft_threshold_with_progress(
        &cor, nt, &power_vector, params.rsquared_cut, 10, false,
        |idx, count| {
            let frac = 0.70 + 0.28 * (idx as f64 / count as f64);
            write_progress(job_dir, "soft_threshold", "running", frac, &format!("scanning power {}/{}", idx + 1, count));
        },
    );

    // R² 未达标时，用 WGCNA FAQ 经验 power 兜底（同步自 Shiny app 的 getpower 逻辑）。
    let n_samples = exp.data.ncols();
    let (power_estimate, power_source) = match power_estimate {
        Some(p) => (Some(p), "estimate".to_string()),
        None => {
            let ep = experience_power(n_samples, nt);
            (Some(ep), "experience".to_string())
        }
    };

    let fit_indices = rows
        .iter()
        .map(|r| FitIndex {
            power: r[0],
            rsq: r[1],
            slope: r[2],
            truncated_rsq: r[3],
            mean_k: r[4],
            median_k: r[5],
            max_k: r[6],
        })
        .collect();

    // Scale-free topology check for the selected power (connectivity histogram
    // + log-log regression), mirroring the old Shiny powertest.
    let selected_power = power_estimate.expect("power estimate");
    let sfc = scale_free_check(&cor, selected_power, nt, 10, false);

    let out = SftOutput {
        power_estimate,
        power_source,
        network_type: params.network_type.clone(),
        fit_indices,
        scale_free_check: ScaleFreeCheckOutput {
            power: selected_power,
            hist_mids: sfc.hist_mids,
            hist_counts: sfc.hist_counts,
            log_k: sfc.log_k,
            log_p: sfc.log_p,
            intercept: sfc.intercept,
            slope: sfc.slope,
            adj_r2: sfc.adj_r2,
        },
    };
    let s = serde_json::to_string_pretty(&out).unwrap();
    std::fs::write(job_dir.join("step2_sft.json"), s).expect("write step2_sft.json");

    write_progress(job_dir, "soft_threshold", "done", 1.0, "soft threshold selected");
}

fn run_network(job_dir: &Path, params: &NetworkParams, threads: usize) {
    write_progress(job_dir, "network", "running", 0.1, "computing TOM...");
    let exp = read_filtered(job_dir);
    let nt = parse_network_type(&params.network_type);
    let tom_type = parse_tom_type(&params.tom_type);
    let tom_denom = parse_tom_denom(&params.tom_denom);
    let power = params.power;

    // Progress is written at most twice a second and mapped into 0.10..0.95;
    // the remaining range is the final module summary. Nothing here is read by
    // the computation.
    let dir = job_dir.to_path_buf();
    let reporter: Arc<dyn Reporter> = Arc::new(Throttled::new(
        std::time::Duration::from_millis(500),
        move |step: &str, frac: f64, msg: &str| {
            let overall = 0.10 + 0.85 * frac.clamp(0.0, 1.0);
            write_progress(&dir, step, "running", overall, msg);
        },
    ));
    let (colors, tree) = blockwise_modules_with_tree_and_progress(
        &exp.data,
        power,
        nt,
        tom_type,
        tom_denom,
        params.min_module_size,
        params.merge_cut_height,
        params.deep_split,
        params.detect_cut_height,
        threads,
        reporter,
    );

    let mut module_sizes = BTreeMap::new();
    for c in &colors {
        *module_sizes.entry(c.clone()).or_insert(0) += 1;
    }

    let out = ModulesOutput {
        genes: exp.genes.clone(),
        colors,
        module_sizes,
        dendrogram: DendrogramOutput::from(&tree),
    };
    let s = serde_json::to_string(&out).unwrap();
    std::fs::write(job_dir.join("step3_modules.json"), s).expect("write step3_modules.json");

    write_progress(job_dir, "network", "done", 1.0, "module detection done");
}

fn read_json<T: for<'de> Deserialize<'de>>(job_dir: &Path, name: &str) -> T {
    let s = std::fs::read_to_string(job_dir.join(name)).unwrap_or_else(|_| "{}".into());
    serde_json::from_str(&s).unwrap_or_else(|e| panic!("invalid {name}: {e}"))
}


fn split_focused_gene_tokens(raw: &str) -> Vec<String> {
    let mut seen = std::collections::HashSet::new();
    let mut out = Vec::new();
    for token in raw.split(|c: char| {
        c.is_whitespace() || matches!(c, ',' | ';' | '，' | '；')
    }) {
        let token = token.trim();
        if token.is_empty() {
            continue;
        }
        if seen.insert(token.to_string()) {
            out.push(token.to_string());
        }
    }
    out
}

// Focused features: a user-supplied gene/gene set drives a local co-expression
// subnetwork. It does not depend on trait or module-trait results, and may span
// several modules (each node keeps its module colour). The seed genes are kept
// even when no neighbour survives the threshold. Candidate pool = seeds + top
// |Pearson| neighbours up to max_nodes; TOM is computed inside that pool (the
// same candidate-pool convention as the hub network), then nodes are seeds plus
// each seed's top-N TOM neighbours. Edges are the induced thresholded TOM graph
// of those nodes. Input genes absent from the current filtered network universe
// are reported in warnings/excluded_genes, never silently ignored.
fn run_focused_features(
    job_dir: &Path,
    params: &FocusedFeaturesParams,
    net_params: &NetworkParams,
    threads: usize,
) {
    use std::collections::{HashMap, HashSet};

    write_progress(job_dir, "focused_features", "running", 0.05, "reading filtered expression...");
    let exp = read_filtered(job_dir);
    let mj: ModulesJson = read_json(job_dir, "step3_modules.json");
    let g = exp.n_genes();
    if mj.colors.len() != g || mj.genes.len() != g {
        panic!(
            "focused_features: step3_modules.json genes/colors length mismatch ({} vs {})",
            mj.genes.len(), g
        );
    }
    let tokens = split_focused_gene_tokens(&params.genes);
    if tokens.is_empty() {
        panic!("focused_features: no gene IDs were provided");
    }
    let max_nodes = params.max_nodes.max(1);
    let top_neighbors = params.top_neighbors.max(1);

    let mut lower: HashMap<String, usize> = HashMap::with_capacity(g);
    for i in 0..g {
        lower.entry(exp.genes[i].to_lowercase()).or_insert(i);
    }
    let mut matched_idx: Vec<usize> = Vec::new();
    let mut seen_idx: HashSet<usize> = HashSet::new();
    let mut matched_genes: Vec<String> = Vec::new();
    let mut excluded: Vec<String> = Vec::new();
    for token in &tokens {
        match lower.get(&token.to_lowercase()).copied() {
            Some(i) => {
                if seen_idx.insert(i) {
                    matched_idx.push(i);
                    matched_genes.push(exp.genes[i].clone());
                }
            }
            None => excluded.push(token.clone()),
        }
    }
    let mut warnings: Vec<String> = Vec::new();
    if !excluded.is_empty() {
        warnings.push(format!(
            "Excluded {} input gene(s) not in the current network gene universe (filtered out or unrecognized): {}",
            excluded.len(),
            excluded.iter().take(50).cloned().collect::<Vec<_>>().join(", ")
        ));
    }
    if matched_idx.is_empty() {
        let result = serde_json::json!({
            "input_genes": tokens,
            "matched_genes": matched_genes,
            "excluded_genes": excluded,
            "warnings": warnings,
            "modules": [],
            "cross_module": false,
            "network": {"nodes": [], "edges": []},
            "network_type": net_params.network_type,
            "power": net_params.power,
            "tom_type": net_params.tom_type,
            "tom_denom": net_params.tom_denom,
            "weight_threshold": params.weight_threshold,
            "top_neighbors": top_neighbors,
            "max_nodes": max_nodes,
            "candidate_pool_size": 0,
            "matched_count": 0,
            "excluded_count": excluded.len(),
            "tom_scope": "focused_candidate_pool",
            "method_version": "focused-features-v1",
            "n_nodes": 0,
            "n_edges": 0,
        });
        write_json(job_dir, "step9_focused_features.json", &result);
        write_progress(job_dir, "focused_features", "done", 1.0, "focused features network done");
        return;
    }
    if matched_idx.len() > max_nodes {
        panic!(
            "focused_features: {} input genes matched but max_nodes is {}; reduce the gene set or raise max_nodes",
            matched_idx.len(), max_nodes
        );
    }

    write_progress(job_dir, "focused_features", "running", 0.2, "correlating candidate pool...");
    let ns = exp.n_samples();
    let matched_set: HashSet<usize> = matched_idx.iter().copied().collect();
    let mut best = vec![-1.0f64; g];
    for &si in &matched_idx {
        let a: Vec<f64> = (0..ns).map(|j| exp.data[(si, j)]).collect();
        for gi in 0..g {
            if matched_set.contains(&gi) {
                continue;
            }
            let b: Vec<f64> = (0..ns).map(|j| exp.data[(gi, j)]).collect();
            let c = pearson_vec(&a, &b).abs();
            if c.is_finite() && c > best[gi] {
                best[gi] = c;
            }
        }
    }
    let mut order: Vec<usize> = (0..g).filter(|i| !matched_set.contains(i)).collect();
    order.sort_by(|&a, &b| {
        best[b]
            .partial_cmp(&best[a])
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| exp.genes[a].cmp(&exp.genes[b]))
    });
    let room = max_nodes.saturating_sub(matched_idx.len());
    let mut candidate: Vec<usize> = matched_idx.clone();
    candidate.extend(order.into_iter().take(room));
    let candidate_pool_size = candidate.len();
    let cand_pos: HashMap<usize, usize> = candidate.iter().enumerate().map(|(i, &gi)| (gi, i)).collect();
    let seed_pos: HashSet<usize> = matched_idx.iter().filter_map(|gi| cand_pos.get(gi).copied()).collect();

    let mut node_pos: HashSet<usize> = seed_pos.clone();
    let mut tom: Option<Mat<f64>> = None;
    if candidate.len() > 1 {
        write_progress(job_dir, "focused_features", "running", 0.45, "computing focused TOM...");
        let sub = Mat::from_fn(candidate.len(), ns, |i, j| exp.data[(candidate[i], j)]);
        let cor = pearson(&sub, threads).expect("focused_features: pearson");
        let t = tom_from_cor(
            &cor,
            net_params.power,
            parse_network_type(&net_params.network_type),
            parse_tom_type(&net_params.tom_type),
            parse_tom_denom(&net_params.tom_denom),
            threads,
        );
        for &sp in &seed_pos {
            let mut nb: Vec<(usize, f64)> = (0..candidate.len())
                .filter(|&b| b != sp && !seed_pos.contains(&b))
                .map(|b| (b, t[(sp, b)]))
                .filter(|(_, w)| *w > params.weight_threshold)
                .collect();
            nb.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));
            for &(b, _) in nb.iter().take(top_neighbors) {
                node_pos.insert(b);
            }
        }
        tom = Some(t);
    }
    let mut node_vec: Vec<usize> = node_pos.iter().copied().collect();
    node_vec.sort_unstable();
    let mut degree = vec![0usize; candidate.len()];
    let mut strength = vec![0.0f64; candidate.len()];
    let mut edges: Vec<NetEdge> = Vec::new();
    if let Some(t) = &tom {
        write_progress(job_dir, "focused_features", "running", 0.8, "extracting focused edges...");
        for i in 0..node_vec.len() {
            for j in (i + 1)..node_vec.len() {
                let a = node_vec[i];
                let b = node_vec[j];
                let w = t[(a, b)];
                if w > params.weight_threshold {
                    degree[a] += 1;
                    degree[b] += 1;
                    edges.push(NetEdge {
                        source: exp.genes[candidate[a]].clone(),
                        target: exp.genes[candidate[b]].clone(),
                        weight: w,
                    });
                }
            }
        }
        for &a in &node_vec {
            strength[a] = node_vec
                .iter()
                .filter(|&&b| b != a)
                .map(|&b| t[(a, b)])
                .sum();
        }
        if edges.is_empty() {
            warnings.push("No coexpression edge passed the current weight threshold; lower weight_threshold or add genes.".to_string());
        }
    } else {
        warnings.push("Only one matched gene: no candidate neighbours were available to build edges.".to_string());
    }
    if node_pos.len() == seed_pos.len() && candidate.len() > 1 {
        warnings.push("No TOM neighbour passed the threshold for the matched seed gene(s).".to_string());
    }

    let mut module_set = std::collections::BTreeSet::new();
    for &p in &node_vec {
        module_set.insert(mj.colors[candidate[p]].clone());
    }
    let modules: Vec<String> = module_set.into_iter().collect();
    let cross_module = modules.len() > 1;
    let nodes: Vec<serde_json::Value> = node_vec
        .iter()
        .map(|&p| {
            serde_json::json!({
                "id": exp.genes[candidate[p]],
                "color": mj.colors[candidate[p]],
                "degree": degree[p],
                "extracted_tom_strength": strength[p],
                "is_seed": seed_pos.contains(&p),
                "is_focused": true,
            })
        })
        .collect();
    let n_nodes = nodes.len();
    let n_edges = edges.len();
    let result = serde_json::json!({
        "input_genes": tokens,
        "matched_genes": matched_genes,
        "excluded_genes": excluded,
        "warnings": warnings,
        "modules": modules,
        "cross_module": cross_module,
        "network": {"nodes": nodes, "edges": edges},
        "network_type": net_params.network_type,
        "power": net_params.power,
        "tom_type": net_params.tom_type,
        "tom_denom": net_params.tom_denom,
        "weight_threshold": params.weight_threshold,
        "top_neighbors": top_neighbors,
        "max_nodes": max_nodes,
        "candidate_pool_size": candidate_pool_size,
        "matched_count": matched_genes.len(),
        "excluded_count": excluded.len(),
        "tom_scope": "focused_candidate_pool",
        "method_version": "focused-features-v1",
        "n_nodes": n_nodes,
        "n_edges": n_edges,
    });
    write_json(job_dir, "step9_focused_features.json", &result);
    write_progress(job_dir, "focused_features", "done", 1.0, "focused features network done");
}

fn write_json<T: Serialize>(job_dir: &Path, name: &str, v: &T) {
    let s = serde_json::to_string(v).expect("serialize");
    std::fs::write(job_dir.join(name), s).expect("write output");
}

fn read_modules(job_dir: &Path) -> ModulesJson {
    read_json(job_dir, "step3_modules.json")
}

fn sorted_modules(colors: &[String]) -> Vec<String> {
    let mut mods: Vec<String> = colors.to_vec();
    mods.sort();
    mods.dedup();
    mods.into_iter().filter(|c| c != "grey").collect()
}

/// Fallback module selection for one-step mode: the largest non-grey module.
fn largest_module(colors: &[String]) -> String {
    let mut sizes: BTreeMap<&str, usize> = BTreeMap::new();
    for c in colors {
        *sizes.entry(c.as_str()).or_insert(0) += 1;
    }
    sizes
        .into_iter()
        .filter(|(c, _)| *c != "grey")
        .max_by_key(|(_, n)| *n)
        .map(|(c, _)| c.to_string())
        .unwrap_or_else(|| "grey".to_string())
}

fn trait_column(traits: &[String], name: &str) -> usize {
    traits.iter().position(|t| t == name).unwrap_or_else(|| {
        panic!("找不到 trait '{name}'；当前可用 trait: {:?}", traits)
    })
}

/// Build a one-hot trait matrix from sample_info.tsv's `column`, aligned to
/// `exp_samples`. Returns (category_names, samples × categories one-hot matrix).
fn sample_info_one_hot(
    path: &str,
    column: &str,
    exp_samples: &[String],
) -> rs_wgcna::error::Result<(Vec<String>, Mat<f64>)> {
    use std::collections::HashMap;
    let mut rdr = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .has_headers(true)
        .flexible(true)
        .from_path(path)?;
    let headers = rdr.headers()?.clone();
    let col_idx = headers.iter().position(|h| h == column).ok_or_else(|| {
        rs_wgcna::error::WgcnaError::InvalidInput(format!("sample_info column '{column}' not found"))
    })?;

    let mut map: HashMap<String, String> = HashMap::new();
    for rec in rdr.records() {
        let rec = rec?;
        let id = rec.get(0).unwrap_or("").to_string();
        let val = rec.get(col_idx).unwrap_or("").to_string();
        map.insert(id, val);
    }

    let mut categories: Vec<String> = Vec::new();
    for s in exp_samples {
        let v = map.get(s).cloned().unwrap_or_default();
        if !categories.contains(&v) {
            categories.push(v);
        }
    }

    let n = exp_samples.len();
    let c = categories.len();
    let mut data = Mat::<f64>::zeros(n, c);
    for i in 0..n {
        let v = map.get(&exp_samples[i]).cloned().unwrap_or_default();
        let ci = categories.iter().position(|x| *x == v).unwrap_or(0);
        data[(i, ci)] = 1.0;
    }
    Ok((categories, data))
}

/// Read the trait matrix honoring the trait source: the uploaded trait.tsv, or a
/// one-hot generated from sample_info by `trait_column`.
fn read_trait_with_source(
    job_dir: &Path,
    exp: &rs_wgcna::io::ExpData,
    trait_source: &str,
    trait_column: &str,
) -> (Vec<String>, Mat<f64>) {
    if trait_source == "sample_info" {
        sample_info_one_hot(
            job_dir.join("sample_info.tsv").to_str().unwrap(),
            trait_column,
            &exp.samples,
        )
        .expect("read sample_info.tsv")
    } else {
        let (traits, tdata) = read_trait_aligned(
            job_dir.join("trait.tsv").to_str().unwrap(), &exp.samples,
        ).expect("read aligned trait.tsv");
        (traits, tdata)
    }
}

fn run_module_trait(job_dir: &Path, params: &ModuleTraitParams, _threads: usize) {
    write_progress(job_dir, "module_trait", "running", 0.2, "reading modules...");
    let exp = read_filtered(job_dir);
    let mj = read_modules(job_dir);
    let (traits, tdata) = read_trait_with_source(job_dir, &exp, &params.trait_source, &params.trait_column);

    let mods = sorted_modules(&mj.colors);
    let g = mj.genes.len();
    let n = exp.n_samples();
    let mut mes = Mat::<f64>::zeros(n, mods.len());
    for (mi, m) in mods.iter().enumerate() {
        let idx: Vec<usize> = (0..g).filter(|&i| mj.colors[i] == *m).collect();
        let me = module_eigengene(&exp.data, &idx);
        for j in 0..n {
            mes[(j, mi)] = me[j];
        }
    }

    write_progress(job_dir, "module_trait", "running", 0.7, "correlating with traits...");
    let (cor, p) = module_trait_cor(&mes, &tdata);
    // Go decodes JSON null into float64 as 0 without error, so a NaN written here
    // would read back as p = 0 (falsely significant). Drop constant traits instead,
    // and fail loudly if a module itself is degenerate.
    let (nm_rows, nt_cols) = (cor.nrows(), cor.ncols());
    for mi in 0..nm_rows {
        if (0..nt_cols).any(|ti| !cor[(mi, ti)].is_finite()) {
            panic!("module {} has no defined correlation (zero-variance eigengene)", mods[mi]);
        }
    }
    let kept: Vec<usize> = (0..nt_cols)
        .filter(|&ti| (0..nm_rows).all(|mi| cor[(mi, ti)].is_finite() && p[(mi, ti)].is_finite()))
        .collect();
    let dropped: Vec<String> = (0..nt_cols)
        .filter(|ti| !kept.contains(ti))
        .map(|ti| traits[ti].clone())
        .collect();
    let traits: Vec<String> = kept.iter().map(|&ti| traits[ti].clone()).collect();
    let cor_v: Vec<Vec<f64>> = (0..nm_rows)
        .map(|i| kept.iter().map(|&j| cor[(i, j)]).collect())
        .collect();
    let p_v: Vec<Vec<f64>> = (0..p.nrows())
        .map(|i| kept.iter().map(|&j| p[(i, j)]).collect())
        .collect();
    let me_v: Vec<Vec<f64>> = (0..mes.nrows())
        .map(|i| (0..mes.ncols()).map(|j| mes[(i, j)]).collect())
        .collect();
    let kme_mat = kme(&exp.data, &mes);
    let kme_v: Vec<Vec<f64>> = (0..kme_mat.nrows())
        .map(|i| (0..kme_mat.ncols()).map(|j| kme_mat[(i, j)]).collect())
        .collect();

    write_json(
        job_dir,
        "step4_mtrait.json",
        &MtaitOutput {
            modules: mods,
            traits,
            cor: cor_v,
            p: p_v,
            eigengenes: me_v,
            genes: mj.genes.clone(),
            kme: kme_v,
        },
    );
    let msg = if dropped.is_empty() {
        "module-trait done".to_string()
    } else {
        format!("module-trait done; skipped constant traits: {}", dropped.join(", "))
    };
    write_progress(job_dir, "module_trait", "done", 1.0, &msg);
}

fn run_module_detail(job_dir: &Path, params: &ModuleDetailParams, trait_params: &ModuleTraitParams, _threads: usize) {
    let exp = read_filtered(job_dir);
    let mj = read_modules(job_dir);
    let (traits, tdata) = read_trait_with_source(job_dir, &exp, &trait_params.trait_source, &trait_params.trait_column);
    let t_idx = trait_column(&traits, &params.select_trait);
    let trait_v: Vec<f64> = (0..tdata.nrows()).map(|j| tdata[(j, t_idx)]).collect();

    let sel_module = if params.select_module.is_empty() {
        largest_module(&mj.colors)
    } else {
        params.select_module.clone()
    };
    let g = mj.genes.len();
    let mod_idx: Vec<usize> = (0..g).filter(|&i| mj.colors[i] == sel_module).collect();
    let me = module_eigengene(&exp.data, &mod_idx);

    let mut genes = Vec::new();
    let mut gs = Vec::new();
    let mut mm = Vec::new();
    let mut expression = Vec::new();
    for &gi in &mod_idx {
        let gene: Vec<f64> = (0..exp.n_samples()).map(|j| exp.data[(gi, j)]).collect();
        genes.push(mj.genes[gi].clone());
        gs.push(pearson_vec(&gene, &trait_v));
        mm.push(pearson_vec(&gene, &me));
        expression.push(gene);
    }

    write_json(
        job_dir,
        "step5_detail.json",
        &DetailOutput {
            module: sel_module.clone(),
            trait_name: traits.get(t_idx).cloned().unwrap_or_default(),
            genes,
            gs,
            mm,
            expression,
            eigengene: me,
            samples: exp.samples.clone(),
        },
    );
    write_progress(job_dir, "module_detail", "done", 1.0, "module detail done");
}

// run_module_detail_all computes GS/MM + expression for every (non-grey) module,
// choosing each module's best trait (highest |correlation|) for the GS axis.
// Outputs step5_detail_<module>.json per module + step5_detail_all.json (index).
fn run_module_detail_all(job_dir: &Path, trait_params: &ModuleTraitParams, threads: usize) {
    let exp = read_filtered(job_dir);
    let mj = read_modules(job_dir);
    let (traits, tdata) = read_trait_with_source(job_dir, &exp, &trait_params.trait_source, &trait_params.trait_column);

    // module-trait cor (modules × traits) to pick the best trait per module
    let mt: MtaitOutput = read_json(job_dir, "step4_mtrait.json");
    let mut module_index = std::collections::HashMap::new();
    for (i, m) in mt.modules.iter().enumerate() {
        module_index.insert(m.clone(), i);
    }

    let mut summary: Vec<serde_json::Value> = Vec::new();
    let mut modules: Vec<String> = mj.colors.clone();
    modules.sort();
    modules.dedup();

    for (idx, m) in modules.iter().enumerate() {
        if m == "grey" {
            continue;
        }
        write_progress(job_dir, "module_detail_all", "running", (idx as f64) / modules.len().max(1) as f64, &format!("module {m}..."));

        // best trait for this module (highest |cor|)
        let mut best_ti = 0usize;
        let mut best_c = -1.0f64;
        if let Some(&mi) = module_index.get(m) {
            for ti in 0..mt.traits.len().min(mt.cor.get(mi).map_or(0, |v| v.len())) {
                let c = mt.cor[mi][ti].abs();
                if c > best_c {
                    best_c = c;
                    best_ti = ti;
                }
            }
        }
        let trait_name = traits.get(best_ti).cloned().unwrap_or_default();
        let trait_v: Vec<f64> = (0..tdata.nrows()).map(|j| tdata[(j, best_ti)]).collect();

        let mod_idx: Vec<usize> = (0..mj.genes.len()).filter(|&i| mj.colors[i] == *m).collect();
        let me = module_eigengene(&exp.data, &mod_idx);

        let mut genes = Vec::new();
        let mut gs = Vec::new();
        let mut mm = Vec::new();
        let mut expression = Vec::new();
        for &gi in &mod_idx {
            let gene: Vec<f64> = (0..exp.n_samples()).map(|j| exp.data[(gi, j)]).collect();
            genes.push(mj.genes[gi].clone());
            gs.push(pearson_vec(&gene, &trait_v));
            mm.push(pearson_vec(&gene, &me));
            expression.push(gene);
        }

        write_json(
            job_dir,
            &format!("step5_detail_{}.json", m),
            &DetailOutput {
                module: m.clone(),
                trait_name,
                genes,
                gs,
                mm,
                expression,
                eigengene: me,
                samples: exp.samples.clone(),
            },
        );
        summary.push(serde_json::json!({ "module": m, "trait": mt.traits.get(best_ti).cloned().unwrap_or_default(), "cor": best_c }));
    }

    let s = serde_json::to_string(&serde_json::json!({ "modules": summary })).expect("serialize detail_all");
    std::fs::write(job_dir.join("step5_detail_all.json"), s).expect("write step5_detail_all.json");
    let _ = threads;
    write_progress(job_dir, "module_detail_all", "done", 1.0, "all module details done");
}

// --- hub selection helpers (also exercised by unit tests) ---

/// Hub判定: |kME| > cutoff, and (only when the selected trait is significantly
/// associated) also |GS| > cutoff.
fn is_hub(kme: f64, gs: f64, kme_cutoff: f64, gs_cutoff: f64, selected_trait_significant: bool) -> bool {
    kme > kme_cutoff && (!selected_trait_significant || gs > gs_cutoff)
}

/// Checks only the SELECTED trait's module association (|cor| > 0.6 AND p < 0.05),
/// not any trait.
fn module_trait_is_significant(module_cor: &[f64], module_p: &[f64], trait_names: &[String], selected_trait: &str) -> bool {
    let Some(ti) = trait_names.iter().position(|t| t == selected_trait) else { return false };
    ti < module_cor.len() && ti < module_p.len() && module_cor[ti].abs() > 0.6 && module_p[ti] < 0.05
}

/// Returns the hub gene indices (the hub table) for a kME-desc-sorted scored list,
/// using the shared hub判定. Network seeds are the first `max_hubs` of this.
fn select_hubs(scored: &[(usize, f64, f64)], kme_cutoff: f64, gs_cutoff: f64, selected_trait_significant: bool) -> Vec<usize> {
    scored.iter()
        .filter(|&&(_, k, g)| is_hub(k, g, kme_cutoff, gs_cutoff, selected_trait_significant))
        .map(|&(gi, _, _)| gi)
        .collect()
}

/// Resolves candidate-pool gene ids to filtered-expression indices. Panics on
/// empty, duplicate, or unresolvable ids, so the R-EAN scope never silently shrinks.
fn resolve_candidate_pool(gene_to_idx: &std::collections::HashMap<&str, usize>, ids: &[String]) -> Vec<usize> {
    if ids.is_empty() {
        panic!("candidate pool is empty (re-run hub to enable R-EAN)");
    }
    let mut out: Vec<usize> = Vec::with_capacity(ids.len());
    let mut seen: std::collections::HashSet<usize> = std::collections::HashSet::new();
    for id in ids {
        let gi = gene_to_idx
            .get(id.as_str())
            .copied()
            .unwrap_or_else(|| panic!("candidate gene not found in filtered expression: {id}"));
        if !seen.insert(gi) {
            panic!("duplicate candidate gene: {id}");
        }
        out.push(gi);
    }
    out
}

/// Returns Ok(()) when every resampled gene vector is finite and non-constant
/// (non-zero variance). Otherwise Err with the first offending gene, for diagnostics.
/// This runs BEFORE Pearson so NaN/zero-variance never enters correlation/TOM.
fn validate_round_vectors(gene_expr: &[Vec<f64>]) -> Result<(), String> {
    for (i, g) in gene_expr.iter().enumerate() {
        if g.iter().any(|v| !v.is_finite()) {
            return Err(format!("gene {i} has non-finite values"));
        }
        if g.len() >= 2 {
            let first = g[0];
            if g.iter().all(|&v| v == first) {
                return Err(format!("gene {i} is constant (zero variance)"));
            }
        }
    }
    Ok(())
}

fn run_hub(job_dir: &Path, params: &HubParams, net_params: &NetworkParams, trait_params: &ModuleTraitParams, threads: usize) {
    let exp = read_filtered(job_dir);
    let mj = read_modules(job_dir);
    let (traits, tdata) = read_trait_with_source(job_dir, &exp, &trait_params.trait_source, &trait_params.trait_column);
    let t_idx = trait_column(&traits, &params.select_trait);
    let trait_v: Vec<f64> = (0..tdata.nrows()).map(|j| tdata[(j, t_idx)]).collect();

    let sel_module = if params.select_module.is_empty() {
        largest_module(&mj.colors)
    } else {
        params.select_module.clone()
    };
    let g = mj.genes.len();
    let mod_idx: Vec<usize> = (0..g).filter(|&i| mj.colors[i] == sel_module).collect();
    let me = module_eigengene(&exp.data, &mod_idx);

    // Smart hub definition: reference GS only when the SELECTED trait has a
    // "significant strong" module association (|cor| > 0.6 AND p < 0.05).
    // Otherwise use kME alone. The flag is recorded as selected_trait_significant.
    let selected_trait_significant = {
        let sel = traits.get(t_idx).cloned().unwrap_or_default();
        let mt: MtaitOutput = read_json(job_dir, "step4_mtrait.json");
        mt.modules.iter().position(|m| *m == sel_module).map_or(false, |mi| {
            module_trait_is_significant(
                mt.cor.get(mi).map(|v| v.as_slice()).unwrap_or(&[]),
                mt.p.get(mi).map(|v| v.as_slice()).unwrap_or(&[]),
                &mt.traits,
                &sel,
            )
        })
    };

    use std::collections::{HashMap, HashSet};

    // Standard kWithin = sum of adjacency (not TOM) over the FULL module,
    // non-diagonal. Shared function; rejects degenerate genes up front so NaN never
    // contaminates the whole module.
    let n_mod = mod_idx.len();
    let mut mod_expr = Mat::<f64>::zeros(n_mod, exp.n_samples());
    for (i, &gi) in mod_idx.iter().enumerate() {
        for j in 0..exp.n_samples() {
            mod_expr[(i, j)] = exp.data[(gi, j)];
        }
    }
    let nt_mod = parse_network_type(&net_params.network_type);
    let kw = full_module_kwithin(&mod_expr, params.power, nt_mod, threads).expect("module kWithin");
    let module_kwithin: HashMap<usize, f64> = mod_idx.iter().copied().zip(kw.into_iter()).collect();

    // Score every module gene by kME + GS once, then reuse for the table, the
    // hub seeds, and the candidate pool.
    let mut scored: Vec<(usize, f64, f64)> = mod_idx
        .iter()
        .map(|&gi| {
            let gene: Vec<f64> = (0..exp.n_samples()).map(|j| exp.data[(gi, j)]).collect();
            let kme = pearson_vec(&gene, &me).abs();
            let gs = pearson_vec(&gene, &trait_v).abs();
            (gi, kme, gs)
        })
        .collect();
    scored.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap());
    let metric: HashMap<usize, (f64, f64)> = scored.iter().map(|&(gi, k, g)| (gi, (k, g))).collect();

    // Hub gene table: |kME| > cutoff, and (only when the selected trait is
    // significantly associated) also |GS| > cutoff; sorted by kME (desc).
    let hub_idx: Vec<usize> = select_hubs(&scored, params.kme_cutoff, params.gs_cutoff, selected_trait_significant);
    let hub: Vec<HubGene> = hub_idx.iter().map(|&gi| {
        let (k, g) = metric.get(&gi).copied().unwrap_or((0.0, 0.0));
        HubGene { gene: mj.genes[gi].clone(), kme: k, gs: g, module_kwithin: module_kwithin.get(&gi).copied().unwrap_or(0.0) }
    }).collect();

    // --- network visualization: seeds + their neighbors ---

    // Network seeds = top max_hubs of the hub table (an ordered subset). The drawn
    // network is built around the seeds; is_hub marks ALL scientific hubs.
    let hub_genes: Vec<usize> = hub_idx.iter().take(params.max_hubs).copied().collect();
    let hub_all_set: HashSet<usize> = hub_idx.iter().copied().collect();

    // 3. candidates = hubs + top pool by kME (for TOM computation)
    const CANDIDATE_POOL: usize = 400;
    let mut candidate: Vec<usize> = hub_genes.clone();
    let mut seen: HashSet<usize> = hub_genes.iter().copied().collect();
    for &(gi, _, _) in &scored {
        if candidate.len() >= CANDIDATE_POOL {
            break;
        }
        if seen.insert(gi) {
            candidate.push(gi);
        }
    }
    let ng = candidate.len();
    let gene_to_idx: HashMap<usize, usize> = candidate.iter().enumerate().map(|(i, &gi)| (gi, i)).collect();
    let hub_pos: HashSet<usize> = hub_genes.iter().map(|&gi| gene_to_idx[&gi]).collect();

    // 4. TOM over candidates
    let mut cor = Mat::<f64>::zeros(ng, ng);
    for a in 0..ng {
        let ga: Vec<f64> = (0..exp.n_samples()).map(|j| exp.data[(candidate[a], j)]).collect();
        for b in (a + 1)..ng {
            let gb: Vec<f64> = (0..exp.n_samples()).map(|j| exp.data[(candidate[b], j)]).collect();
            let c = pearson_vec(&ga, &gb);
            cor[(a, b)] = c;
            cor[(b, a)] = c;
        }
        cor[(a, a)] = 1.0;
    }
    let tom = tom_from_cor(
        &cor,
        params.power,
        parse_network_type(&net_params.network_type),
        parse_tom_type(&net_params.tom_type),
        parse_tom_denom(&net_params.tom_denom),
        threads,
    );

    // 5. node set = hub seeds + each hub's top-N neighbors (above threshold)
    let mut node_set: HashSet<usize> = hub_pos.clone();
    for &h in &hub_pos {
        let mut nb: Vec<(usize, f64)> = Vec::new();
        for b in 0..ng {
            if b == h {
                continue;
            }
            let w = tom[(h, b)];
            if w > params.weight_threshold {
                nb.push((b, w));
            }
        }
        nb.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap());
        for &(b, _) in nb.iter().take(params.top_n_neighbors) {
            node_set.insert(b);
        }
    }
    let mut node_vec: Vec<usize> = node_set.into_iter().collect();
    node_vec.sort_unstable();

    // 6. keep every edge induced by the node set — hub--hub, hub--neighbor and
    //    neighbor--neighbor — so the graph is not a star of hub-only edges.
    let mut edges: Vec<NetEdge> = Vec::new();
    let mut degree: HashMap<usize, usize> = HashMap::new();
    for i in 0..node_vec.len() {
        for j in (i + 1)..node_vec.len() {
            let (a, b) = (node_vec[i], node_vec[j]);
            let w = tom[(a, b)];
            if w > params.weight_threshold {
                *degree.entry(a).or_insert(0) += 1;
                *degree.entry(b).or_insert(0) += 1;
                edges.push(NetEdge {
                    source: mj.genes[candidate[a]].clone(),
                    target: mj.genes[candidate[b]].clone(),
                    weight: w,
                });
            }
        }
    }

    let mut nodes: Vec<NetNode> = Vec::new();
    // extracted_tom_strength = sum of non-diagonal TOM weights within the node
    // set. Unlike topological degree (which saturates on dense subgraphs), this
    // keeps variation. NOT the standard full-module kWithin.
    let mut tom_strength: HashMap<usize, f64> = HashMap::new();
    for &a in &node_vec {
        let mut s = 0.0;
        for &b in &node_vec {
            if b != a {
                s += tom[(a, b)];
            }
        }
        tom_strength.insert(a, s);
    }
    for &idx in &node_vec {
        let gi = candidate[idx];
        let (k, g) = metric.get(&gi).copied().unwrap_or((0.0, 0.0));
        nodes.push(NetNode {
            id: mj.genes[gi].clone(),
            color: mj.colors[gi].clone(),
            kme: k,
            gs: g,
            degree: degree.get(&idx).copied().unwrap_or(0),
            extracted_tom_strength: tom_strength.get(&idx).copied().unwrap_or(0.0),
            module_kwithin: module_kwithin.get(&gi).copied().unwrap_or(0.0),
            is_hub: hub_all_set.contains(&gi),
            is_seed: hub_pos.contains(&idx),
        });
    }

    let raw_edge_count = edges.len();
    let node_count = nodes.len();
    let used_threshold = params.weight_threshold;
    let tom_pool_size = ng;
    let candidate_gene_ids: Vec<String> = candidate.iter().map(|&gi| mj.genes[gi].clone()).collect();
    write_json(
        job_dir,
        "step6_hub.json",
        &HubOutput {
            module: sel_module.clone(),
            trait_name: traits.get(t_idx).cloned().unwrap_or_default(),
            hub_genes: hub,
            network: NetworkOutput { nodes, edges },
            raw_edge_count,
            node_count,
            used_threshold,
            tom_scope: "candidate_pool".to_string(),
            tom_pool_size,
            weight_type: "TOM".to_string(),
            network_type: net_params.network_type.clone(),
            power: params.power,
            edge_set_completeness: "thresholded".to_string(),
            selected_trait: traits.get(t_idx).cloned().unwrap_or_default(),
            selected_trait_significant,
            candidate_gene_ids,
            tom_type: net_params.tom_type.clone(),
            tom_denom: net_params.tom_denom.clone(),
        },
    );
    write_progress(job_dir, "hub", "done", 1.0, "hub genes done");
}

// Minimal read-only view of step6_hub.json (HubOutput is Serialize-only).
#[derive(Deserialize)]
struct ReanHubRead {
    #[serde(default)]
    module: String,
    network: ReanNetRead,
    #[serde(default)]
    power: f64,
    #[serde(default)]
    used_threshold: f64,
    #[serde(default)]
    network_type: String,
    #[serde(default)]
    tom_type: String,
    #[serde(default)]
    tom_denom: String,
    #[serde(default)]
    candidate_gene_ids: Vec<String>,
}
#[derive(Deserialize)]
struct ReanNetRead {
    #[serde(default)]
    edges: Vec<ReanEdgeRead>,
}
#[derive(Deserialize)]
struct ReanEdgeRead {
    source: String,
    target: String,
}

// run_rean computes the first R-EAN metric, edge_stability: for each bootstrap
// replicate the samples are resampled with replacement, the TOM over the SAME
// candidate pool as the original hub network is recomputed, and an original
// network edge is counted when its TOM exceeds the original edge threshold.
// `stability` is the fraction of replicates in which the edge exists.
fn run_rean(job_dir: &Path, params: &ReanParams, _net_params: &NetworkParams, threads: usize) {
    write_progress(job_dir, "rean", "running", 0.1, "reading hub candidate pool...");
    let exp = read_filtered(job_dir);
    let mj = read_modules(job_dir);
    let hub: ReanHubRead = read_json(job_dir, "step6_hub.json");

    let gene_to_idx: std::collections::HashMap<&str, usize> =
        mj.genes.iter().enumerate().map(|(i, g)| (g.as_str(), i)).collect();

    // Strict input validation: the candidate pool must be present, unique, and
    // fully resolvable; every original network edge must resolve. Otherwise the
    // stability computation would silently shrink scope / drop edges.
    let cand_idx: Vec<usize> = resolve_candidate_pool(&gene_to_idx, &hub.candidate_gene_ids);
    let ng = cand_idx.len();
    let n_samples = exp.n_samples();

    // Original network edges, mapped to candidate-pool positions.
    let cand_pos: std::collections::HashMap<usize, usize> =
        cand_idx.iter().enumerate().map(|(i, &gi)| (gi, i)).collect();
    let edge_pairs: Vec<((usize, usize), String, String)> = hub
        .network
        .edges
        .iter()
        .map(|e| {
            let a = gene_to_idx
                .get(e.source.as_str())
                .copied()
                .unwrap_or_else(|| panic!("edge source not found in filtered expression: {}", e.source));
            let b = gene_to_idx
                .get(e.target.as_str())
                .copied()
                .unwrap_or_else(|| panic!("edge target not found in filtered expression: {}", e.target));
            let ap = cand_pos
                .get(&a)
                .copied()
                .unwrap_or_else(|| panic!("edge source not in candidate pool: {}", e.source));
            let bp = cand_pos
                .get(&b)
                .copied()
                .unwrap_or_else(|| panic!("edge target not in candidate pool: {}", e.target));
            ((ap, bp), e.source.clone(), e.target.clone())
        })
        .collect();

    write_progress(job_dir, "rean", "running", 0.3, &format!("bootstrapping {ng} candidate genes..."));
    let nt = parse_network_type(&hub.network_type);
    let tt = parse_tom_type(&hub.tom_type);
    let td = parse_tom_denom(&hub.tom_denom);
    let threshold = hub.used_threshold;
    let mut rng = SplitMix64::new(params.seed);
    let mut counts: Vec<usize> = vec![0; edge_pairs.len()];
    let mut valid = 0usize;
    let mut invalid = 0usize;
    let mut invalid_reasons: std::collections::HashMap<String, usize> = std::collections::HashMap::new();

    for b in 0..params.n_bootstraps {
        let boot: Vec<usize> = (0..n_samples).map(|_| rng.below(n_samples).expect("sample index")).collect();

        // Build the resampled expression vector for every candidate gene once.
        let mut gene_expr: Vec<Vec<f64>> = Vec::with_capacity(ng);
        for &gi in &cand_idx {
            gene_expr.push(boot.iter().map(|&j| exp.data[(gi, j)]).collect());
        }

        // Pre-Pearson validation: a zero-variance / non-finite gene invalidates the
        // WHOLE round (fixed pool; never drop the degenerate gene and keep going).
        if let Err(reason) = validate_round_vectors(&gene_expr) {
            invalid += 1;
            *invalid_reasons.entry(reason).or_insert(0) += 1;
            continue;
        }

        // Correlation + non-finite safety net.
        let mut cor = Mat::<f64>::zeros(ng, ng);
        let mut bad = false;
        for a in 0..ng {
            for bb in (a + 1)..ng {
                let c = pearson_vec(&gene_expr[a], &gene_expr[bb]);
                if !c.is_finite() {
                    bad = true;
                    break;
                }
                cor[(a, bb)] = c;
                cor[(bb, a)] = c;
            }
            if bad { break; }
            cor[(a, a)] = 1.0;
        }
        if bad {
            invalid += 1;
            *invalid_reasons.entry("non-finite correlation".to_string()).or_insert(0) += 1;
            continue;
        }

        let tom = tom_from_cor(&cor, hub.power, nt, tt, td, threads);
        let mut bad_tom = false;
        'tom_check: for a in 0..ng {
            for bb in (a + 1)..ng {
                if !tom[(a, bb)].is_finite() {
                    bad_tom = true;
                    break 'tom_check;
                }
            }
        }
        if bad_tom {
            invalid += 1;
            *invalid_reasons.entry("non-finite TOM".to_string()).or_insert(0) += 1;
            continue;
        }

        valid += 1;
        for (i, pair) in edge_pairs.iter().enumerate() {
            let (a, b) = pair.0;
            if tom[(a, b)] > threshold {
                counts[i] += 1;
            }
        }

        if (b + 1) % 10 == 0 || b + 1 == params.n_bootstraps {
            write_progress(
                job_dir,
                "rean",
                "running",
                0.3 + 0.6 * (b + 1) as f64 / params.n_bootstraps as f64,
                &format!("bootstrap {}/{}", b + 1, params.n_bootstraps),
            );
        }
    }

    let attempted = params.n_bootstraps;
    let invalid_reasons: Vec<ReanInvalidReason> = invalid_reasons
        .into_iter()
        .map(|(reason, count)| ReanInvalidReason { reason, count })
        .collect();

    let edges: Vec<ReanEdge> = edge_pairs
        .iter()
        .enumerate()
        .map(|(i, (_, source, target))| ReanEdge {
            source: source.clone(),
            target: target.clone(),
            pass_count: counts[i],
            stability: if valid > 0 { Some(counts[i] as f64 / valid as f64) } else { None },
        })
        .collect();

    write_json(
        job_dir,
        "step7_rean.json",
        &ReanOutput {
            module: hub.module.clone(),
            n_bootstraps: attempted,
            attempted,
            valid,
            invalid,
            invalid_reasons,
            seed: params.seed,
            threshold,
            power: hub.power,
            network_type: hub.network_type.clone(),
            tom_type: hub.tom_type.clone(),
            tom_denom: hub.tom_denom.clone(),
            scope: "candidate_pool".to_string(),
            edges,
        },
    );
    write_progress(job_dir, "rean", "done", 1.0, "edge stability done");
}

#[derive(Serialize, Deserialize)]
struct HubPriorityGene {
    gene: String,
    kwithin: f64,
    kme_signed: f64,
    kme_abs: f64,
    rank_lower: usize,
    rank_upper: usize,
    midrank_median: Option<f64>,
    midrank_p05: Option<f64>,
    midrank_p95: Option<f64>,
    mean_top_k: Option<f64>,
}

#[derive(Serialize, Deserialize)]
struct HubPriorityOutput {
    module: String,
    method_version: String,
    scope: String,
    n_bootstraps: usize,
    attempted: usize,
    valid: usize,
    invalid: usize,
    invalid_reasons: Vec<ReanInvalidReason>,
    seed: u64,
    top_k: usize,
    resampling: String,
    tie_tol: f64,
    design_confirmed: bool,
    trait_source: String,
    power: f64,
    network_type: String,
    gene_count: usize,
    sample_count: usize,
    limited: bool,
    direction_undetermined: usize,
    strata_column: String,
    stratum_count: usize,
    strata_counts: Vec<usize>,
    strata_fingerprint: String,
    gene_fingerprint: String,
    sample_fingerprint: String,
    resource_note: String,
    genes: Vec<HubPriorityGene>,
}

/// Read a discrete strata column from sample_info.tsv and encode it as integer ids
/// aligned to `exp_samples`. Errors on missing sample / empty value (never guesses).
fn read_sample_strata(job_dir: &Path, column: &str, exp_samples: &[String]) -> rs_wgcna::error::Result<Vec<usize>> {
    use std::collections::HashMap;
    let mut rdr = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .has_headers(true)
        .flexible(true)
        .from_path(job_dir.join("sample_info.tsv"))?;
    let headers = rdr.headers()?.clone();
    let col_idx = headers.iter().position(|h| h == column).ok_or_else(|| {
        rs_wgcna::error::WgcnaError::InvalidInput(format!("sample_info column '{column}' not found"))
    })?;
    let mut map: HashMap<String, String> = HashMap::new();
    for rec in rdr.records() {
        let rec = rec?;
        let id = rec.get(0).unwrap_or("").to_string();
        let val = rec.get(col_idx).unwrap_or("").to_string();
        if id.trim().is_empty() {
            return Err(rs_wgcna::error::WgcnaError::InvalidInput(
                "sample_info has an empty sample ID".into(),
            ));
        }
        if map.contains_key(&id) {
            return Err(rs_wgcna::error::WgcnaError::InvalidInput(format!(
                "sample_info has duplicate sample ID '{id}'"
            )));
        }
        map.insert(id, val);
    }
    let mut ids: Vec<String> = Vec::new();
    let mut out = Vec::with_capacity(exp_samples.len());
    for s in exp_samples {
        let v = map.get(s).cloned().ok_or_else(|| {
            rs_wgcna::error::WgcnaError::InvalidInput(format!("sample '{s}' missing from sample_info"))
        })?;
        if v.trim().is_empty() {
            return Err(rs_wgcna::error::WgcnaError::InvalidInput(format!(
                "sample '{s}' has empty/whitespace strata value for column '{column}'"
            )));
        }
        let id = ids.iter().position(|x| *x == v).unwrap_or_else(|| {
            ids.push(v.clone());
            ids.len() - 1
        });
        out.push(id);
    }
    Ok(out)
}

/// FNV-1a 64-bit hash for deterministic order fingerprints.
fn fnv1a(s: &str) -> u64 {
    let mut h: u64 = 0xcbf29ce484222325;
    for b in s.bytes() {
        h ^= b as u64;
        h = h.wrapping_mul(0x100000001b3);
    }
    h
}

fn write_hub_priority_tsv(job_dir: &Path, genes: &[HubPriorityGene]) {
    let mut out = String::from("gene\tkwithin\tkme_signed\tkme_abs\trank_lower\trank_upper\tmidrank_median\tmidrank_p05\tmidrank_p95\tmean_top_k\n");
    let f = |v: Option<f64>| v.map(|x| x.to_string()).unwrap_or_else(|| "NA".to_string());
    for g in genes {
        out.push_str(&format!(
            "{}\t{:.6}\t{:.6}\t{:.6}\t{}\t{}\t{}\t{}\t{}\t{}\n",
            g.gene,
            g.kwithin,
            g.kme_signed,
            g.kme_abs,
            g.rank_lower,
            g.rank_upper,
            f(g.midrank_median),
            f(g.midrank_p05),
            f(g.midrank_p95),
            f(g.mean_top_k),
        ));
    }
    std::fs::write(job_dir.join("step8_hub_priority.tsv"), out).expect("write hub_priority TSV");
}

// run_hub_priority: gene-level ranking stability over the FULL selected module
// (fixed scope). Requires only filter + network committed params; trait is optional
// (MVP: trait-less only). Bootstrap → per-round kWithin → tie-aware rank → aggregate.
fn run_hub_priority(job_dir: &Path, params: &HubPriorityParams, net_params: &NetworkParams, threads: usize) {
    use std::collections::HashMap;
    write_progress(job_dir, "hub_priority", "running", 0.0, "reading expression...");
    let exp = read_filtered(job_dir);
    let mj = read_modules(job_dir);

    // --- identity validation (before any indexing) ---
    {
        use std::collections::HashSet;
        if exp.genes.iter().any(|x| x.trim().is_empty()) {
            panic!("hub_priority: expression has an empty gene ID");
        }
        if exp.samples.iter().any(|x| x.trim().is_empty()) {
            panic!("hub_priority: expression has an empty sample ID");
        }
        let mut seen = HashSet::new();
        for x in &exp.genes {
            if !seen.insert(x.as_str()) {
                panic!("hub_priority: duplicate gene ID '{x}' in expression");
            }
        }
        let mut seen_s = HashSet::new();
        for x in &exp.samples {
            if !seen_s.insert(x.as_str()) {
                panic!("hub_priority: duplicate sample ID '{x}' in expression");
            }
        }
        if mj.genes.len() != mj.colors.len() {
            panic!(
                "hub_priority: step3_modules.json genes/colors length mismatch ({} vs {})",
                mj.genes.len(),
                mj.colors.len()
            );
        }
        let mut seen_m = HashSet::new();
        for x in &mj.genes {
            if x.trim().is_empty() {
                panic!("hub_priority: step3_modules.json has an empty gene ID");
            }
            if !seen_m.insert(x.as_str()) {
                panic!("hub_priority: duplicate gene ID '{x}' in step3_modules.json");
            }
        }
    }

    // --- validate params ---
    if params.select_module.is_empty() {
        panic!("hub_priority: select_module is required");
    }
    if params.select_module == "grey" {
        panic!("hub_priority: grey module is not a recommended priority target");
    }
    if params.n_bootstraps == 0 || params.n_bootstraps > 1000 {
        panic!("hub_priority: n_bootstraps must be in [1, 1000], got {}", params.n_bootstraps);
    }
    if params.resampling != "iid" && params.resampling != "stratified" {
        panic!("hub_priority: resampling must be 'iid' or 'stratified', got '{}'", params.resampling);
    }
    // Every supported bootstrap scheme requires explicit sample-independence confirmation.
    if !params.design_confirmed {
        panic!("hub_priority: design_confirmed must be true (explicitly confirm sample independence) for iid or stratified resampling");
    }
    if params.trait_source != "none" {
        panic!(
            "hub_priority: trait_source '{}' is not supported yet (MVP is trait-less); set it to 'none'",
            params.trait_source
        );
    }

    // Module genes resolved to expression rows via explicit ID mapping (never by position).
    let gene_row: HashMap<&str, usize> = exp.genes.iter().enumerate().map(|(i, g)| (g.as_str(), i)).collect();
    let mod_gene_names: Vec<&str> = mj
        .genes
        .iter()
        .zip(mj.colors.iter())
        .filter(|(_, c)| *c == &params.select_module)
        .map(|(g, _)| g.as_str())
        .collect();
    if mod_gene_names.is_empty() {
        panic!("hub_priority: module '{}' not found", params.select_module);
    }
    let n_mod = mod_gene_names.len();
    let mod_idx: Vec<usize> = mod_gene_names
        .iter()
        .map(|g| *gene_row.get(g).unwrap_or_else(|| panic!("hub_priority: module gene '{g}' not in expression")))
        .collect();
    if params.top_k == 0 || params.top_k > n_mod {
        panic!("hub_priority: top_k must be in [1, {n_mod}], got {}", params.top_k);
    }
    // Resource precheck: g² × B correlation cost. Refuse with explanation rather than
    // silently truncating the module.
    let cost = (n_mod as u64).saturating_mul(n_mod as u64).saturating_mul(params.n_bootstraps as u64);
    if cost > 1_000_000_000 {
        panic!(
            "hub_priority: resource estimate g²×B = {} exceeds 1e9 for module '{}' ({} genes × {} bootstraps); reduce B or choose a smaller module",
            cost, params.select_module, n_mod, params.n_bootstraps
        );
    }

    let n_samples = exp.n_samples();
    let nt = parse_network_type(&net_params.network_type);
    let design = if params.resampling == "stratified" { Resampling::Stratified } else { Resampling::Iid };
    let strata: Vec<usize> = if params.resampling == "stratified" {
        if params.strata_column.is_empty() {
            panic!("hub_priority: stratified resampling requires strata_column");
        }
        read_sample_strata(job_dir, &params.strata_column, &exp.samples).expect("read sample strata")
    } else {
        vec![]
    };

    // --- original metrics (full module, no resample) ---
    let mut mod_expr = Mat::<f64>::zeros(n_mod, n_samples);
    for (i, &gi) in mod_idx.iter().enumerate() {
        for j in 0..n_samples {
            mod_expr[(i, j)] = exp.data[(gi, j)];
        }
    }
    let orig_kw = full_module_kwithin(&mod_expr, net_params.power, nt, threads).expect("original kWithin");
    let orig_me = module_eigengene(&mod_expr, &(0..n_mod).collect::<Vec<_>>());
    let mut orig_kme_signed = vec![0.0f64; n_mod];
    for i in 0..n_mod {
        let gene: Vec<f64> = (0..n_samples).map(|j| mod_expr[(i, j)]).collect();
        orig_kme_signed[i] = pearson_vec(&gene, &orig_me);
    }
    // Original descriptive metrics must be finite before serialization (else serde
    // writes null and TSV writes NaN — never pretend that is a normal result).
    if orig_kme_signed.iter().any(|v| !v.is_finite()) {
        panic!("hub_priority: original kME has non-finite values (degenerate module eigengene)");
    }
    if orig_me.iter().any(|v| !v.is_finite()) {
        panic!("hub_priority: original module eigengene has non-finite values");
    }
    let orig_rank = rank_round(&orig_kw, params.top_k, params.tie_tol).expect("original rank");

    // --- bootstrap ---
    write_progress(job_dir, "hub_priority", "running", 0.2, &format!("bootstrapping {n_mod} genes..."));
    let mut rng = SplitMix64::new(params.seed);
    let mut valid_rounds: Vec<RankRound> = Vec::new();
    let mut invalid = 0usize;
    let mut direction_undetermined = 0usize;
    let mut invalid_reasons: HashMap<String, usize> = HashMap::new();

    for b in 0..params.n_bootstraps {
        let boot = resample_indices(&mut rng, n_samples, &design, &strata).expect("resample indices");
        let mut gene_vecs: Vec<Vec<f64>> = Vec::with_capacity(n_mod);
        for &gi in &mod_idx {
            gene_vecs.push(boot.iter().map(|&j| exp.data[(gi, j)]).collect());
        }
        if let Err(reason) = validate_round_vectors(&gene_vecs) {
            invalid += 1;
            *invalid_reasons.entry(reason).or_insert(0) += 1;
            if (b + 1) % 10 == 0 || b + 1 == params.n_bootstraps {
                write_progress(job_dir, "hub_priority", "running", 0.2 + 0.7 * (b + 1) as f64 / params.n_bootstraps as f64, &format!("bootstrap {}/{} ({} invalid)", b + 1, params.n_bootstraps, invalid));
            }
            continue;
        }
        let mut res_expr = Mat::<f64>::zeros(n_mod, n_samples);
        for (i, gv) in gene_vecs.iter().enumerate() {
            for (j, &v) in gv.iter().enumerate() {
                res_expr[(i, j)] = v;
            }
        }
        let kw = match full_module_kwithin(&res_expr, net_params.power, nt, threads) {
            Ok(kw) => kw,
            Err(e) => {
                invalid += 1;
                *invalid_reasons.entry(format!("kWithin degenerate: {e}")).or_insert(0) += 1;
                if (b + 1) % 10 == 0 || b + 1 == params.n_bootstraps {
                    write_progress(job_dir, "hub_priority", "running", 0.2 + 0.7 * (b + 1) as f64 / params.n_bootstraps as f64, &format!("bootstrap {}/{} ({} invalid)", b + 1, params.n_bootstraps, invalid));
                }
                continue;
            }
        };
        // Descriptive kME + direction alignment (NOT used for ranking). Recompute the
        // eigengene, align its sign to the original ME at the same resample, then compute
        // per-round signed kME. A near-zero / non-finite alignment marks the direction as
        // undetermined (descriptive-only; the kWithin ranking stays valid).
        let res_me_raw = module_eigengene(&res_expr, &(0..n_mod).collect::<Vec<_>>());
        let orig_me_resampled: Vec<f64> = boot.iter().map(|&j| orig_me[j]).collect();
        let align = pearson_vec(&res_me_raw, &orig_me_resampled);
        if !align.is_finite() || align.abs() < 1e-6 {
            direction_undetermined += 1;
        }
        let res_me_aligned: Vec<f64> = if align.is_finite() && align < 0.0 {
            res_me_raw.iter().map(|v| -v).collect()
        } else {
            res_me_raw
        };
        for i in 0..n_mod {
            let gene: Vec<f64> = (0..n_samples).map(|j| res_expr[(i, j)]).collect();
            let _kme = pearson_vec(&gene, &res_me_aligned); // descriptive only
        }
        let rr = rank_round(&kw, params.top_k, params.tie_tol).expect("rank round");
        valid_rounds.push(rr);
        if (b + 1) % 10 == 0 || b + 1 == params.n_bootstraps {
            write_progress(job_dir, "hub_priority", "running", 0.2 + 0.7 * (b + 1) as f64 / params.n_bootstraps as f64, &format!("bootstrap {}/{}", b + 1, params.n_bootstraps));
        }
    }

    let summary = aggregate_priority(&valid_rounds, params.n_bootstraps, n_mod).expect("aggregate priority");

    let mut genes: Vec<HubPriorityGene> = Vec::new();
    for i in 0..n_mod {
        genes.push(HubPriorityGene {
            gene: mod_gene_names[i].to_string(),
            kwithin: orig_kw[i],
            kme_signed: orig_kme_signed[i],
            kme_abs: orig_kme_signed[i].abs(),
            rank_lower: orig_rank.rank_lower[i],
            rank_upper: orig_rank.rank_upper[i],
            midrank_median: summary.midrank_median[i],
            midrank_p05: summary.midrank_p05[i],
            midrank_p95: summary.midrank_p95[i],
            mean_top_k: summary.mean_top_k[i],
        });
    }
    let mut invalid_reasons: Vec<ReanInvalidReason> = invalid_reasons
        .into_iter()
        .map(|(reason, count)| ReanInvalidReason { reason, count })
        .collect();
    invalid_reasons.sort_by(|a, b| a.reason.cmp(&b.reason));
    let mut uniq_strata = strata.clone();
    uniq_strata.sort_unstable();
    uniq_strata.dedup();
    let stratum_count = uniq_strata.len();
    let mut strata_counts: Vec<usize> = vec![0; stratum_count];
    for &s in &strata {
        strata_counts[s] += 1;
    }
    let strata_fingerprint = fnv1a(
        &exp.samples
            .iter()
            .zip(strata.iter())
            .map(|(s, st)| format!("{s}:{st}"))
            .collect::<Vec<_>>()
            .join("\n"),
    );
    let gene_fingerprint = fnv1a(&mod_gene_names.join("\n"));
    let sample_fingerprint = fnv1a(&exp.samples.join("\n"));
    let resource_note = format!(
        "engineering budget: g²×B ≤ 1e9 correlation cost (g={n_mod}, B={}); default B=200 rejects modules with g ≳ 2236. This is an engineering cap, not a scientific threshold.",
        params.n_bootstraps
    );
    let output = HubPriorityOutput {
        module: params.select_module.clone(),
        method_version: "hub_priority.v1".to_string(),
        scope: "fixed_full_module".to_string(),
        n_bootstraps: params.n_bootstraps,
        attempted: params.n_bootstraps,
        valid: summary.valid,
        invalid: summary.invalid,
        invalid_reasons,
        seed: params.seed,
        top_k: params.top_k,
        resampling: params.resampling.clone(),
        tie_tol: params.tie_tol,
        design_confirmed: params.design_confirmed,
        trait_source: params.trait_source.clone(),
        power: net_params.power,
        network_type: net_params.network_type.clone(),
        gene_count: n_mod,
        sample_count: n_samples,
        limited: summary.invalid > 0,
        direction_undetermined,
        strata_column: params.strata_column.clone(),
        stratum_count,
        strata_counts,
        strata_fingerprint: strata_fingerprint.to_string(),
        gene_fingerprint: gene_fingerprint.to_string(),
        sample_fingerprint: sample_fingerprint.to_string(),
        resource_note,
        genes,
    };
    write_json(job_dir, "step8_hub_priority.json", &output);
    write_hub_priority_tsv(job_dir, &output.genes);
    write_progress(job_dir, "hub_priority", "done", 1.0, "hub priority done");
}

// run_overview_network builds the gene-level overview network: it recomputes the
// full TOM and emits edges above the weight threshold plus per-gene degree. The
// dense TOM is never written to disk; only the thresholded (sparse) edges are.
fn run_overview_network(job_dir: &Path, ov: &OverviewParams, net: &NetworkParams, threads: usize) {
    write_progress(job_dir, "overview", "running", 0.1, "reading expression...");
    let exp = read_filtered(job_dir);
    let mj: ModulesJson = read_json(job_dir, "step3_modules.json");
    let g = exp.data.nrows();

    write_progress(job_dir, "overview", "running", 0.3, "computing TOM...");
    let cor = pearson(&exp.data, threads).expect("overview correlation");
    let tom = tom_from_cor(
        &cor,
        net.power,
        parse_network_type(&net.network_type),
        parse_tom_type(&net.tom_type),
        parse_tom_denom(&net.tom_denom),
        threads,
    );

    write_progress(job_dir, "overview", "running", 0.7, "extracting edges...");

    // Build module id per gene.
    let mut module_names: Vec<String> = Vec::new();
    let mut module_id = vec![0usize; g];
    for i in 0..g {
        let color = mj.colors.get(i).map(|c| c.as_str()).unwrap_or("grey");
        let id = module_names.iter().position(|c| c == color).unwrap_or_else(|| {
            module_names.push(color.to_string());
            module_names.len() - 1
        });
        module_id[i] = id;
    }

    // Histogram the edge weights, split by within-module vs cross-module, so we
    // can compute a per-module percentile threshold (small modules keep their
    // strongest edges instead of being wiped out by a global cutoff).
    const BINS: usize = 1000;
    let p = ov.edge_percentile.clamp(0.0, 100.0);
    let mut mod_hist = vec![vec![0usize; BINS]; module_names.len()];
    let mut cross_hist = vec![0usize; BINS];
    for a in 0..g {
        for b in (a + 1)..g {
            let w = tom[(a, b)];
            let bin = ((w * BINS as f64) as usize).min(BINS - 1);
            if module_id[a] == module_id[b] {
                mod_hist[module_id[a]][bin] += 1;
            } else {
                cross_hist[bin] += 1;
            }
        }
    }

    // P-th percentile threshold from a histogram (keep the top P% of weights).
    fn threshold_from_hist(hist: &[usize], bins: usize, p: f64) -> f64 {
        let total: usize = hist.iter().sum();
        if total == 0 {
            return 0.0;
        }
        let target = (total as f64 * (1.0 - p / 100.0)) as usize;
        let mut cum = 0usize;
        for (bin, &count) in hist.iter().enumerate() {
            cum += count;
            if cum >= target {
                return bin as f64 / bins as f64;
            }
        }
        0.0
    }
    let mod_threshold: Vec<f64> = mod_hist
        .iter()
        .map(|h| threshold_from_hist(h, BINS, p))
        .collect();
    let cross_threshold = threshold_from_hist(&cross_hist, BINS, p);

    let mut edges: Vec<(usize, usize, f64)> = Vec::new();
    let mut degree = vec![0usize; g];
    for a in 0..g {
        for b in (a + 1)..g {
            let w = tom[(a, b)];
            let th = if module_id[a] == module_id[b] {
                mod_threshold[module_id[a]]
            } else {
                cross_threshold
            };
            if w >= th {
                edges.push((a, b, w));
                degree[a] += 1;
                degree[b] += 1;
            }
        }
    }

    // write edges (gene ids + weight)
    let mut f = std::fs::File::create(job_dir.join("network_edges.tsv")).expect("create network_edges.tsv");
    let _ = writeln!(f, "source\ttarget\tweight");
    for (a, b, w) in &edges {
        let _ = writeln!(f, "{}\t{}\t{:.6}", exp.genes[*a], exp.genes[*b], w);
    }
    drop(f);

    // write nodes (gene id + module color + degree)
    let mut nf = std::fs::File::create(job_dir.join("network_nodes.tsv")).expect("create network_nodes.tsv");
    let _ = writeln!(nf, "gene\tmodule\tdegree");
    for i in 0..g {
        let color = mj.colors.get(i).map(|c| c.as_str()).unwrap_or("grey");
        let _ = writeln!(nf, "{}\t{}\t{}", exp.genes[i], color, degree[i]);
    }
    drop(nf);

    write_progress(job_dir, "overview", "done", 1.0, "overview network done");
}

// run_cluster_elbow computes validity/elbow metrics over k = 2..kmax and writes
// overview_elbow.json (with a suggested k), without running the final clustering.
fn run_cluster_elbow(job_dir: &Path, cp: &ClusterParams) {
    write_progress(job_dir, "cluster_elbow", "running", 0.1, "reading expression...");
    let exp = read_filtered(job_dir);
    let g = exp.data.nrows();
    let n = exp.data.ncols();

    let mut z = Mat::<f64>::zeros(g, n);
    for i in 0..g {
        let mean: f64 = (0..n).map(|j| exp.data[(i, j)]).sum::<f64>() / n as f64;
        let var: f64 = (0..n).map(|j| (exp.data[(i, j)] - mean).powi(2)).sum::<f64>() / n as f64;
        let sd = var.sqrt().max(1e-12);
        for j in 0..n {
            z[(i, j)] = (exp.data[(i, j)] - mean) / sd;
        }
    }

    write_progress(job_dir, "cluster_elbow", "running", 0.5, "computing validity metrics...");
    let method = if cp.method == "cmeans" { "cmeans" } else { "kmeans" };
    let (ks, wss, xb, pc, suggested_k) = if method == "cmeans" {
        let (xb, pc, ks) = cmeans_validity(&z, cp.kmax, cp.seed, 2.0);
        let min_i = xb.iter().enumerate().min_by(|a, b| a.1.partial_cmp(b.1).unwrap()).unwrap().0;
        let suggested_k = ks[min_i];
        (ks, Vec::new(), xb, pc, suggested_k)
    } else {
        let (wss, ks) = kmeans_wss(&z, cp.kmax, cp.seed);
        let line = |i: usize| wss[0] + (wss[wss.len() - 1] - wss[0]) * i as f64 / (wss.len() - 1) as f64;
        let mut best_i = 0usize;
        let mut best_d = -1.0f64;
        for (i, &w) in wss.iter().enumerate() {
            let d = (w - line(i)).abs();
            if d > best_d { best_d = d; best_i = i; }
        }
        let suggested_k = ks[best_i];
        (ks, wss, Vec::new(), Vec::new(), suggested_k)
    };

    let out = serde_json::json!({
        "method": method,
        "ks": ks,
        "wss": wss,
        "xb": xb,
        "pc": pc,
        "suggested_k": suggested_k,
    });
    let s = serde_json::to_string(&out).expect("serialize elbow output");
    std::fs::write(job_dir.join("overview_elbow.json"), s).expect("write overview_elbow.json");
    write_progress(job_dir, "cluster_elbow", "done", 1.0, "elbow done");
}

// run_cluster computes a KMeans or fuzzy c-means clustering over the z-scored
// filtered expression, for comparison with WGCNA modules. R is only used for
// plotting the resulting clusters.
fn run_cluster(job_dir: &Path, cp: &ClusterParams, threads: usize) {
    write_progress(job_dir, "cluster", "running", 0.1, "reading expression...");
    let exp = read_filtered(job_dir);
    let g = exp.data.nrows();
    let n = exp.data.ncols();

    // z-score each gene (row)
    let mut z = Mat::<f64>::zeros(g, n);
    for i in 0..g {
        let mean: f64 = (0..n).map(|j| exp.data[(i, j)]).sum::<f64>() / n as f64;
        let var: f64 = (0..n).map(|j| (exp.data[(i, j)] - mean).powi(2)).sum::<f64>() / n as f64;
        let sd = var.sqrt().max(1e-12);
        for j in 0..n {
            z[(i, j)] = (exp.data[(i, j)] - mean) / sd;
        }
    }

    write_progress(job_dir, "cluster", "running", 0.4, "clustering...");
    let method = if cp.method == "cmeans" { "cmeans" } else { "kmeans" };
    let mut metrics = None;
    let mut degenerate = false;

    let (hard, centers, score, score_name) = if method == "cmeans" {
        let kk = if cp.k > 0 {
            cp.k
        } else {
            let (xb, pc, ks) = cmeans_validity(&z, cp.kmax, cp.seed, 2.0);
            let kk = ks[xb.iter().enumerate().min_by(|a, b| a.1.partial_cmp(b.1).unwrap()).unwrap().0];
            metrics = Some((ks.clone(), Vec::new(), xb, pc));
            kk
        };
        let (u, centers) = cmeans(&z, kk, cp.seed, 100, 2.0);
        // Detect degenerate convergence (uniform membership): partition
        // coefficient ≈ 1/k means no real clusters were formed.
        let pc: f64 = u.iter().flatten().map(|v| v * v).sum::<f64>() / g as f64;
        if pc < 1.0 / kk as f64 + 1e-3 {
            degenerate = true;
        }
        let hard: Vec<usize> = (0..g).map(|i| (0..kk).max_by(|&a, &b| u[i][a].partial_cmp(&u[i][b]).unwrap()).unwrap()).collect();
        let hard = relabel_by_size(&hard, kk);
        let score: Vec<f64> = (0..g).map(|i| u[i].iter().copied().fold(f64::NEG_INFINITY, f64::max)).collect();
        // centers are in original label order; reorder by size to match relabeled hard
        let counts: Vec<usize> = {
            let mut c = vec![0usize; kk];
            for &a in &hard { c[a] += 1; }
            c
        };
        let mut order: Vec<usize> = (0..kk).collect();
        order.sort_by_key(|&c| std::cmp::Reverse(counts[c]));
        let centers_reordered: Vec<Vec<f64>> = order.iter().map(|&old| centers[old].clone()).collect();
        (hard, centers_reordered, score, "membership")
    } else {
        let kk = if cp.k > 0 {
            cp.k
        } else {
            let (wss, ks) = kmeans_wss(&z, cp.kmax, cp.seed);
            // elbow: point farthest from the line connecting the endpoints
            let line = |i: usize| wss[0] + (wss[wss.len() - 1] - wss[0]) * i as f64 / (wss.len() - 1) as f64;
            let mut best_i = 0usize;
            let mut best_d = -1.0f64;
            for (i, &w) in wss.iter().enumerate() {
                let d = (w - line(i)).abs();
                if d > best_d { best_d = d; best_i = i; }
            }
            let kk = ks[best_i];
            metrics = Some((ks.clone(), wss.clone(), Vec::new(), Vec::new()));
            kk
        };
        let (assign, centers, _wss) = kmeans(&z, kk, cp.seed, 100, 10);
        let hard = relabel_by_size(&assign, kk);
        let centers_reordered: Vec<Vec<f64>> = {
            let counts: Vec<usize> = {
                let mut c = vec![0usize; kk];
                for &a in &hard { c[a] += 1; }
                c
            };
            let mut order: Vec<usize> = (0..kk).collect();
            order.sort_by_key(|&c| std::cmp::Reverse(counts[c]));
            order.iter().map(|&old| centers[old].clone()).collect()
        };
        // score = 1 - distance to own center / 3 (loose closeness)
        let score: Vec<f64> = (0..g).map(|i| {
            let c = hard[i];
            let d = centers_reordered[c].iter().zip((0..n).map(|j| z[(i, j)])).map(|(a, b)| (a - b) * (a - b)).sum::<f64>().sqrt();
            1.0 - (d / 3.0).min(1.0)
        }).collect();
        (hard, centers_reordered, score, "score")
    };

    let kk = centers.len();
    let cluster_names: Vec<String> = (0..kk).map(|i| format!("C{}", i + 1)).collect();
    let clusters: Vec<String> = hard.iter().map(|&c| cluster_names[c].clone()).collect();
    let mut centers_map = BTreeMap::new();
    for (i, c) in centers.iter().enumerate() {
        centers_map.insert(cluster_names[i].clone(), c.clone());
    }
    let samples: Vec<String> = (0..n).map(|j| exp.samples[j].clone()).collect();

    let out = serde_json::json!({
        "genes": exp.genes,
        "samples": samples,
        "clusters": clusters,
        "cluster_order": cluster_names,
        "centers": centers_map,
        "score": score,
        "score_name": score_name,
        "method": method,
        "k": kk,
        "degenerate": degenerate,
        "metrics": metrics.map(|(ks, wss, xb, pc)| serde_json::json!({
            "ks": ks, "wss": wss, "xb": xb, "pc": pc
        })),
    });
    let s = serde_json::to_string(&out).expect("serialize cluster output");
    std::fs::write(job_dir.join("overview_clusters.json"), s).expect("write overview_clusters.json");
    let _ = threads;
    write_progress(job_dir, "cluster", "done", 1.0, "clustering done");
}

// ---------------------------------------------------------------------------
// Main
// ---------------------------------------------------------------------------

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mut job_dir: Option<PathBuf> = None;
    let mut step: Option<String> = None;
    let mut threads = std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1);
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--job-dir" => {
                job_dir = Some(PathBuf::from(&args[i + 1]));
                i += 2;
            }
            "--step" => {
                step = Some(args[i + 1].clone());
                i += 2;
            }
            "--threads" => {
                threads = args[i + 1].parse().unwrap_or(threads);
                i += 2;
            }
            _ => i += 1,
        }
    }

    let job_dir = job_dir.unwrap_or_else(|| {
        eprintln!("usage: rs-wgcna-worker --job-dir <dir> --step <filter|soft_threshold|network|module_trait|module_detail|hub> [--threads N]");
        std::process::exit(2);
    });
    let step = step.unwrap_or_else(|| {
        eprintln!("missing --step");
        std::process::exit(2);
    });

    let params = match read_params(&job_dir) {
        Ok(p) => p,
        Err(msg) => {
            write_progress(&job_dir, &step, "error", 1.0, &msg);
            eprintln!("worker error: {msg}");
            std::process::exit(2);
        }
    };

    let result = std::panic::catch_unwind(|| match step.as_str() {
        "filter" => run_filter(&job_dir, &params.filter),
        "soft_threshold" => run_soft_threshold(&job_dir, &params.soft_threshold, threads),
        "network" => run_network(&job_dir, &params.network, threads),
        "module_trait" => run_module_trait(&job_dir, &params.module_trait, threads),
        "module_detail" => run_module_detail(&job_dir, &params.module_detail, &params.module_trait, threads),
        "hub" => run_hub(&job_dir, &params.hub, &params.network, &params.module_trait, threads),
        "focused_features" => {
            run_focused_features(&job_dir, &params.focused_features, &params.network, threads)
        }
        "rean" => run_rean(&job_dir, &params.rean, &params.network, threads),
        "hub_priority" => run_hub_priority(&job_dir, &params.hub_priority, &params.network, threads),
        "overview_network" => run_overview_network(&job_dir, &params.overview, &params.network, threads),
        "cluster_elbow" => run_cluster_elbow(&job_dir, &params.cluster),
        "cluster" => run_cluster(&job_dir, &params.cluster, threads),
        "module_detail_all" => run_module_detail_all(&job_dir, &params.module_trait, threads),
        other => {
            eprintln!("unknown step: {other}");
            std::process::exit(2);
        }
    });

    if let Err(e) = result {
        let msg = if let Some(s) = e.downcast_ref::<&str>() {
            s.to_string()
        } else if let Some(s) = e.downcast_ref::<String>() {
            s.clone()
        } else {
            "worker panic".to_string()
        };
        write_progress(&job_dir, &step, "error", 1.0, &msg);
        eprintln!("worker error: {msg}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn read_params_missing_file_uses_defaults() {
        let dir = std::env::temp_dir().join(format!("wgcna-params-missing-{}", std::process::id()));
        let _ = std::fs::create_dir_all(&dir);
        let _ = std::fs::remove_file(dir.join("params.json"));
        assert!(read_params(&dir).is_ok());
    }

    #[test]
    fn read_params_invalid_json_is_an_error() {
        let dir = std::env::temp_dir().join(format!("wgcna-params-bad-{}", std::process::id()));
        let _ = std::fs::create_dir_all(&dir);
        std::fs::write(dir.join("params.json"), r#"{"network":{"power":null}}"#).unwrap();
        assert!(read_params(&dir).is_err());
    }

    #[test]
    fn hub_gating_depends_on_selected_trait_significance() {
        // Not significant -> kME alone (low GS still accepted).
        assert!(is_hub(0.9, 0.1, 0.8, 0.3, false));
        assert!(is_hub(0.9, 0.0, 0.8, 0.3, false));
        assert!(!is_hub(0.7, 0.9, 0.8, 0.3, false));
        // Significant -> also requires GS.
        assert!(is_hub(0.9, 0.5, 0.8, 0.3, true));
        assert!(!is_hub(0.9, 0.1, 0.8, 0.3, true));
    }

    #[test]
    fn significance_checks_only_the_selected_trait() {
        // Module: trait A significant (cor 0.8, p 0.01); trait B not (cor 0.2, p 0.5).
        let cor = vec![0.8, 0.2];
        let p = vec![0.01, 0.5];
        let traits = vec!["A".to_string(), "B".to_string()];
        assert!(module_trait_is_significant(&cor, &p, &traits, "A"));
        assert!(!module_trait_is_significant(&cor, &p, &traits, "B"));
        assert!(!module_trait_is_significant(&cor, &p, &traits, "C")); // missing trait
    }

    #[test]
    fn seeds_are_top_max_hubs_of_the_hub_table() {
        // scored is kME-desc; significant=true, kme_cutoff=0.8, gs_cutoff=0.3.
        let scored = vec![
            (11usize, 0.95, 0.5),  // hub (kME ok, GS ok)
            (22, 0.90, 0.1),       // NOT hub (GS too low)
            (33, 0.85, 0.6),       // hub
            (44, 0.70, 0.9),       // NOT hub (kME too low)
            (55, 0.82, 0.4),       // hub
        ];
        // select_hubs is the production table-filter; seeds = its first max_hubs.
        let hubs = select_hubs(&scored, 0.8, 0.3, true);
        assert_eq!(hubs, vec![11, 33, 55]);
        let seeds: Vec<usize> = hubs.into_iter().take(2).collect();
        assert_eq!(seeds, vec![11, 33]);
    }

    #[test]
    fn select_hubs_empty_when_none_pass() {
        let scored = vec![(1usize, 0.70, 0.9)];
        assert!(select_hubs(&scored, 0.8, 0.3, false).is_empty());
    }

    #[test]
    fn resolve_candidate_pool_rejects_bad_input() {
        let mut g2i: std::collections::HashMap<&str, usize> = std::collections::HashMap::new();
        g2i.insert("g1", 0);
        g2i.insert("g2", 1);

        // normal
        assert_eq!(resolve_candidate_pool(&g2i, &["g1".to_string(), "g2".to_string()]), vec![0, 1]);

        // empty pool
        assert!(std::panic::catch_unwind(|| resolve_candidate_pool(&g2i, &[])).is_err());
        // unresolvable id
        assert!(std::panic::catch_unwind(|| resolve_candidate_pool(&g2i, &["gX".to_string()])).is_err());
        // duplicate id
        assert!(std::panic::catch_unwind(|| resolve_candidate_pool(&g2i, &["g1".to_string(), "g1".to_string()])).is_err());
    }

    #[test]
    fn validate_round_vectors_rejects_degenerate() {
        // finite, non-constant → Ok
        assert!(validate_round_vectors(&[vec![1.0, 2.0, 3.0], vec![4.0, 5.0, 6.0]]).is_ok());
        // constant (zero variance) → Err
        assert!(validate_round_vectors(&[vec![1.0, 2.0, 3.0], vec![0.0, 0.0, 0.0]]).is_err());
        // non-finite → Err
        assert!(validate_round_vectors(&[vec![1.0, f64::NAN, 3.0]]).is_err());
        // single-sample vector → Ok (variance undefined, not flagged)
        assert!(validate_round_vectors(&[vec![1.0]]).is_ok());
    }

    #[test]
    fn validate_round_vectors_sparse_counterexample_gene_is_flagged() {
        // The sparse third-gene counterexample: C = [0,0,0,0,1] resampled as all
        // zeros becomes constant → the round must be flagged, never silently drop it.
        let a = vec![1.0, 2.0, 3.0, 4.0, 5.0];
        let b = vec![1.0, 2.0, 3.0, 4.0, 5.0];
        let c_constant = vec![0.0, 0.0, 0.0, 0.0, 0.0]; // degenerate resample of [0,0,0,0,1]
        assert!(validate_round_vectors(&[a, b, c_constant]).is_err());
    }

    #[test]
    fn hub_priority_end_to_end_fixture() {
        let dir = std::env::temp_dir().join(format!("rs_wgcna_hub_priority_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();

        // step1_filtered.tsv (5 genes × 6 samples; g5 is grey + constant).
        let expr = "ID\ts1\ts2\ts3\ts4\ts5\ts6\n\
                    g1\t1.0\t2.0\t3.0\t4.0\t5.0\t6.0\n\
                    g2\t1.5\t2.5\t3.5\t4.5\t5.5\t6.5\n\
                    g3\t6.0\t5.0\t4.0\t3.0\t2.0\t1.0\n\
                    g4\t2.0\t1.0\t3.0\t1.0\t2.0\t3.0\n\
                    g5\t1.0\t1.0\t1.0\t1.0\t1.0\t1.0\n";
        std::fs::write(dir.join("step1_filtered.tsv"), expr).unwrap();

        // step3_modules.json: 4 blue genes + 1 grey.
        let modules = r#"{"genes":["g1","g2","g3","g4","g5"],"colors":["blue","blue","blue","blue","grey"]}"#;
        std::fs::write(dir.join("step3_modules.json"), modules).unwrap();

        let hp = HubPriorityParams {
            select_module: "blue".into(),
            n_bootstraps: 20,
            seed: 42,
            top_k: 2,
            resampling: "iid".into(),
            design_confirmed: true,
            ..Default::default()
        };
        let net = NetworkParams { power: 2.0, network_type: "unsigned".into(), ..Default::default() };

        run_hub_priority(&dir, &hp, &net, 1);

        let out: HubPriorityOutput = read_json(&dir, "step8_hub_priority.json");
        assert_eq!(out.module, "blue");
        assert_eq!(out.gene_count, 4);
        assert_eq!(out.genes.len(), 4);
        assert_eq!(out.valid, 20); // no invalid rounds expected with continuous genes
        assert_eq!(out.invalid, 0);
        assert_eq!(out.limited, false);
        assert_eq!(out.top_k, 2);
        assert_eq!(out.scope, "fixed_full_module");
        // module gene order preserved
        assert_eq!(out.genes[0].gene, "g1");
        assert_eq!(out.genes[3].gene, "g4");
        for g in &out.genes {
            assert!(g.kwithin.is_finite());
            assert!(g.kme_abs.is_finite());
            assert!(g.midrank_median.is_some());
            assert!(g.mean_top_k.is_some());
            assert!(g.rank_lower >= 1 && g.rank_upper <= 4);
        }

        // TSV: header + 4 gene rows.
        let tsv = std::fs::read_to_string(dir.join("step8_hub_priority.tsv")).unwrap();
        assert!(tsv.starts_with("gene\tkwithin\t"));
        assert_eq!(tsv.lines().count(), 5);

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn hub_priority_deterministic_across_seeds() {
        let dir = std::env::temp_dir().join(format!("rs_wgcna_hub_priority_det_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let expr = "ID\ts1\ts2\ts3\ts4\ts5\ts6\n\
                    g1\t1.0\t2.0\t3.0\t4.0\t5.0\t6.0\n\
                    g2\t1.5\t2.5\t3.5\t4.5\t5.5\t6.5\n\
                    g3\t6.0\t5.0\t4.0\t3.0\t2.0\t1.0\n\
                    g4\t2.0\t1.0\t3.0\t1.0\t2.0\t3.0\n";
        std::fs::write(dir.join("step1_filtered.tsv"), expr).unwrap();
        let modules = r#"{"genes":["g1","g2","g3","g4"],"colors":["blue","blue","blue","blue"]}"#;
        std::fs::write(dir.join("step3_modules.json"), modules).unwrap();

        let hp = HubPriorityParams {
            select_module: "blue".into(),
            n_bootstraps: 20,
            seed: 42,
            top_k: 2,
            resampling: "iid".into(),
            design_confirmed: true,
            ..Default::default()
        };
        let net = NetworkParams { power: 2.0, network_type: "unsigned".into(), ..Default::default() };
        run_hub_priority(&dir, &hp, &net, 1);
        let a: HubPriorityOutput = read_json(&dir, "step8_hub_priority.json");
        run_hub_priority(&dir, &hp, &net, 1);
        let b: HubPriorityOutput = read_json(&dir, "step8_hub_priority.json");
        for (ga, gb) in a.genes.iter().zip(b.genes.iter()) {
            assert_eq!(ga.gene, gb.gene);
            assert!((ga.midrank_median.unwrap() - gb.midrank_median.unwrap()).abs() < 1e-12);
            assert!((ga.mean_top_k.unwrap() - gb.mean_top_k.unwrap()).abs() < 1e-12);
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    fn hp_dir(expr: &str, modules: &str) -> std::path::PathBuf {
        let dir = std::env::temp_dir().join(format!(
            "rs_wgcna_hp_neg_{}_{}",
            std::process::id(),
            std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).unwrap().as_nanos()
        ));
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("step1_filtered.tsv"), expr).unwrap();
        std::fs::write(dir.join("step3_modules.json"), modules).unwrap();
        dir
    }

    fn hp_net() -> NetworkParams {
        NetworkParams { power: 2.0, network_type: "unsigned".into(), ..Default::default() }
    }

    #[test]
    fn hub_priority_requires_design_confirmed() {
        let dir = hp_dir("ID\ts1\ts2\ts3\nG1\t1\t2\t3\nG2\t2\t3\t4\nG3\t4\t3\t2\n", r#"{"genes":["G1","G2","G3"],"colors":["blue","blue","blue"]}"#);
        let net = hp_net();
        // default design_confirmed = false → reject
        let hp_default = HubPriorityParams { select_module: "blue".into(), n_bootstraps: 5, seed: 1, top_k: 1, resampling: "iid".into(), ..Default::default() };
        assert!(!hp_default.design_confirmed);
        assert!(std::panic::catch_unwind(|| run_hub_priority(&dir, &hp_default, &net, 1)).is_err());
        // explicit false → reject
        let hp_false = HubPriorityParams { design_confirmed: false, ..HubPriorityParams { select_module: "blue".into(), n_bootstraps: 5, seed: 1, top_k: 1, resampling: "iid".into(), ..Default::default() } };
        assert!(std::panic::catch_unwind(|| run_hub_priority(&dir, &hp_false, &net, 1)).is_err());
        // explicit true → succeeds
        let hp_true = HubPriorityParams { design_confirmed: true, ..HubPriorityParams { select_module: "blue".into(), n_bootstraps: 5, seed: 1, top_k: 1, resampling: "iid".into(), ..Default::default() } };
        run_hub_priority(&dir, &hp_true, &net, 1);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn hub_priority_rejects_missing_module_gene() {
        // module gene G9 is not in the expression → must reject, not mislabel.
        let dir = hp_dir("ID\ts1\ts2\nG1\t1\t2\nG2\t2\t3\n", r#"{"genes":["G1","G9"],"colors":["blue","blue"]}"#);
        let hp = HubPriorityParams { select_module: "blue".into(), n_bootstraps: 5, seed: 1, top_k: 1, resampling: "iid".into(), design_confirmed: true, ..Default::default() };
        assert!(std::panic::catch_unwind(|| run_hub_priority(&dir, &hp, &hp_net(), 1)).is_err());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn hub_priority_rejects_duplicate_gene_and_short_colors() {
        // duplicate gene ID in modules
        let d1 = hp_dir("ID\ts1\ts2\nG1\t1\t2\nG2\t2\t3\n", r#"{"genes":["G1","G1"],"colors":["blue","blue"]}"#);
        let hp = HubPriorityParams { select_module: "blue".into(), n_bootstraps: 5, seed: 1, top_k: 1, resampling: "iid".into(), design_confirmed: true, ..Default::default() };
        assert!(std::panic::catch_unwind(|| run_hub_priority(&d1, &hp, &hp_net(), 1)).is_err());
        let _ = std::fs::remove_dir_all(&d1);
        // colors shorter than genes
        let d2 = hp_dir("ID\ts1\ts2\nG1\t1\t2\nG2\t2\t3\n", r#"{"genes":["G1","G2"],"colors":["blue"]}"#);
        assert!(std::panic::catch_unwind(|| run_hub_priority(&d2, &hp, &hp_net(), 1)).is_err());
        let _ = std::fs::remove_dir_all(&d2);
    }

    #[test]
    fn hub_priority_rejects_duplicate_sample_info_row() {
        let dir = hp_dir("ID\ts1\ts2\nG1\t1\t2\nG2\t2\t3\n", r#"{"genes":["G1","G2"],"colors":["blue","blue"]}"#);
        std::fs::write(dir.join("sample_info.tsv"), "sample\tgroup\ns1\ta\ns1\tb\ns2\ta\n").unwrap();
        let hp = HubPriorityParams { select_module: "blue".into(), n_bootstraps: 5, seed: 1, top_k: 1, resampling: "stratified".into(), strata_column: "group".into(), design_confirmed: true, ..Default::default() };
        assert!(std::panic::catch_unwind(|| run_hub_priority(&dir, &hp, &hp_net(), 1)).is_err());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn hub_priority_counts_invalid_rounds() {
        // G2 = [0,0,0,0,0,1] becomes constant in some iid resamples → invalid rounds.
        let dir = hp_dir(
            "ID\ts1\ts2\ts3\ts4\ts5\ts6\nG1\t1\t2\t3\t4\t5\t6\nG2\t0\t0\t0\t0\t0\t1\n",
            r#"{"genes":["G1","G2"],"colors":["blue","blue"]}"#,
        );
        let hp = HubPriorityParams { select_module: "blue".into(), n_bootstraps: 50, seed: 7, top_k: 1, resampling: "iid".into(), design_confirmed: true, ..Default::default() };
        run_hub_priority(&dir, &hp, &hp_net(), 1);
        let out: HubPriorityOutput = read_json(&dir, "step8_hub_priority.json");
        assert_eq!(out.attempted, 50);
        assert_eq!(out.valid + out.invalid, 50);
        assert!(out.invalid > 0, "expected at least one invalid round");
        assert!(out.limited);
        assert_eq!(out.genes.len(), 2);
        // partial invalid → every gene still has a row with valid stats.
        for g in &out.genes {
            assert!(g.midrank_median.is_some());
        }
        let _ = std::fs::remove_dir_all(&dir);
    }
    #[test]
    fn focused_gene_tokens_split_and_dedup() {
        let tokens = split_focused_gene_tokens("G1, G2\nG3；G1\tG4  G2");
        assert_eq!(tokens, vec!["G1", "G2", "G3", "G4"]);
    }

    #[test]
    fn focused_features_builds_subnetwork_and_warns_on_excluded_input() {
        let expr = "ID\ts1\ts2\ts3\ts4\nG1\t1\t2\t3\t4\nG2\t1\t2\t3\t4\nG3\t4\t3\t2\t1\nG4\t2\t3\t4\t5\nG5\t1\t1\t2\t3\nG6\t4\t2\t1\t4\n";
        let modules = r#"{"genes":["G1","G2","G3","G4","G5","G6"],"colors":["blue","blue","blue","red","red","grey"]}"#;
        let dir = hp_dir(expr, modules);
        let params = FocusedFeaturesParams {
            genes: "G1, G2, NOT_A_GENE".into(),
            top_neighbors: 1,
            weight_threshold: 0.0,
            max_nodes: 10,
        };
        run_focused_features(&dir, &params, &hp_net(), 1);
        let out: serde_json::Value = serde_json::from_slice(&std::fs::read(dir.join("step9_focused_features.json")).unwrap()).unwrap();
        assert_eq!(out["matched_genes"].as_array().unwrap().len(), 2);
        assert_eq!(out["excluded_genes"][0], "NOT_A_GENE");
        assert!(out["warnings"][0].as_str().unwrap().contains("Excluded 1 input gene"));
        assert!(out["n_nodes"].as_u64().unwrap() >= 2);
        assert!(out["n_edges"].as_u64().unwrap() >= 1);
        let nodes = out["network"]["nodes"].as_array().unwrap();
        assert!(nodes.iter().all(|n| n["is_focused"] == true));
        assert!(nodes.iter().filter(|n| n["is_seed"] == true).count() == 2);
        assert_eq!(out["tom_scope"], "focused_candidate_pool");
        let _ = std::fs::remove_dir_all(&dir);
    }
}
