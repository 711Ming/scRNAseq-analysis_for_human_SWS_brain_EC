# -*- coding: utf-8 -*-
"""Human SWS brain endothelial cell analysis from a processed AnnData object."""

import argparse
from pathlib import Path
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse


# ==================== 0. Analysis settings ====================
ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "data" / "h5ad" / "brain_ec.h5ad"
DESEQ2 = ROOT / "data" / "deseq2"
OUT = ROOT / "results"
FIG = OUT / "figures"

TYPE = "cell_type_EC_2"
CLUSTER = "louvain_EC"
TYPES = ["aEC", "vEC", "cEC"]
CONDITIONS = ["Ctrl", "SWS"]
PAIR = ["patient_id", "condition"]
COLORS = {"aEC": "#d62728", "vEC": "#8c564b", "cEC": "#9467bd"}
CLUSTER_TO_TYPE = {str(i): "cEC" for i in (0, 1, 2, 3, 4, 7, 8)}
CLUSTER_TO_TYPE.update({"5": "vEC", "6": "aEC"})
CYCLE_CUTOFF = 0.2
DEC_SD = 2
GO = "GO_Biological_Process_2021"
KEGG = "KEGG_2016"
VEC_GENES = ["DLL4", "ID1", "CDK1", "KDR", "SMC4", "KLF11"]
ANNOTATION = ["ACKR1", "FBLN5", "SRARP"]
PROLIFERATION = (
    "MKI67 PCNA PCLAF MCM2 MCM4 MCM5 MCM6 TYMS RRM1 RRM2 CDC6 CDC45 GMNN TOP2A UBE2C BIRC5 "
    "CDK1 CCNB1 CCNB2 CENPF TPX2 NUSAP1 AURKB BUB1 KIF11"
).split()
S_PHASE = (
    "MCM5 PCNA TYMS FEN1 MCM2 MCM4 RRM1 UNG GINS2 MCM6 CDCA7 DTL PRIM1 UHRF1 HELLS RFC2 "
    "RPA2 NASP RAD51AP1 GMNN WDR76 SLBP CCNE2 UBR7 POLD3 MSH2 ATAD2 RAD51 RRM2 CDC45 CDC6 "
    "EXO1 TIPIN DSCC1 BLM CASP8AP2 USP1 CLSPN POLA1 CHAF1B BRIP1 E2F8"
).split()
G2M_PHASE = (
    "HMGB2 CDK1 NUSAP1 UBE2C BIRC5 TPX2 TOP2A NDC80 CKS2 NUF2 CKS1B MKI67 TMPO CENPF TACC3 "
    "SMC4 CCNB2 CKAP2L CKAP2 AURKB BUB1 KIF11 ANLN LBR CENPE CTCF NEK2 G2E3 GAS2L3 CBX5 "
    "CENPA"
).split()
DEC_GENES = (
    "APLN ANGPT2 NRP1 DLL4 PLVAP"
).split()
TIP_EXPR = (
    "APLN ANGPT2 CXCR4 KDR EFNB2 JAG1"
).split()
PI3K_EXPR = (
    "PIK3R1 PIK3R3 AKT2 PPP2R1A SOS1 IL6 EIF4B NFKB1 BCL2"
).split()
# Pathway IDs selected for the original figures.
SELECTED = {
    "vEC_GSEA": {
        "GO:0051225", "GO:0042254", "GO:0044773", "GO:0150104", "GO:0010232",
        "GO:0007043",
    },
    "cEC_GSEA": {
        "GO:0007189", "GO:0035567", "GO:0014068", "GO:0071320", "GO:0070374",
        "GO:0051276", "GO:0000281", "GO:0006336", "GO:0007080", "GO:0006650",
    },
    "vcEC_up_GO": {
        "GO:0030199", "GO:0045766", "GO:0010594", "GO:0045765", "GO:0001936",
    },
    "vcEC_up_KEGG": {
        "hsa04151", "hsa04512", "hsa04150", "hsa04611", "hsa04066",
    },
    "aEC_up_GO": {
        "GO:0048661", "GO:0043062", "GO:0030198", "GO:1990266", "GO:2001028",
    },
    "aEC_up_KEGG": {
        "hsa04151", "hsa04670", "hsa04062", "hsa04668", "hsa04810",
    },
    "dEC_GO": {
        "GO:0001569", "GO:0010594", "GO:0051491", "GO:0001570", "GO:0008284",
    },
    "dEC_KEGG": {
        "hsa04510", "hsa04512", "hsa04151", "hsa04520", "hsa04066",
    },
}



def save(name):
    plt.savefig(FIG / f"{name}.pdf", dpi=300, bbox_inches="tight")
    plt.close("all")


def available(data, genes, raw=True):
    names = data.raw.var_names if raw else data.var_names
    missing = [g for g in genes if g not in names]
    if missing:
        warnings.warn(f"Missing genes: {', '.join(missing)}")
    return [g for g in genes if g in names]


# ==================== 1. Sample selection and EC annotation ====================
def load_ec(path, exclude):
    data = sc.read_h5ad(path)
    required = PAIR + ["sample", CLUSTER]
    missing = set(required) - set(data.obs)
    if missing or data.obs[required].isna().any().any():
        raise ValueError(f"Check missing columns or values in {required}. Missing: {missing}")
    if data.raw is None or not data.var_names.is_unique or not data.raw.var_names.is_unique:
        raise ValueError("Provide unique gene symbols in X and log-normalized raw.X.")
    for key in required:
        data.obs[key] = data.obs[key].astype(str)
    keep = ~data.obs["sample"].isin(exclude) & data.obs[CLUSTER].ne("9")
    if not keep.all():
        data = data[keep].copy()
    if set(data.obs["condition"]) != set(CONDITIONS):
        raise ValueError("Both Ctrl and SWS must be present, with no other conditions.")
    labels = data.obs[CLUSTER].map(CLUSTER_TO_TYPE)
    if labels.isna().any():
        raise ValueError("Unmapped Louvain clusters. Review CLUSTER_TO_TYPE.")
    if TYPE in data.obs and not labels.eq(data.obs[TYPE].astype(str)).all():
        warnings.warn("Existing EC labels differ from the notebook mapping. Using the mapping.")
    data.obs[TYPE] = pd.Categorical(labels, categories=TYPES)
    data.obs["condition"] = pd.Categorical(data.obs.condition, categories=CONDITIONS)
    return data


# ==================== 2. EC composition and within-patient differences ====================
def composition(data):
    obs = data.obs
    counts = pd.crosstab(obs.condition, obs[TYPE]).reindex(
        index=CONDITIONS, columns=TYPES, fill_value=0)
    pct = counts.div(counts.sum(axis=1), axis=0) * 100
    pd.concat({"count": counts, "percentage": pct}, axis=1).to_csv(OUT / "condition_composition.csv")

    # Fill absent subtypes only for observed patient-condition combinations.
    n = obs.groupby(PAIR + [TYPE], observed=True).size().unstack(fill_value=0)
    n = n.reindex(columns=TYPES, fill_value=0)
    props = n.div(n.sum(axis=1), axis=0)
    long = n.stack().rename("count").to_frame()
    long["proportion"] = props.stack()
    long["percentage"] = long.proportion * 100
    long["total_count"] = long.groupby(level=[0, 1])["count"].transform("sum")
    long.to_csv(OUT / "patient_composition.csv")
    diff = paired_plot(props, "patient_composition", "Proportion")
    diff.to_csv(OUT / "paired_proportion_difference.csv")


def paired_plot(table, name, ylabel):
    fig, axes = plt.subplots((len(table.columns) + 2) // 3, 3, squeeze=False,
                             figsize=(11, 3.4 * ((len(table.columns) + 2) // 3)))
    differences = {}
    for ax, key in zip(axes.flat, table):
        pairs = table[key].unstack("condition").reindex(columns=CONDITIONS)
        ax.bar([0, 1], pairs.mean(), yerr=pairs.std().fillna(0), color=["#d3e7d5", "#ffebe0"])
        for row in pairs.to_numpy():
            ax.plot([0, 1], row, "o-", color="black", alpha=0.6, lw=1)
        ax.set(xticks=[0, 1], xticklabels=CONDITIONS, title=key, ylabel=ylabel)
        differences[key] = pairs.SWS - pairs.Ctrl
    for ax in list(axes.flat)[len(table.columns):]:
        ax.remove()
    fig.tight_layout()
    save(name)
    return pd.DataFrame(differences).dropna()


# ==================== 3. Proliferation and dEC scoring ====================
def scores(data):
    obs = data.obs
    for key, genes in [("Proliferation_score", PROLIFERATION), ("S_phase_score", S_PHASE),
                       ("G2M_phase_score", G2M_PHASE), ("dEC_score", available(data, DEC_GENES, False))]:
        genes = available(data, genes)
        if not genes:
            raise ValueError(f"No genes available for {key}.")
        sc.tl.score_genes(data, genes, score_name=key, use_raw=True, random_state=0)
        if not np.isfinite(obs[key]).all():
            raise ValueError(f"Check the expression matrix and control genes for {key}.")
    cycling = obs.S_phase_score + obs.G2M_phase_score >= CYCLE_CUTOFF
    obs["CellCyclePhase"] = np.where(cycling, "Proliferating", "Quiescent")
    obs["cycling"] = cycling
    obs.groupby(PAIR + [TYPE], observed=True)[
        ["Proliferation_score", "S_phase_score", "G2M_phase_score", "cycling"]
    ].mean().to_csv(OUT / "patient_proliferation.csv")
    fig, ax = plt.subplots(figsize=(6, 4))
    for i, (cond, color) in enumerate(zip(CONDITIONS, ["#3079a7", "#d95f49"])):
        sub = obs[obs.condition == cond]
        pct = sub.groupby(["patient_id", TYPE], observed=True).cycling.mean().unstack() * 100
        pct = pct.reindex(columns=TYPES)
        x = np.arange(len(TYPES)) + (i - 0.5) * 0.32
        ax.bar(x, pct.mean(), width=0.3, color=color, alpha=0.45, label=cond)
        for row in pct.to_numpy():
            ax.scatter(x, row, s=18, color=color)
    ax.set(xticks=np.arange(len(TYPES)), xticklabels=TYPES, ylabel="Proliferating cells (%)")
    ax.legend()
    save("proliferation")

    ctrl = obs.loc[obs.condition == "Ctrl", "dEC_score"]
    if len(ctrl) < 2 or ctrl.std() == 0:
        raise ValueError("A nonzero control SD is required for dEC scoring.")
    cutoff = ctrl.mean() + DEC_SD * ctrl.std()
    obs["is_dEC"] = obs.dEC_score >= cutoff
    obs["dEC_group"] = np.where(obs.is_dEC, "dEC", "other")
    for name, keys in [("patient", PAIR), ("condition", ["condition"])]:
        tab = obs.groupby(keys, observed=True).is_dEC.agg(["size", "sum", "mean"])
        tab.columns = ["total_cells", "dEC_cells", "dEC_prop"]
        tab["threshold"] = cutoff
        tab.to_csv(OUT / f"{name}_dEC.csv")
    if "X_umap" in data.obsm:
        plt.figure(figsize=(6, 6))
        for label, color in [("other", "lightgrey"), ("dEC", "#B22222")]:
            xy = data.obsm["X_umap"][obs.dEC_group.eq(label).to_numpy()]
            plt.scatter(*xy[:, :2].T, s=8, color=color, label=label, rasterized=True)
        plt.legend()
        plt.axis("off")
        save("dEC_umap")
    if min(obs.is_dEC.sum(), (~obs.is_dEC).sum()) < 2:
        warnings.warn("Too few cells for a dEC marker test.")
        return []
    sc.tl.rank_genes_groups(data, groupby="dEC_group", groups=["dEC"], reference="other",
                            method="wilcoxon", use_raw=True, key_added="dEC_markers")
    de = sc.get.rank_genes_groups_df(data, group="dEC", key="dEC_markers")
    de = de[(de.pvals_adj < 0.05) & (de.logfoldchanges > 0.25)]
    de.to_csv(OUT / "dEC_DEGs.csv", index=False)
    return de.names.tolist()


# ==================== 4. Annotation and targeted expression panels ====================
def panels(data, exclude):
    if "X_umap" in data.obsm:
        sc.pl.umap(data, color=TYPE, palette=COLORS, title="Brain EC subtypes", show=False)
        save("EC_umap")
    genes = available(data, ANNOTATION, False)
    if genes:
        sc.pl.stacked_violin(data, genes, groupby=TYPE, use_raw=False, show=False)
        save("annotation_markers")

    # These two paired comparisons used a restricted cohort in the notebook.
    subset = data[~data.obs["sample"].isin(exclude)]
    if not subset.n_obs:
        raise ValueError("Panel exclusions removed all cells.")
    for label, genes in [("tip", TIP_EXPR), ("PI3K", PI3K_EXPR)]:
        genes = available(subset, genes, False)
        if genes:
            expr = subset[:, genes].to_df().join(subset.obs[PAIR])
            means = expr.groupby(PAIR, observed=True).mean()
            means.to_csv(OUT / f"patient_{label}.csv")
            paired_plot(means, f"patient_{label}", "Mean expression")

    vec = data[data.obs[TYPE] == "vEC"].copy()
    genes = available(vec, VEC_GENES)
    if genes and vec.n_obs:
        sc.pl.dotplot(vec, genes, groupby="condition", use_raw=True, show=False,
                      standard_scale="var")
        save("vEC_targets")


# ==================== 5. Optional MELD and pseudo-bulk export ====================
def meld_scores(data):
    import meld

    density = meld.MELD().fit_transform(data.X, data.obs.condition.to_numpy())
    likelihood = meld.utils.normalize_densities(density)
    for label in CONDITIONS:
        data.obs[f"{label}_MELD"] = np.asarray(likelihood[label]).ravel()
    obs = data.obs
    means = obs.groupby([TYPE, "condition"], observed=True).SWS_MELD.mean().unstack()
    means["difference"] = means.SWS - means.Ctrl
    means = means.sort_values("difference")
    means.to_csv(OUT / "MELD_by_subtype.csv")
    rng = np.random.default_rng(0)
    for cond, color in zip(CONDITIONS, ["#9667B9", "#FA8415"]):
        for i, key in enumerate(means.index):
            y = obs.loc[(obs[TYPE] == key) & (obs.condition == cond), "SWS_MELD"]
            plt.scatter(i + rng.uniform(-0.2, 0.2, len(y)), y, s=8, color=color,
                        alpha=0.4, rasterized=True)
        plt.scatter(range(len(means)), means[cond], c=color, edgecolor="black", label=cond)
    plt.xticks(range(len(means)), means.index)
    plt.ylabel("SWS likelihood")
    plt.legend()
    save("MELD")


def pseudobulk(data):
    if "counts" not in data.layers:
        warnings.warn("No counts layer. Skipping pseudo-bulk export.")
        return
    x = data.layers["counts"]
    values = x.data if sparse.issparse(x) else np.asarray(x)
    if not np.isfinite(values).all() or (values < 0).any() or (values % 1 != 0).any():
        raise ValueError("counts must contain nonnegative, finite integers.")
    meta = data.obs[["sample"] + PAIR].drop_duplicates().set_index("sample")
    if not meta.index.is_unique:
        raise ValueError("Each sample must map to one patient and condition.")
    for key in TYPES:
        sub = data[data.obs[TYPE] == key]
        if not sub.n_obs:
            continue
        totals = {}
        matrix = sub.layers["counts"]
        for sample, indices in sub.obs.groupby("sample", observed=True).indices.items():
            totals[sample] = np.asarray(matrix[indices].sum(axis=0, dtype=np.int64)).ravel()
        counts = pd.DataFrame(totals, index=data.var_names)
        counts.to_csv(OUT / f"{key}_pseudo_bulk_counts.csv", index_label="gene_name")
        meta.loc[counts.columns].to_csv(OUT / f"{key}_sample_info.csv")


# ==================== 6. Optional GSEA and Enrichr analyses ====================
def pathway_figure(tab, name):
    if name not in SELECTED:
        return
    ids = tab["Term"].str.extract(r"(GO:\d+|hsa\d+)", expand=False)
    df = tab[ids.isin(SELECTED[name])].copy()
    if df.empty:
        warnings.warn(f"No selected terms found for {name}.")
        return
    if name.endswith("GSEA"):
        label = "NES"
        df[label] = pd.to_numeric(df[label])
    else:
        col = "Adjusted P-value" if name.startswith("dEC") else "P-value"
        label = f"-log10({col})"
        df[label] = -np.log10(pd.to_numeric(df[col]).clip(lower=1e-300))
    df = df.sort_values(label)
    plt.figure(figsize=(7, 0.45 * len(df) + 1))
    plt.barh(df.Term, df[label], color=np.where(df[label] > 0, "#D52625", "#A079BF"))
    plt.axvline(0, color="grey", ls="--")
    plt.xlabel(label)
    plt.title(name.replace("_", " "))
    save(name)


def enrich(genes, prefix, libraries):
    import gseapy as gp

    genes = sorted(set(genes))
    if not genes:
        warnings.warn(f"No genes for {prefix}.")
        return
    for suffix, library in libraries.items():
        name = f"{prefix}_{suffix}"
        tab = gp.enrichr(gene_list=genes, gene_sets=library, organism="Human",
                         cutoff=0.05, outdir=None).results
        if tab is None or not len(tab):
            warnings.warn(f"No results for {name}.")
            continue
        tab.to_csv(OUT / f"{name}.csv", index=False)
        pathway_figure(tab, name)


def read_de(path):
    table = pd.read_csv(path)
    required = {"gene_name", "log2FoldChange", "baseMean", "pvalue"}
    if not required.issubset(table):
        raise ValueError(f"{path.name} lacks {required - set(table)}")
    table = table.dropna(subset=["gene_name", "log2FoldChange"]).copy()
    table["gene_name"] = table.gene_name.astype(str).str.strip()
    return table[table.gene_name.ne("") & np.isfinite(table.log2FoldChange)]


def enrichment(folder, markers):
    import gseapy as gp

    libs = {"GO": GO, "KEGG": KEGG}
    enrich(markers, "dEC", libs)
    tables = {}
    for key in TYPES:
        path = folder / f"{key}_DESeq2_DEG_SWS_vs_Ctrl_2.csv"
        if not path.exists():
            warnings.warn(f"Skipping {key}. Missing {path.name}.")
            continue
        df = tables[key] = read_de(path)
        rank = df.sort_values("log2FoldChange", key=abs, ascending=False, kind="stable")
        rank = rank.drop_duplicates("gene_name").sort_values("log2FoldChange", ascending=False)
        res = gp.prerank(rnk=rank[["gene_name", "log2FoldChange"]], gene_sets=GO,
                         permutation_num=1000, outdir=None, seed=123, no_plot=True)
        name = f"{key}_GSEA"
        res.res2d.to_csv(OUT / f"{name}.csv", index=False)
        pathway_figure(res.res2d, name)
    if "aEC" in tables:
        a = tables["aEC"]
        up = a[(a.pvalue < 0.05) & (a.baseMean >= 5) & (a.log2FoldChange > 0)]
        enrich(up.gene_name, "aEC_up", libs)
    for label, sign in [("up", 1), ("down", -1)]:
        sets = {k: set(t.loc[t.log2FoldChange * sign > 0, "gene_name"]) for k, t in tables.items()}
        if "vEC" in tables:
            v = tables["vEC"]
            hits = v[(v.pvalue < 0.05) & (v.log2FoldChange * sign > 0)]
            enrich(hits.gene_name, f"vEC_{label}", {"TF": "ChEA_2016"})
        if {"vEC", "cEC"}.issubset(sets):
            shared = sets["vEC"] & sets["cEC"]
            enrich(shared, f"vcEC_{label}", libs if sign == 1 else {"GO": GO})


# ==================== 7. Run the workflow ====================
def main():
    global OUT, FIG
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=INPUT)
    parser.add_argument("--output", type=Path, default=OUT)
    parser.add_argument("--deseq2", type=Path, default=DESEQ2)
    parser.add_argument("--exclude-sample", action="append", default=[], help="Exclude from all steps.")
    parser.add_argument("--panel-exclude-sample", action="append", default=[],
                        help="Exclude only from targeted tip and PI3K comparisons.")
    parser.add_argument("--meld", action="store_true", help="Run MELD on X.")
    parser.add_argument("--enrichment", action="store_true", help="Use online gene set services.")
    args = parser.parse_args()
    if not args.input.is_file():
        parser.error(f"Missing processed EC input: {args.input}")
    OUT = args.output
    FIG = OUT / "figures"
    FIG.mkdir(parents=True, exist_ok=True)
    data = load_ec(args.input, args.exclude_sample)
    print(f"Analyzing {data.n_obs} endothelial cells.", flush=True)
    composition(data)
    markers = scores(data)
    panels(data, args.panel_exclude_sample)
    pseudobulk(data)
    if args.meld:
        meld_scores(data)
    columns = ["sample", *PAIR, TYPE, CLUSTER, "Proliferation_score", "S_phase_score",
               "G2M_phase_score", "CellCyclePhase", "dEC_score", "is_dEC", "dEC_group"]
    if args.meld:
        columns += ["Ctrl_MELD", "SWS_MELD"]
    data.obs[columns].to_csv(OUT / "cell_scores.csv", index_label="cell")
    if args.enrichment:
        enrichment(args.deseq2, markers)
    print(f"Results saved to {OUT}")


if __name__ == "__main__":
    main()
