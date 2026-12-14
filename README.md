# Human brain endothelial cells in Sturge-Weber syndrome

This workflow compares brain endothelial cells (ECs) from Sturge-Weber syndrome (SWS) and Peri-SWS (Ctrl) tissue. It starts with a processed single-cell RNA-seq dataset and uses the original EC clusters and embedding.

## Repository structure

```text
├── README.md
├── requirements.txt
├── .gitignore
├── scripts/
│   └── human_sws_brain_ec.py
├── data/
│   ├── h5ad/README.md
│   └── deseq2/README.md
└── results/
    └── .gitkeep
```

## Run the analysis

Create a Python 3.9 environment, activate it and install the core dependencies.

```bash
python -m venv .venv
# macOS or Linux
source .venv/bin/activate
# Windows PowerShell
# .\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
```

Place the [processed EC object](data/h5ad/README.md) at `data/h5ad/brain_ec.h5ad`. Run the following command from the repository root.

```bash
python scripts/human_sws_brain_ec.py
```

Use `--input` and `--output` to select other paths. Use a separate output directory for each cohort. The script removes cluster 9. If the input still contains excluded samples, supply the local sample keys. The example below uses placeholders.

```bash
python scripts/human_sws_brain_ec.py --exclude-sample SAMPLE_A --panel-exclude-sample SAMPLE_B --panel-exclude-sample SAMPLE_C
```

The first exclusion applies to the entire analysis. The other two apply only to the paired tip-cell and PI3K expression panels. Without these flags, all eligible samples contribute to those panels.

## Analyses and outputs

The script writes CSV tables to `results/` and PDF figures to `results/figures/`.

| Analysis | Main output | Interpretation |
| --- | --- | --- |
| EC annotation | `EC_umap.pdf`, `annotation_markers.pdf` | Arterial (aEC), venous (vEC) and capillary (cEC) labels and marker expression |
| Composition | `patient_composition.csv`, `paired_proportion_difference.csv` | Subtype fractions within each patient and condition, with SWS minus Ctrl for complete pairs |
| Proliferation | `patient_proliferation.csv`, `proliferation.pdf` | Mean gene scores and cycling fractions by patient, condition and subtype |
| dEC signature | `patient_dEC.csv`, `condition_dEC.csv`, `dEC_DEGs.csv` | Frequency and markers of high-scoring ECs across subtypes |
| Targeted expression | `patient_tip.pdf`, `patient_PI3K.pdf`, `vEC_targets.pdf` | Paired patient means for two gene panels and a vEC marker dot plot |
| Pseudo-bulk | `*_pseudo_bulk_counts.csv`, `*_sample_info.csv` | Gene-by-sample sums and matching metadata for each EC subtype, when original counts are available |

Patient plots show individual observations and connect matched conditions. The paired composition and expression bars show means with sample standard deviations. Pooled condition percentages weight each cell equally. Treat patients as biological replicates when drawing conclusions.

### Scoring rules

- The cycling label requires a combined S-phase and G2/M score of at least 0.2. The separate proliferation score summarizes the broader gene panel.
- The dEC score uses APLN, ANGPT2, NRP1, DLL4 and PLVAP. Cells at or above the Ctrl mean plus two sample standard deviations receive the dEC label. This label can overlap any of the three EC subtypes.
- A Wilcoxon test compares dEC with the remaining ECs. The marker table retains adjusted P < 0.05 and log fold change > 0.25. The same expression data define and characterize the group, so the markers are exploratory.

## Optional analyses

Install the packages for the steps you need.

```bash
python -m pip install meld
python scripts/human_sws_brain_ec.py --meld

python -m pip install gseapy
python scripts/human_sws_brain_ec.py --enrichment --deseq2 data/deseq2
```

**MELD** estimates the SWS likelihood for each cell and summarizes it by subtype and condition.

**Enrichment** uses online gene set services. Enrichr receives gene lists. Enable this option only when sharing these gene lists is permitted.

- GSEA ranks the [external DESeq2 results](data/deseq2/README.md) by log2 fold change for each subtype and uses GO Biological Process 2021 with 1,000 permutations.
- Shared vEC and cEC sets use the direction of fold change alone. Both directions undergo GO analysis. The shared upregulated set also undergoes KEGG 2016 analysis.
- Upregulated aEC genes require nominal P < 0.05 and baseMean ≥ 5 for GO and KEGG. The vEC transcription factor analysis uses ChEA 2016 with nominal P < 0.05 for each direction.
- The dEC marker list undergoes GO and KEGG analysis independently of the DESeq2 files. Tables retain the returned terms. Figures show selected pathways from the original analysis.

## Data and reproducibility

The core workflow was run locally on the processed brain EC object. Missing panel genes are reported and omitted. UMAP plots require an existing embedding. The optional MELD and online enrichment steps were outside this validation run.

Pseudo-bulk export requires original integer counts in `layers["counts"]`. The script skips export when the layer is absent. It never rounds log-normalized expression to create counts. DESeq2 runs separately.

Keep study data, sample keys, cell-level results and clinical metadata private. The repository contains code and input specifications only.
