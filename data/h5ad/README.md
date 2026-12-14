# Processed brain EC input

Place `brain_ec.h5ad` here or use `--input` to reference a local copy. Keep the original study file outside version control.

| Location | Expected content |
| --- | --- |
| `obs["sample"]` | Unique sample key linked to one patient and condition |
| `obs["patient_id"]` | Stable patient key shared across paired samples |
| `obs["condition"]` | `Ctrl` or `SWS` |
| `obs["louvain_EC"]` | Original EC cluster IDs from 0 through 9 |
| `X` | Log-normalized expression for the targeted panels |
| `raw.X` | Log-normalized expression across the larger gene set for scoring and markers |
| `obsm["X_umap"]` | Optional two-dimensional embedding for the UMAP plots |
| `layers["counts"]` | Optional original, untransformed molecule counts aligned with `X` |

Both matrices need unique human gene symbols as variable names. The script reports unavailable genes. It excludes cluster 9 and maps cluster 5 to vEC, 6 to aEC, and 0–4, 7 and 8 to cEC. Check the mapping before using a different clustering.

Use a curated cohort. The original analysis also excluded one sample before downstream analysis and a further pair for the tip and PI3K panels. If those samples are present, pass their local keys with the exclusion flags described in the main README. No sample identifiers are embedded in the script.
