# DESeq2 results

Supply one CSV per available subtype for `--enrichment`.

- `aEC_DESeq2_DEG_SWS_vs_Ctrl_2.csv`
- `vEC_DESeq2_DEG_SWS_vs_Ctrl_2.csv`
- `cEC_DESeq2_DEG_SWS_vs_Ctrl_2.csv`

Use the full ranked gene table with columns `gene_name`, `log2FoldChange`, `pvalue` and `baseMean`. Positive fold changes indicate higher expression in SWS. For GSEA, the row with the largest absolute fold change represents each duplicated symbol.

The script skips missing subtype files. Shared directional sets require both vEC and cEC. Run DESeq2 separately using original counts and a design appropriate for the patient pairing and biological replicates.
