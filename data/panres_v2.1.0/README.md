# PanRes v2.1.0 inputs

The inputs of the published PanRes v2.1.0 ontology, moved into the release layout of `code/release.py`
for PanRes v3. Records are unchanged; only file names and the names inside changed to the PanRes naming
(old suffixes such as `_v1.0.1` and `_v1.0.1_identical` removed). Build with
`python code/PanResOntology.py --release data/panres_v2.1.0`.

| File | Was | Change |
|---|---|---|
| `panres_original_genes.tsv` | `data/PanRes_data_v1.0.0.tsv` | release columns: `pan_gene`, `gene_length`, `database` (lower case, `_genes` removed), `original_fasta_header`; same rows, same order |
| `panres_discarded_genes.tsv` | `data/discarded/panres_removed_headers.txt` | table with step and reason; the reason per gene was not recorded in v2 |
| `panres_discarded_genes_with_source_headers.csv` | `data/discarded/panres_discarded_genes.csv` | none (it was written by the old build; kept for reference) |
| `panres_gene_clusters.uc` | `data/gene_clusters.uc` | none |
| `panres_proteins.faa` | `data/proteins/panres_final_protein.faa` | headers `PAN<n>` |
| `panres_protein_clusters.clstr` | `data/proteins/panres_final_protein_50_90.faa.clstr` | names `PAN<n>` |
| `panres_structure_clusters.tsv` | `data/proteins/3d_clustering.out` | names `PAN<n>_struct` |
| `panres_discarded_structures.txt` | `data/discarded/structures_to_remove.txt` | none |
| `panres_discarded_structure_clusters.txt` | `data/discarded/structure_clusters_to_remove.txt` | none |
| `panres_ecoli_homologs.tsv` | `data/proteins/panres_ecoli_core_homologs_60_60.tsv` | names `PAN<n>` |
| `superseded/structure_clusters_before_foldseek.out` | `data/proteins/3d_clustering.out_OLD` | none; not used (structure clustering before the switch to Foldseek) |

The seqkit index `panres_final_protein.faa.fai` was removed: it was generated from the protein file
and the build no longer needs it.
