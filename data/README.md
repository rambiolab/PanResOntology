# Data

| Folder / file | What it is |
|---|---|
| `panres_v3.0.0/` | PanRes v3.0.0 release files, made by the panres3 pipeline (`database_v3.0.0/`) |
| `panres_v2.1.0/` | PanRes v2.1.0 inputs, in the same layout, to rebuild the v2.1 ontology |
| `panres_v1.0.0/` | PanRes v1.0.0 gene records (original FASTA headers of every source record) |
| `source_databases/` | Annotation files of the source databases, read by `code/databases/` |
| `targets.xlsx` | Drugs, classes, metals, biocides and mechanisms that annotations map to |
| `targets_changes_panres3.tsv` | Every change made to `targets.xlsx` for PanRes v3, with the reason |

A release folder holds the files listed in `code/release.py`. All names follow the PanRes naming:
genes `pan_<n>`, gene clusters `pan_cl<n>`, proteins `PAN<n>`, protein clusters `PANCL<n>`,
structures `PAN<n>_struct`, structure clusters `PANCL<n>_struct`.
