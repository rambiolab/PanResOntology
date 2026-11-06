# PanRes v2.2 build inputs

From the PanResOntology repository, run:

```sh
python code/PanResOntology.py
```

The default build reads this folder and writes ontology/panres_v2.2.owl plus PanGenes.tsv, PanProteins.tsv and PanStructures.tsv in ontology/. The standard Java reasoning step remains enabled. Use --skip-reasoner only for an explicit import-only build, --output to choose the output OWL, or --release-inputs to select another versioned input folder. --legacy selects the original inputs and UC-derived names.

- annotations.tsv: original long-format evidence plus merged copies onto surviving gene IDs; historical discarded rows remain for provenance.
- discarded_genes.txt: combined historical and 26 newly removed IDs.
- gene_replacements.tsv: removed/retained IDs, reasons and exact reverse-complement counterparts. Used to union evidence after all annotation loaders.
- gene_clusters.tsv: one active gene and explicit stable cluster name per row. This is authoritative, rather than deriving names from UC centroids.
- gene_cluster_representatives.tsv: explicit representative and active size per cluster. Names can differ from the representative gene ID.
- proteins.faa: only active protein sequences, with all original protein representatives preserved.
- cluster_merges.tsv: audit mapping of retained/retired gene cluster names.

PAN8637 exception: retain pan_8637/PAN8637 and pan_cl8637; retire pan_cl13031 and discard pan_13031/PAN13031. Protein/structure cluster IDs remain stable. The original gene representatives pan_5125 and pan_6948 are retained.

Protein/structure clustering inputs remain the historical files in data/proteins; protein membership counts use only entries present in proteins.faa. No protein reclustering or structure prediction is run.

The release table contents and fresh gene/protein loaders were verified. The complete database annotation and Java reasoner pipeline has now been run for the exact-RC-only policy; all 26 saved-output checks passed.

## Source annotation provenance correction

Each PanGene stores its own source_fasta_header records. Annotation loaders process
all source-specific records and aliases; they do not read the first header of a
globally shared OriginalGene. Missing source records raise an explicit error.
This prevents wrong-database headers and annotation leakage across shared names.
Metadata exports sort and deduplicate labels. annotation_corrections.tsv records
two older incorrect labels removed by this correction; it does not force values
into the build. Seven regression tests cover ordering, aliases, source selection,
shared names, malformed legacy aliases, BacMet provenance and export formatting.

## Current retention policy

All ambiguous sequences are retained unless they are exact reverse-complement
duplicates. The previous 18 ambiguous-to-clean replacements and their annotation
transfers have been undone. There are 11,691 active genes/proteins, with 50
ambiguous genes retained. Only pan_11434 is removed among the ambiguous entries,
as the exact reverse complement of pan_6363. Gene representatives pan_5125 and
pan_6948 are restored to their original clusters. Only exact reverse-complement
removals remain in gene_replacements.tsv; annotations are regenerated from the
original source rows plus those exact replacement transfers.
