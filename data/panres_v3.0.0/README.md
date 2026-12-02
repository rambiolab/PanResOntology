# PanRes v3.0.0

Made by the panres3 pipeline (`snakemake --cores 1 --use-conda`, rule `database_release`) on 2026-11-26.
Names follow the PanRes convention: genes `pan_<n>`, gene clusters `pan_cl<n>`, proteins `PAN<n>`,
protein clusters `PANCL<n>`.

| File | Contents |
|---|---|
| `panres_genes.fa` | 12,836 genes, oriented to read in the coding direction |
| `panres_proteins.faa` | 12,836 proteins, one per gene (`pan_<n>` translates to `PAN<n>`) |
| `panres_gene_clusters.uc` | USEARCH v12 `cluster_fast` at 90% identity, 90% coverage: 4,682 clusters, named `pan_cl<n>` after their centroid |
| `panres_protein_clusters.clstr` | CD-HIT 4.8.1 at 50% identity, 90% coverage of both sequences: 2,506 clusters, named `PANCL<n>` after their representative |
| `panres_original_genes.tsv` | 30,433 source records of all 14,078 PanRes genes, released and discarded (see below) |
| `panres_discarded_genes.tsv` | 1,242 discarded genes with the step and reason |
| `panres_ecoli_homologs.tsv` | 983 of 12,836 proteins are homologs of E. coli soft-core proteins (CD-HIT-2D 4.8.1, 60% identity and 60% coverage of both sequences, the gene-family definition of the E. coli pangenome of Tantoso et al. 2022; each protein judged on its own against the 193,050 soft-core proteins) |
| `panres_structure_clusters.tsv` | Foldseek 10-941cd33 `easy-cluster` (TM-align, setting cov0.8_tm0.6) of the 2,285 structures with mean pLDDT ≥ 70: 666 clusters, named `PANCL<n>_struct` after their representative `PAN<n>_struct`; two columns, representative and member, no header |
| `panres_discarded_structures.tsv` | 221 structures of protein cluster representatives left out before clustering because their mean pLDDT is below 70 |
| `panres_display_names.tsv` | a human-readable name for all 14,078 PanRes genes, released and discarded: 9,184 from a source database, the rest keep `pan_<n>` (see below) |

## Original gene records

`panres_original_genes.tsv` has one row per gene and source record: `pan_gene`, `gene_length`,
`database` (source database as named in PanRes v1, lower case) and `original_fasta_header` (the header exactly as
in PanRes v1.0.0, Zenodo 10.5281/zenodo.8055116). A gene kept from a reverse-complement duplicate pair
also lists the records of its discarded twin (`merged_into` in the discard table); the discarded gene
keeps its own records.

## Display names

`panres_display_names.tsv` (`pan_gene`, `display_name`, `display_source`) gives each gene a readable
label, for example for the website. The name comes from the gene's own records, from the first database in
the order ResFinder, AMRFinderPlus, CARD, ARG-ANNOT, MetalRes, MegaRes. Accessions, allele numbers and
class tags are removed (`blaOXA-347_1_ACWG01000053` becomes `blaOXA-347`); other characters, such as the
primes in `aac(6')-Ib`, are kept. Two names from the same database (fused genes) are joined with `/`.
Genes only in ResFinderFG or CsabaPal keep their `pan_<n>` name, and `display_source` is empty.
Display names are labels, not identifiers: different genes can share one (for example ResFinder's
`blaZ` alleles).

## Notes

- Every protein cluster representative `PAN<n>` has one structure `PAN<n>_struct` (ColabFold, rank 1 model): either in a structure cluster or in `panres_discarded_structures.tsv`.

## md5

| File | md5 |
|---|---|
| `panres_genes.fa` | `c9ee1c0e4849ddd38bc560a6e21eabfd` |
| `panres_proteins.faa` | `1c9600a714faad81004a94564bea5b04` |
| `panres_gene_clusters.uc` | `37c6b1d2aec29ae405d6f0a349b02504` |
| `panres_protein_clusters.clstr` | `5b361205762edc36dc6213ed797f83f9` |
| `panres_original_genes.tsv` | `3dba01702fc2ddea0563f268166748dc` |
| `panres_discarded_genes.tsv` | `1de795460f3ac45b9bcf7a28afefce57` |
| `panres_ecoli_homologs.tsv` | `60bfa026766d34c0a727254f307d1cc4` |
| `panres_display_names.tsv` | `b20d9a53b831486e95a68f8625ffe5e7` |
| `panres_structure_clusters.tsv` | `9ab617428e6f538a6d69385c820f09f6` |
| `panres_discarded_structures.tsv` | `aa90d8a376a1cdbf2de35d91ae21dfa7` |
