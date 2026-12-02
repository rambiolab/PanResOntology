# Source database annotation files

Read by the parsers in `code/databases/`. These files are the same for every PanRes release, so each is
named after what the ontology reads from it. Contents are unchanged from the downloads below.

| File | Database and version | What the ontology reads | Original name and source |
|---|---|---|---|
| `resfinder_gene_phenotypes.txt` | ResFinder | class, phenotype and mechanism per ResFinder gene | `phenotypes.txt`, https://bitbucket.org/genomicepidemiology/resfinder_db/raw/master/phenotypes.txt |
| `resfinderfg_selection_antibiotics.txt` | ResFinderFG v2.0 | meaning of the selection-antibiotic codes in the headers (more codes were looked up manually from the PubMed IDs; see `code/databases/resfinderfg.py`) | `additional_info.txt`, https://bitbucket.org/genomicepidemiology/resfinderfg_db/raw/cec72dd864faa11ae1301354cecd6cb71880c593/additional_info.txt |
| `card_gene_drug_classes.tsv` | CARD | drug class and mechanism per ARO accession | `aro_index.tsv`, https://card.mcmaster.ca/latest/data |
| `megares_header_mappings.csv` | MEGARes v3.00 | MEGARes headers mapped to their original databases (class information is also read from the headers) | `megares_to_external_header_mappings_v3.00.csv`, https://www.meglab.org/downloads/megares_v3.00/megares_to_external_header_mappings_v3.00.csv |
| `amrfinderplus_gene_classes.txt` | AMRFinderPlus, database 2024-12-18.1 | class, subclass and type per AMRFinderPlus gene | `ReferenceGeneCatalog.txt`, https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/latest/ReferenceGeneCatalog.txt |
| `bacmet_gene_compounds.txt` | BacMet, experimentally confirmed genes (704) | metals and biocides per BacMet gene | `BacMet_EXP.704.mapping.txt`, http://bacmet.biomedicine.gu.se/download_temporary.html |
| `csabapal_orf_selection_antibiotics.csv` | CsabaPal (Daruka et al. 2025) | selection antibiotic per ORF | `QSX_607_CsabaPal_metagenomics_metadata_final_notfiltered.csv`, ORF metadata from the authors before their final filtering |

ARG-ANNOT and MetalRes have no annotation file: their information is read from the FASTA headers.
