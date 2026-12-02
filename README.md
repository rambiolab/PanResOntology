# PanRes Ontology
This GitHub repository contains the "ontologisation" of the annotations for the genes and proteins part of the PanRes collection. 

**The OWL file can be found in the [ontology](/ontology/) folder: [panres_ontology.owl](/ontology/panres_v3.0.0/panres_ontology.owl) (PanRes v3.0.0)**

## Working With the Ontology
There are a few examples of querying the PanRes ontology in the [notebooks folder](/notebooks), specifically the Jupyter Notebook [Queries.ipynb](/notebooks/Queries.ipynb).

The ontology can also be browsed in web version: https://panres.rambio.dk/ 

## Building The Ontology From Scratch
The ontology is built from a PanRes database release, the annotation files of the source databases,
and the drug and class table `data/targets.xlsx` (see [data/](/data)).

- `data/panres_v3.0.0/`: the release made by the PanRes pipeline (genes, proteins, gene and protein clusters,
  original gene records, discarded genes with the reason; structures once predicted).
- `data/panres_v2.1.0/`: the inputs of the published v2.1.0 ontology, in the same layout.
- `data/source_databases/`: annotation files of the source databases, the same for every release.

### Requirements
To build the ontology from scratch, the following libaries are required:
```
owlready2==0.44
loguru==0.7.3
pandas==1.5.3
numpy==1.24.3
```
The reasoner needs Java.

### Execute
```
python code/PanResOntology.py                                # release data/panres_v3.0.0
python code/PanResOntology.py --release data/panres_v2.1.0   # another release
```
This writes `panres_ontology.owl`, `PanGenes.tsv`, `PanProteins.tsv`, `PanStructures.tsv` and the build log
to `ontology/<release>/`. `--skip-reasoner` builds without the Java reasoner.

## PanRes API Reference
The module in [model.py](/code/model.py) defines the ontology schema for the PanRes database using `owlready2`. It includes classes for various types of resistance genes, databases, and resistance types, as well as functional properties to describe relationships and attributes.

Extended documentation on the classes and properties are described in the [model.md](docs/model.md) file.

This figure shows the information structured in the ontology for the `pan_1` gene.
![Example of PanRes ontology](panres_ont_example.png)

## Citation

If you use PanRes, please cite:

Vojtková M, et al. PanRes: a database of latent and acquired antimicrobial resistance allowing 3D-based protein homology search. *Bioinformatics* 2026;42(10). https://doi.org/10.1093/bioinformatics/btag776
