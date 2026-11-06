# PanRes2 Ontology
This GitHub repository contains the "ontologisation" of the annotations for the genes and proteins part of the PanRes2 collection. 

**The OWL file can be found in the [ontology](/ontology/) folder: [panres_v2.2.owl](/ontology/panres_v2.2.owl)**

## Working With the Ontology
There are a few examples of querying the PanRes ontology in the [notebooks folder](/notebooks), specifically the Jupyter Notebook [Queries.ipynb](/notebooks/Queries.ipynb).

The ontology can also be browsed in web version: https://panres.rambio.dk/ 

## Building The Ontology From Scratch
In order to build the ontology with the genes included in the first version of PanRes, make sure to have the data files downloaded as well (see [data/](/data)).

### Requirements
To built the ontology from scratch, the following libaries are required:
```
owlready2==0.44
loguru==0.7.3
pandas==1.5.3
numpy==1.24.3

```

### Generate v2.2

From the repository root, run:

```bash
python code/PanResOntology.py --release-inputs data/v2.2 --output ontology/panres_v2.2.owl
```

The script loads the versioned gene annotations, discarded-gene list, exact
reverse-complement replacement mapping, gene-cluster assignments and filtered
proteins from [data/v2.2](data/v2.2/README.md). It also uses the existing target,
source-database annotation and protein/structure clustering files in `data/`.
Ambiguous sequences are retained unless they are exact reverse-complement
duplicates.

The build runs the Java reasoner and writes these files:

- `ontology/panres_v2.2.owl`
- `ontology/PanGenes.tsv`
- `ontology/PanProteins.tsv`
- `ontology/PanStructures.tsv`

A Java runtime must be available on `PATH` in addition to the Python dependencies.
The inputs and output path above are the defaults, so `python code/PanResOntology.py`
also generates v2.2. The script does not copy outputs to a Zenodo release folder.
For an import-only build without Java reasoning, explicitly add `--skip-reasoner`.

## PanRes API Reference
The module in [model.py](/code/model.py) defines the ontology schema for the PanRes database using `owlready2`. It includes classes for various types of resistance genes, databases, and resistance types, as well as functional properties to describe relationships and attributes.

Extended documentation on the classes and properties are described in the [model.md](docs/model.md) file.

This figure shows the information structured in the ontology for the `pan_1` gene.
![Example of PanRes ontology](panres_ont_example.png)
