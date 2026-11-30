"""Build the PanRes ontology from a PanRes database release.

    python code/PanResOntology.py                                  # data/panres_v3.0.0
    python code/PanResOntology.py --release data/panres_v2.1.0     # an earlier release

Inputs:
  data/<release>/          the release files made by the PanRes pipeline (see code/release.py)
  data/source_databases/   annotation files of the source databases (see its README)
  data/targets.xlsx        drugs, classes, metals, biocides and mechanisms the annotations map to

Output, in ontology/<release>/: panres_ontology.owl, PanGenes.tsv, PanProteins.tsv,
PanStructures.tsv and the build log panres_messages.log.
"""

import argparse
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SOURCES = ROOT / "data" / "source_databases"

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--release", type=Path, default=ROOT / "data" / "panres_v3.0.0",
                    help="release folder (default: data/panres_v3.0.0)")
parser.add_argument("--targets", type=Path, default=ROOT / "data" / "targets.xlsx",
                    help="drug, class and target table (default: data/targets.xlsx)")
parser.add_argument("--output", type=Path, default=None,
                    help="output folder (default: ontology/<release folder name>)")
parser.add_argument("--skip-reasoner", action="store_true", help="build without the Java reasoner")
args = parser.parse_args()

release_dir = args.release.resolve()
output_dir = (args.output or ROOT / "ontology" / release_dir.name).resolve()
targets_file = args.targets.resolve()
output_dir.mkdir(parents=True, exist_ok=True)
os.chdir(Path(__file__).resolve().parent)  # the database modules import from code/

from owlready2 import get_ontology, sync_reasoner
from loguru import logger

import model
from release import Release
from databases import panres, resfinder, resfinderfg, card, megares, amrfinderplus, argannot, metalres, bacmet, csabapal
from targets import *
from functions import export_panres2_tables

logger.add(str(output_dir / "panres_messages.log"), mode="w")   # a fresh log for each build
release = Release(release_dir)
logger.info(f"Building the PanRes ontology for release {release.version} from {release.folder}")

onto = get_ontology("http://genepi.dk/PanResOntology.owl")
logger.success(f"Created an empty ontology: {onto.base_iri}")

model.createModel(onto)
logger.success("Created the ontology model.")

# Define targets
load_targets(excelfile=str(targets_file), onto=onto, logger=logger)

# Genes, their source records, discarded genes and gene clusters
panres.add_panres_genes(release.original_genes, uc_file=release.gene_clusters, onto=onto, logger=logger,
                        discarded=release.discarded_genes, display_names=release.display_names)

# Proteins, protein clusters, and structures if the release has them
panres.add_panres_proteins(file=release.proteins, clstrs=release.protein_clusters,
                           struct_clstrs=release.structure_clusters,
                           discarded_structures_file=release.discarded_structures,
                           onto=onto, logger=logger)

# E. coli homologs, if the release has them
if release.ecoli_homologs is not None:
    panres.add_panres_ecoli_homologs(infile=release.ecoli_homologs, onto=onto, logger=logger)
else:
    logger.info("PanRes: the release has no E. coli homolog flags; skipped.")

# Annotations from the source databases
resfinder.add_resfinder_annotations(str(SOURCES / "resfinder_gene_phenotypes.txt"), onto, logger=logger)
card.add_card_annotations(str(SOURCES / "card_gene_drug_classes.tsv"), onto, logger=logger)
megares.add_megares_annotations(onto, logger=logger, mappingfile=str(SOURCES / "megares_header_mappings.csv"))
resfinderfg.add_resfinderfg_annotations(str(SOURCES / "resfinderfg_selection_antibiotics.txt"), onto, logger=logger)
amrfinderplus.add_amrfinderplus_annotations(str(SOURCES / "amrfinderplus_gene_classes.txt"), onto, logger=logger)
argannot.add_argannot_annotations(onto, logger=logger)
metalres.add_metalres_annotations(onto, logger=logger)
bacmet.add_bacmet_annotations(onto, mappingfile=str(SOURCES / "bacmet_gene_compounds.txt"), logger=logger)
csabapal.add_csabapal_annotations(onto=onto, file=str(SOURCES / "csabapal_orf_selection_antibiotics.csv"), logger=logger)

# Remove unusued classes of AntimicrobialResistanceClass and AntimicrobialResistancePhenotype
remove_unused_subclasses_with_property(onto=onto, parent_cls=onto.AntibioticResistanceClass, property_name='has_resistance_class', logger=logger)
remove_unused_subclasses_with_property(onto=onto, parent_cls=onto.AntibioticResistancePhenotype, property_name='has_predicted_phenotype', logger=logger)
remove_unused_subclasses_with_property(onto=onto, parent_cls=onto.Metal, property_name='has_predicted_phenotype', logger=logger)
remove_unused_subclasses_with_property(onto=onto, parent_cls=onto.Biocide, property_name='has_predicted_phenotype', logger=logger)
remove_unused_subclasses_with_property(onto=onto, parent_cls=onto.BiocideClass, property_name='has_resistance_class', logger=logger)
remove_unused_subclasses_with_property(onto=onto, parent_cls=onto.UnclassifiedResistance, property_name='has_predicted_phenotype', logger=logger)
remove_unused_subclasses_with_property(onto=onto, parent_cls=onto.ResistanceMechanism, property_name='has_mechanism_of_resistance', logger=logger)

reclassify_genes(onto)

if not args.skip_reasoner:
    logger.info("Syncing ontology reasonings..")
    sync_reasoner(debug=0, infer_property_values = True)

# Save the ontology and the tables
ont_file = output_dir / "panres_ontology.owl"
onto.save(file=str(ont_file), format="rdfxml")
logger.info(f"Saved ontology to file: {ont_file}.")
export_panres2_tables(onto, str(output_dir))
logger.info(f"Saved PanGenes.tsv, PanProteins.tsv and PanStructures.tsv to {output_dir}.")
