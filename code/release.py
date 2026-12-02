"""The files of a PanRes database release, as read by the ontology build.

A release folder (e.g. data/panres_v3.0.0/) is produced by the PanRes pipeline. All names in it follow
the PanRes naming: genes pan_<n>, gene clusters pan_cl<n>, proteins PAN<n>, protein clusters PANCL<n>,
structures PAN<n>_struct, structure clusters PANCL<n>_struct.
"""

from pathlib import Path

# Always present
REQUIRED = {
    "original_genes": "panres_original_genes.tsv",          # pan_gene, gene_length, database, original_fasta_header
    "discarded_genes": "panres_discarded_genes.tsv",        # pan_gene, step, reason, details, merged_into
    "gene_clusters": "panres_gene_clusters.uc",             # USEARCH cluster_fast output
    "proteins": "panres_proteins.faa",                      # PAN<n> protein sequences
    "protein_clusters": "panres_protein_clusters.clstr",    # CD-HIT output
}

# Present once the pipeline has produced them
OPTIONAL = {
    "structure_clusters": "panres_structure_clusters.tsv",                  # representative, member (Foldseek)
    "discarded_structures": ("panres_discarded_structures.tsv",             # structure, mean_plddt, reason, details
                             "panres_discarded_structures.txt"),            # older releases: one PAN<n>_struct per line
    "ecoli_homologs": "panres_ecoli_homologs.tsv",                          # PanProtein, is_ecoli_homolog
    "display_names": "panres_display_names.tsv",                            # pan_gene, display_name, display_source
}


class Release:
    """Paths of one release folder; optional files are None when absent."""

    def __init__(self, folder):
        self.folder = Path(folder)
        self.version = self.folder.name.removeprefix("panres_")
        missing = [name for name in REQUIRED.values() if not (self.folder / name).is_file()]
        if missing:
            raise FileNotFoundError(f"{self.folder} is missing: {', '.join(missing)}")
        for key, name in REQUIRED.items():
            setattr(self, key, str(self.folder / name))
        for key, names in OPTIONAL.items():
            found = [self.folder / n for n in ([names] if isinstance(names, str) else names)
                     if (self.folder / n).is_file()]
            setattr(self, key, str(found[0]) if found else None)
