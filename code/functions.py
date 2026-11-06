import subprocess
from owlready2 import *
import pandas as pd
from graphviz import Digraph
from IPython.display import Image, display

def get_instance(onto: Ontology, name: str) -> Thing:
    """Retrieves an instance from the ontology based on its name

    Parameters
    ----------
    onto : Ontology
        The ontology object
    name : str
        The name of the instance to retrieve

    Returns
    -------
    Thing
        The instance if found, otherwise None
    """

    # Clean the name by replacing spaces and hyphens with underscores
    cleaned_name = name.replace(" ", "_").replace("-", "_")

    # Construct the full IRI for the instance
    full_iri = onto.base_iri + cleaned_name

    # Search for the instance
    instance = onto.search_one(iri = full_iri)
    return instance


def get_or_create_instance(onto: Ontology, cls: Thing, name: str) -> Thing:
    """Retrieves or creates an instance in the ontology

    Parameters
    ----------
    onto : Ontology
        The ontology object
    cls : Thing
        The class of hte instance to create
    name : str
        The name of the instance

    Returns
    -------
    Thing
        The instance
    """ 
    
    # Construct the full IRI for the instance
    full_iri = onto.base_iri + name
    # Search for the instance
    instance = onto.search_one(iri=full_iri)#"*{}".format(name))
    if instance is None:
        # Create the instance if it doesn't exist
        instance = cls(name)

    return instance

def get_or_create_subclass(onto: Ontology, parent_cls: Thing, subclass_name: str) -> Thing:
    """Retrieves or creates a subclass in the ontology

    Parameters
    ----------
    onto : Ontology
        The ontology object
    parent_cls : Thing
        The parent class of the subclass.
    subclass_name : str
        The name of the subclass.

    Returns
    -------
    Thing
        The subclass
    """
    
    # Clean the subclass name by replacing spaces and hyphens with underscores
    cleaned_name = subclass_name.replace(" ", "_").replace("-", "_")

    # Search for the subclass in the ontology
    subclass_instance = onto.search_one(iri = onto.base_iri + cleaned_name)
    
    # Create if it doesnt exist
    if subclass_instance is None:
        subclass_instance = types.new_class(cleaned_name, (parent_cls, ))

        # Set the label to the original name with spaces
        subclass_instance.label = [cleaned_name]
    
    return subclass_instance


def find_original_name(gene_instance: Thing, database_name: str) -> Thing:
    """
    Finds the original name of a gene instance from a specific database.

    Parameters
    ----------
    gene_instance : Thing
        The gene instance.
    database_name : str
        The name of the database.

    Returns
    -------
    Thing
        The original gene instance if found, otherwise None.
    """
    # Check if the gene has an original name
    for og in gene_instance.same_as:
        for ogname in og.is_from_database:
            if ogname.name == database_name:
                return og

def iter_database_records(onto, database_name, header_database=None):
    """Yield each gene's own source records, never globally shared alias headers."""
    database = onto[database_name]
    if database is None:
        raise ValueError(f"Unknown source database: {database_name}")
    source = header_database or database_name
    shortnames = {'AMRFinderPlus': 'amrfinderplus', 'ARGANNOT': 'argannot',
                  'CARD': 'card_amr', 'MegaRes': 'megares', 'MetalRes': 'metalres',
                  'ResFinderFG': 'functional_amr', 'ResFinder': 'resfinder',
                  'CsabaPal': 'csabapal'}
    for gene in sorted(onto.PanGene.instances(), key=lambda value: value.name):
        if database not in gene.is_from_database:
            continue
        headers = sorted({header for header in gene.source_fasta_header
                          if header.rsplit('|', 1)[-1] == source})
        if not headers:
            raise ValueError(f"{gene.name}: no {source} FASTA header")
        for header in headers:
            original_name = clean_gene_name(header.rsplit('|', 1)[0], shortnames[source]).strip()
            original = onto[original_name] if original_name else None
            if original is None or original not in gene.same_as:
                # Some historical headers have no parseable alias. Owlready assigns
                # an automatic name; match the exact own-gene header, not that name.
                matches = sorted((og for og in gene.same_as
                                  if header in og.original_fasta_header), key=lambda og: og.name)
                if not matches:
                    raise ValueError(f"{gene.name}: source header has no linked original gene")
                original = matches[0]
            yield gene, original, header


def iter_database_genes(onto, database_name):
    """Yield all source aliases without repeating aliases with several headers."""
    seen = set()
    for gene, original, header in iter_database_records(onto, database_name):
        if (gene, original) not in seen:
            seen.add((gene, original))
            yield gene, original


def find_genes_from_database(onto: Ontology, database_name: str) -> dict:    
    """
    Finds genes from a specific database in the ontology

    Parameters
    ----------
    onto : Ontology
        The ontology object
    database_name : str
        The name of the database

    Returns
    -------
    dict
        A dictionary mapping genes to their original gene instances.
    """

    # Search for the database instance
    database_instance = onto.search_one(iri="*{}".format(database_name))
    
    if not database_instance:
        print(f"Database '{database_name}' not found in the ontology.")
        return []
    
    # Find all genes associated with the database
    genes = [gene for gene in onto.PanGene.instances() if database_instance in gene.is_from_database and onto.PanGene in gene.is_a]

    # Map genes to their original gene instances
    gene2og = {gene: find_original_name(gene, database_name) for gene in genes}
    return gene2og

def get_genes_from_database(onto: Ontology, database_name: str):
    """Query the ontology for genes from a specific database

    Parameters
    ----------
    onto : Ontology
        The loaded ontology to query
    database_name : str
        Database name to match

    Returns
    -------
    pd.DataFrame
        Dataframe of matched genes
    """
    
    gene2og = find_genes_from_database(onto = onto, database_name = database_name)
    
    df = pd.DataFrame.from_dict(gene2og, orient='index', columns=[database_name])
    df.index = [g.name for g in df.index]
    df[database_name] = df[database_name].apply(lambda x: x.name)
    return df

def clean_gene_name(gene_name: str, db: str) -> str:
    """Cleans the gene name based on the database.

    Parameters
    ----------
    gene_name : str
        The gene name to clean.
    db : str
        The name of the database the gene name is from.

    Returns
    -------
    str
        The cleaned gene name.
    """
    
    # Remove database prefix from the gene name
    gene_name = gene_name.replace(db + '|','')
    db = db.lower()
    
    # Clean the gene name based on the database
    if db == 'amrfinderplus': 
        return gene_name.split('|')[5]
    elif db == 'card_amr':
        return gene_name.split('|')[5].split(' [')[0]
    elif db == 'megares':
        return gene_name.split('|')[4]
    elif db == 'argannot':
        return ")".join(gene_name.split('|')[0].split(')')[1:])
    elif db == 'functional_amr': 
        return gene_name.split('|')[1]
    elif db == 'metalres': 
        return gene_name.split(' ')[0]
    else:
        return gene_name    

def accession_to_pubmed(accession: str) -> list:
    """
    Retrieves PubMed IDs associated with a protein or gene accession

    Parameters
    ----------
    accession : str
        The protein accession

    Returns
    -------
    list
        A list of PubMed IDs
    """

    # Construct the command to retrieve PubMed IDs
    cmd = f"esearch -db protein -query {accession} | elink -target pubmed | efetch -format uid"

    # Run the command
    p = subprocess.run(cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    
    # Check if the command was successful
    if p.returncode == 0:
        return p.stdout.decode().strip().split()
    
    return None

def get_subclasses(onto: Thing, class_name: str) -> pd.DataFrame: 
    """Find subclasses of an Ontology class

    Parameters
    ----------
    onto : Thing
        The loaded ontology to query
    class_name : str
        Subclasses of class_name to find

    Returns
    -------
    pd.DataFrame
        Column containing subclass matches of the class_name
    """
    class_match = onto.search_one(iri=f"*{class_name}")
    subclasses = [sc.name for sc in list(class_match.subclasses())]
    
    return pd.DataFrame([class_match.name] + subclasses, columns=['match'])

def class_to_genes(onto: Thing, class_instance: Thing, annotation_property: Thing) -> list:
    """Find the Pan genes that are linked by the annotation_property to the class instance

    Parameters
    ----------
    onto : Thing
        The loaded ontology to query
    class_instance : Thing
        The class instance to match for
    annotation_property : Thing
        The annotaiton property that should link the pangene to the class instance

    Returns
    -------
    list
        list of pan genes matched
    """
    
    pan_instances = pd.DataFrame(onto.PanGene.instances(), columns=['instance'])
    pan_instances['has_resistance_to_class'] = pan_instances['instance'].apply(
        lambda x: class_instance in annotation_property[x]
    )
    pan_instances = pan_instances.loc[
        pan_instances.has_resistance_to_class == True,
    ].drop(columns='has_resistance_to_class').values.tolist()  
    return pan_instances

def summarise_classes(onto: Ontology, class_name: str) -> pd.DataFrame:
    """Summarise children of an ontology class and the genes associated with the class.

    Parameters
    ----------
    onto : Ontology
        The loaded ontology to query.
    class_name : str
        The name of the ontology class in question

    Returns
    -------
    pd.DataFrame
        Return a pandas DataFrame that shows the class names, 
        class types of the match and the children, 
        and the number of genes.
    """
    subclasses = get_subclasses(onto, class_name)
    subclasses['instance'] = [onto.search_one(iri=f"*{c}") for c in subclasses.iloc[:, 0]]
    subclasses['type'] = subclasses['instance'].apply(lambda x: x.is_a[0].name)
    subclasses['n_genes'] = 0
    
    if any(subclasses['type'].str.endswith('Class')):
        annotation_property = onto.has_resistance_class
        
        subclasses.loc[
            subclasses['type'].str.endswith('Class'), 'n_genes'
        ] = subclasses.loc[
            subclasses['type'].str.endswith('Class'), 'instance'
        ].apply(
            lambda x: class_to_genes(onto = onto, class_instance = x, annotation_property = annotation_property)
        ).apply(len)
        
        
    if any(subclasses['type'].str.endswith('Phenotype')):
        annotation_property = onto.has_predicted_phenotype
    
        subclasses.loc[
            subclasses['type'].str.endswith('Phenotype'), 'n_genes'
        ] = subclasses.loc[
            subclasses['type'].str.endswith('Phenotype'), 'instance'
        ].apply(
            lambda x: class_to_genes(onto = onto, class_instance = x, annotation_property = annotation_property)
        ).apply(len)
        
    
    return subclasses.drop(columns=['instance']).rename(columns = {'match': 'Class'})

def get_annotations_of_individual(individual: Thing):
    """Get all annotations of an individual in the the ontology"""
    properties = {}
    for p in individual.get_properties():
        values = getattr(individual, p.name)
        processed_values = []
        
        for v in values:
            if isinstance(v, int):
                processed_values = v
            elif isinstance(v, str):
                processed_values.append(v)
            else:
                processed_values.append(v.name)
        
        properties[p.name] = processed_values
    
    return properties

def visualize_specific_classes(onto: Ontology, class_names: list, output_file: str ="specific_classes_visualization"):
    """
    Visualizes the relationship between specific classes in the given ontology using Graphviz.

    Parameters
    ----------
    onto : Ontology
        The ontology to visualize
    class_names : list
        A list of class names to visualize.
    output_file : str, optional
        Name of file to save the graph to, by default "specific_classes_visualization"

    
    Examples
    ----------
    >>> specific_classees = ["PanGene, "OriginalGene", "Database"]
    >>> visualize_specific_classes(onto = onto, specific_classes)
    """
    dot = Digraph(comment='Specific Classes Visualization')
    
    def add_class_and_relationships(cls):
        dot.node(cls.name, cls.name)
        for parent in cls.is_a:
            if isinstance(parent, owlready2.ThingClass):
                dot.edge(parent.name, cls.name)
                dot.node(parent.name, parent.name)
    
    # Add nodes and edges for specified classes
    for class_name in class_names:
        cls = onto[class_name]
        add_class_and_relationships(cls)
    
    # Save and render the graph
    dot.format = 'png'
    dot.render(output_file, format='png', cleanup=True)
    print(f"Visualization saved as {output_file}.png")
    
    display(Image(filename=output_file + '.png'))

def get_genes_for_class(onto: Ontology, class_name: str) -> pd.DataFrame:
    """Find  genes conferring resistance to a class or a phenotype

    Parameters
    ----------
    onto : Ontology
        The ontology object
    class_name : str
        Name of class to search

    Returns
    -------
    pd.DataFrame
        DataFrame with pan gene names, classes and phenotypes
    """
    
    # Get database instance
    class_instance = onto.search(iri=f"*{class_name}")[0]
    
    # Get genes
    genes = [
        [gene.name, gene.has_resistance_class, gene.has_predicted_phenotype] 
        for gene in onto.PanGene.instances() if class_instance in gene.has_resistance_class + gene.has_predicted_phenotype
    ]
    
    df = pd.DataFrame(genes, columns = ['pan_gene', 'resistance_class', 'resistance_phenotype'])
    df['resistance_class'] = df['resistance_class'].apply(lambda x: sorted([v.name for v in x]))
    df['resistance_phenotype'] = df['resistance_phenotype'].apply(lambda x: sorted([v.name for v in x]))
    return df

def get_genes_for_class(onto, class_name):
    
    # instance
    class_instance = onto.search(iri=f"*{class_name}")
    
    # get genes
    genes = {
        g.name: get_annotations_of_individual(g) for g in onto.PanGene.instances()
    }
    
    # convert to dataframe
    df = pd.DataFrame.from_dict(genes)
    
    # filter
    mask = df.apply(lambda x: x.astype(str).str.contains(class_name))
    hits = mask.any(axis=0)[mask.any(axis=0)].index.tolist()
    
    return df[hits].T

def original_name_to_pan(onto, gene_name):
    
    gene_name = gene_name.replace("'", "")

    # get original name instance
    instance = onto.search(iri=f"*{gene_name}")
    
    if len(instance) == 0:
        return None

    pan_instance = instance[0].has_pan_name
    if len(pan_instance) == 0:
        return None
    return pan_instance[0]

# Export PanRes2 tables
def save_list(lst):
    return "|".join(sorted({x.name for x in lst})) if lst else ""

def get_resistance_category(gene):
    types = set()
    for cls in gene.is_a:
        for anc in cls.ancestors():
            if anc.__name__ in [
                "AntimicrobialResistanceGene",
                "BiocideResistanceGene",
                "MetalResistanceGene"
            ]:
                types.add(anc)   # ← return CLASS object, not string
    return list(types)

def export_panres2_tables(onto, outdir="."):
    # map PanProtein to PanGene (inverse of translates_to)
    protein_to_gene = {
        p.name: g.name
        for g in onto.PanGene.instances()
        for p in g.translates_to
    }

    # map PanStructure to PanProteinCluster (inverse of folds_to)
    structure_to_pcluster = {
        s.name: pc.name
        for pc in onto.PanProteinCluster.instances()
        for s in pc.folds_to
    }

    # PanGene table
    rows = []
    for g in onto.PanGene.instances():

        gene_clusters = [
            c for c in g.member_of
            if c.__class__.__name__ == "PanGeneCluster"
        ]

        rows.append({
            "PanGene": g.name,
            "has_length": g.has_length[0] if g.has_length else "",
            "member_of_PanGeneCluster": save_list(gene_clusters),

            "is_from_database": save_list(g.is_from_database),
            "same_as_OriginalGene": save_list(g.same_as),
            "is_discarded": 1 if any(g.is_discarded) else 0,

            "AntibioticResistanceMechanism": save_list(g.has_mechanism_of_resistance),
            "AntibioticResistanceClass": save_list(g.has_resistance_class),
            "AntibioticResistancePhenotype": save_list(g.has_predicted_phenotype),
            "ResistanceType": save_list(get_resistance_category(g))
        })

    pd.DataFrame(rows).to_csv(
        f"{outdir}/PanGenes.tsv",
        sep="\t",
        index=False
    )

    # PanProtein table
    protein_rows = []
    for p in onto.PanProtein.instances():

        protein_clusters = [
            c for c in p.member_of
            if c.__class__.__name__ == "PanProteinCluster"
        ]

        protein_rows.append({
            "PanProtein": p.name,
            "has_length": p.has_length[0] if p.has_length else "",
            "translates_from_PanGene": protein_to_gene.get(p.name, ""),
            "member_of_PanProteinCluster": save_list(protein_clusters),
            "is_ecoli_homolog": 1 if any(p.is_ecoli_homolog) else 0,
        })

    pd.DataFrame(protein_rows).to_csv(
        f"{outdir}/PanProteins.tsv",
        sep="\t",
        index=False
    )

    # PanStructure table
    structure_rows = []

    for s in onto.PanStructure.instances():

        # skip discarded structures entirely
        if s.__class__.__name__ == "DiscardedPanStructure":
            continue

        struct_clusters = [
            c for c in s.member_of
            if c.__class__.__name__ == "PanStructureCluster"
        ]

        structure_rows.append({
            "PanStructure": s.name,
            "folds_from_PanProteinCluster": structure_to_pcluster.get(s.name, ""),
            "member_of_PanStructureCluster": save_list(struct_clusters),
        })

    pd.DataFrame(structure_rows).to_csv(
        f"{outdir}/PanStructures.tsv",
        sep="\t",
        index=False
    )

    print("PanRes2 tables created.")