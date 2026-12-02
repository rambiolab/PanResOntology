import pandas as pd
from owlready2 import *
import re
import numpy as np
from collections import defaultdict

import sys
sys.path.append('..')
from functions import find_genes_from_database, own_headers
from targets import gene_target

agg_funcs = {
    'antibiotic': lambda x: "/".join(x)
}

acr2ab = {
    'APS': 'Apramycin',
    'CEF': 'Ceftobiprole',
    'CPR': 'Ciprofloxacin',
    'DEL': 'Delafloxacin',
    'DOX': 'Doxycycline',
    'ERA': 'Eravacycline',
    'FEP': 'Cefepime',
    'FID': 'Cefiderocol',
    'GEN': 'Gentamicin',
    'GPC': 'Gentamicin',
    'MER': 'Meropenem',
    'MOX': 'Moxifloxacin',
    'MOXa': 'Moxifloxacin',
    'OMA': 'Omadacycline',
    'POL': 'POL-7306',
    'PXB': 'Polymyxin-B',
    'SCH': 'SCH79797',
    'SPR': 'SPR-206',
    'SUL': 'Sulopenem',
    'TCS': 'Triclosan',
    'ZOL': 'Zoliflodacin',
}

def add_csabapal_annotations(file: str, onto: Ontology, logger, db_name: str = 'CsabaPal'):
    """Add annotations from the Darkua, et al. (2025) paper to the ontology

    Parameters
    ----------
    file : str
        Path to the CSV file containing the annotations
    onto : Ontology
        The ontology object to which annotations will be added.
    logger : loguru.logger
        Logger object for logging messages
    db_name : str, optional
        Name of the database, by default 'CsabaPal'

    References
    ----------
    Daruka, Lejla, et al. "ESKAPE pathogens rapidly develop resistance against antibiotics in development in vitro." Nature Microbiology (2025): 1-19.
    """

    # Load the annotation file
    anno = pd.read_csv(file, sep=',')

    # Find the genes from the specified database in the ontology
    matched_genes = find_genes_from_database(onto, database_name=db_name)

    # Lists for storing failed matches
    failed_matches = defaultdict(list)
    failed_ab_matches = defaultdict(list)

    # Loop through each matched gene and add the annotations to it
    for gene, og in matched_genes.items():

        # Every CsabaPal record of this gene (a gene can carry several ORF records, e.g. chryso- and david-
        # screens, each with its own selection antibiotics): the union of their antibiotics, in a fixed order
        orfs = [header.rsplit('|', 1)[0] for header in own_headers(gene, db_name)]
        m = anno.loc[anno['orf_unique'].isin(orfs)]
        if m.shape[0] == 0:
            failed_matches[None].append(f"{gene.name} ({og.name})")
            continue
        antibiotics = sorted({ab for value in m['antibiotic'] for ab in str(value).split('/')})

        # Loop through the acronyms for the antibiotics used in the study
        for ab_short in antibiotics:
            ab = acr2ab.get(ab_short, None)

            # Log if no translation found
            if ab is None:
                failed_matches[ab].append(f"{gene.name} ({og.name})")
                continue

            # Add it to the ontology
            success_match = gene_target(gene, og, target=ab, onto = onto, db_name = db_name)

            # Log if not found in the targets master table
            if not success_match:
                failed_ab_matches[ab].append(f"{gene.name} ({og.name})")
    
    # Output logging messages for any failed matches            
    if len(failed_matches) > 0:
        logger.error(f"{db_name}: Failed to find acronym translations or records for: {'; '.join(f'{k}: {", ".join(v)}' for k, v in failed_matches.items())}")    
    
    if len(failed_ab_matches) > 0:
        failed_ab_matches_string = "\n".join([f"{k}: {', '.join(v)}" for k, v in failed_ab_matches.items()])
        logger.warning(f"{db_name}: Failed to find the annotations for the following antibiotics:\n" + failed_ab_matches_string)
    
    # Log the successful addition of annotations
    logger.success(f"Added {db_name} annotations to the PanRes ontology.")