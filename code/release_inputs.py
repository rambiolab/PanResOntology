"""Explicit, versioned release memberships and annotation replacement records."""
import csv
from collections import defaultdict


def read_tsv(path, required):
    with open(path) as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        if not set(required).issubset(reader.fieldnames or []):
            raise ValueError(f'{path}: required columns {required}')
        return list(reader)


def add_gene_clusters(onto, assignments_file, representatives_file, discarded):
    assignments = read_tsv(assignments_file, ['gene', 'cluster'])
    reps = read_tsv(representatives_file, ['cluster', 'representative', 'member_count'])
    members = defaultdict(list)
    seen = set()
    for row in assignments:
        gene, cluster = row['gene'], row['cluster']
        if gene in seen or gene in discarded or onto[gene] is None:
            raise ValueError(f'Invalid, discarded, or duplicate assigned gene: {gene}')
        seen.add(gene)
        members[cluster].append(gene)
    expected = {g.name for g in onto.PanGene.instances() if not g.is_discarded}
    if seen != expected:
        raise ValueError(f'Active gene assignments incomplete: missing={sorted(expected-seen)}, extra={sorted(seen-expected)}')
    by_cluster = {r['cluster']: r for r in reps}
    if len(by_cluster) != len(reps) or set(by_cluster) != set(members):
        raise ValueError('Representative table must have exactly one row per active cluster')
    for name, genes in members.items():
        row = by_cluster[name]
        if row['representative'] not in genes or int(row['member_count']) != len(genes):
            raise ValueError(f'Invalid representative or count for {name}')
    # Validate every input before creating any clusters.
    for name, genes in members.items():
        cluster = onto.PanGeneCluster(name)
        cluster.has_members = [str(len(genes))]
        cluster.representative_gene = [onto[by_cluster[name]['representative']]]
        for gene in genes:
            onto[gene].member_of.append(cluster)
    return len(members)


def merge_replacement_annotations(onto, replacements_file):
    """Union evidence after all database annotation loaders have completed."""
    rows = read_tsv(replacements_file, ['removed_gene', 'retained_gene', 'reason'])
    properties = ['is_from_database', 'same_as', 'source_fasta_header', 'has_resistance_class',
                  'has_predicted_phenotype', 'has_mechanism_of_resistance']
    for row in rows:
        old, new = onto[row['removed_gene']], onto[row['retained_gene']]
        if old is None or new is None or not old.is_discarded or new.is_discarded:
            raise ValueError(f'Invalid replacement: {row}')
        if old.member_of or old.translates_to:
            raise ValueError(f'Discarded gene has active memberships or protein: {old.name}')
        for name in properties:
            target = getattr(new, name)
            for value in getattr(old, name):
                if value not in target:
                    target.append(value)
        for cls in old.is_a:
            if cls != onto.DiscardedPanGene and cls not in new.is_a:
                new.is_a.append(cls)
    return len(rows)
