"""Regression tests for shared aliases and mixed database FASTA headers."""
import sys
import unittest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'code'))
from owlready2 import World
import model
from functions import iter_database_genes, iter_database_records, save_list


class AnnotationSources(unittest.TestCase):
    def setUp(self):
        self.world = World()
        self.onto = self.world.get_ontology('http://test.local/annotation-sources.owl')
        model.createModel(self.onto)
        self.gene = self.onto.PanGene('pan_1')
        self.gene.is_from_database = [self.onto.CARD, self.onto.ARGANNOT]
        self.a = self.onto.OriginalGene('alias_a')
        self.b = self.onto.OriginalGene('alias_b')
        for original in [self.a, self.b]:
            original.is_from_database = [self.onto.CARD, self.onto.ARGANNOT]
        self.a.original_fasta_header = ['wrong|ARGANNOT', 'gb|A|+|1-10|ARO:1|alias_a [test]|CARD']
        self.b.original_fasta_header = ['wrong2|ARGANNOT', 'b|ARO:3|CARD']
        self.gene.same_as = [self.b, self.a]
        self.gene.source_fasta_header = ['gb|A|+|1-10|ARO:1|alias_a [test]|CARD', 'gb|A|+|1-10|ARO:2|alias_a [test]|CARD', 'gb|B|+|1-10|ARO:3|alias_b [test]|CARD']

    def tearDown(self):
        self.world.close()

    def test_all_aliases_and_all_source_headers(self):
        records = list(iter_database_records(self.onto, 'CARD'))
        self.assertEqual([header for _, _, header in records],
                         ['gb|A|+|1-10|ARO:1|alias_a [test]|CARD', 'gb|A|+|1-10|ARO:2|alias_a [test]|CARD', 'gb|B|+|1-10|ARO:3|alias_b [test]|CARD'])
        self.assertEqual({og.name for _, og in iter_database_genes(self.onto, 'CARD')},
                         {'alias_a', 'alias_b'})

    def test_header_and_alias_order_does_not_change_selection(self):
        before = list(iter_database_records(self.onto, 'CARD'))
        self.gene.same_as = list(reversed(self.gene.same_as))
        self.gene.source_fasta_header = list(reversed(self.gene.source_fasta_header))
        for original in [self.a, self.b]:
            original.original_fasta_header = list(reversed(original.original_fasta_header))
        self.assertEqual(before, list(iter_database_records(self.onto, 'CARD')))

    def test_missing_source_header_fails_instead_of_using_other_database(self):
        self.gene.source_fasta_header = ['wrong|ARGANNOT', 'not-card|CARD_EXTRA']
        with self.assertRaisesRegex(ValueError, 'no CARD FASTA header'):
            list(iter_database_records(self.onto, 'CARD'))

    def test_explicit_bacmet_provenance_uses_megares(self):
        self.gene.is_from_database.append(self.onto.BacMet)
        self.a.is_from_database.append(self.onto.BacMet)
        self.gene.source_fasta_header.append('id|type|class|mechanism|alias_a|MegaRes')
        self.assertEqual([r[2] for r in iter_database_records(self.onto, 'BacMet', 'MegaRes')],
                         ['id|type|class|mechanism|alias_a|MegaRes'])

    def test_shared_original_alias_does_not_leak_other_genes_headers(self):
        other = self.onto.PanGene('pan_2')
        other.is_from_database = [self.onto.CARD]
        other.same_as = [self.a]
        other.source_fasta_header = ['gb|Z|+|1-10|ARO:99|alias_a [other]|CARD']
        self.a.original_fasta_header.append(other.source_fasta_header[0])
        records = list(iter_database_records(self.onto, 'CARD'))
        self.assertEqual([h for g, _, h in records if g == other], list(other.source_fasta_header))
        self.assertNotIn(other.source_fasta_header[0], [h for g, _, h in records if g == self.gene])

    def test_unparseable_historical_alias_uses_exact_own_header(self):
        original = self.onto.OriginalGene('auto_named_original')
        header = 'legacy_no_parenthesis|accession|ARGANNOT'
        original.original_fasta_header = [header]
        self.gene.same_as.append(original)
        self.gene.source_fasta_header = [header]
        records = list(iter_database_records(self.onto, 'ARGANNOT'))
        self.assertEqual(records, [(self.gene, original, header)])

    def test_export_is_sorted_and_deduplicated(self):
        self.assertEqual(save_list([self.b, self.a, self.b]), 'alias_a|alias_b')


if __name__ == '__main__':
    unittest.main()
