"""Regression tests for heavily annotated proteins and repeated alleles."""
import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from src.variant_scorer.reporting import write_reports
from src.variant_scorer.report_regions import compact_regions


def tag(category, name, start, end, state='VERIFIED_NATIVE', **extra):
    return dict(category=category, native_name=name, name=name,
                native_group=extra.pop('native_group', name), start1=start, end1=end,
                verification=state, provenance=[{'source': 'InterPro'}], **extra)


class CompactReportTests(unittest.TestCase):
    def test_many_candidates_and_shared_position(self):
        tags = [tag('DOMAIN','APP amyloid C',716,766,interpro_id='IPR019543',
                    native_group='InterPro:IPR019543'),
                tag('DOMAIN','IPR019543',716,766,interpro_id='IPR019543',
                    native_group='InterPro:IPR019543'),
                tag('REGION','Interaction with PSEN1',695,722),
                tag('TRANSMEMBRANE','Helical',702,722),
                tag('DOMAIN','Unrelated',50,100)]
        tags += [tag('PDB_CHAIN_RANGE',f'PDB{i}',1,770,'PROVISIONAL') for i in range(255)]
        records = []
        for alt, aa in [('A','F'),('G','G'),('T','L')]:
            context = dict(consequence='missense', change=f'V717{aa}',
                           ensembl_protein='ENSP1.1', protein_sha256='a'*64,
                           protein_position=717, region_tags=tags,
                           model=dict(status='RESEARCH_SCORE', score=0.6769, mode='ANY_SCORE',
                                      classification='LP_P', available_features=12))
            records.append(dict(query=['21',25891784,'C',alt],
                                status='MISSENSE_CONTEXTS',contexts=[context]))
        with TemporaryDirectory() as d:
            folder,_ = write_reports(records,('RaSP','PROVEAN'),d)
            text = (folder/'summary.txt').read_text()
            self.assertEqual(text.count('APP amyloid C'),1)
            self.assertEqual(text.count('Same annotations and regional metrics'),2)
            self.assertIn('Additional unverified overlaps: 255',text)
            for bad in ('PDB0','Unrelated','Spatially contained','not a clinical class','binary group'):
                self.assertNotIn(bad,text)
            self.assertLess(len(text.splitlines()),65)
            self.assertEqual([json.loads(x) for x in (folder/'results.jsonl').read_text().splitlines()],records)
            with (folder/'results.csv').open(encoding='utf-8-sig') as f:
                rows=list(csv.DictReader(f,delimiter=';'))
            self.assertEqual(len(rows),3)
            self.assertEqual(rows[0]['region_annotations'].count('IPR019543'),1)

    def test_different_ligands_and_endpoints(self):
        a=tag('BINDING_SITE','ATP',10,10,native_group='UniProt:BINDING')
        b=tag('BINDING_SITE','RNA',10,10,native_group='UniProt:BINDING')
        c=tag('DISULFIDE','Bond',5,20,relationship='BOND_ENDPOINT')
        result=compact_regions(dict(protein_position=10,region_tags=[a,b,c]))
        self.assertEqual(len(result),2)
        self.assertEqual({r['names'][0] for r in result},{'ATP','RNA'})
