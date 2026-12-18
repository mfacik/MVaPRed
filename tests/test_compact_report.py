"""Regression tests for heavily annotated proteins and repeated alleles."""
import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from src.variant_scorer.reporting import write_reports
from src.variant_scorer.report_regions import compact_regions


# Helper that builds one region tag in the format the report code expects.
def tag(category, name, start, end, state='VERIFIED_NATIVE', **extra):
    return dict(category=category, native_name=name, name=name,
                native_group=extra.pop('native_group', name), start1=start, end1=end,
                verification=state, provenance=[{'source': 'InterPro'}], **extra)


class CompactReportTests(unittest.TestCase):
    # A protein with many overlapping regions and three variants at the same position.
    def test_many_candidates_and_shared_position(self):
        # Two tags are the same InterPro domain under different names; they must be merged.
        tags = [tag('DOMAIN','APP amyloid C',716,766,interpro_id='IPR019543',
                    native_group='InterPro:IPR019543'),
                tag('DOMAIN','IPR019543',716,766,interpro_id='IPR019543',
                    native_group='InterPro:IPR019543'),
                tag('REGION','Interaction with PSEN1',695,722),
                tag('TRANSMEMBRANE','Helical',702,722),
                tag('DOMAIN','Unrelated',50,100)]
        # 255 unverified PDB chain ranges: only counted in the report, not listed.
        tags += [tag('PDB_CHAIN_RANGE',f'PDB{i}',1,770,'PROVISIONAL') for i in range(255)]
        records = []
        # Three different ALT alleles at the same genomic position.
        for alt, aa in [('A','F'),('G','G'),('T','L')]:
            context = dict(consequence='missense', change=f'V717{aa}',
                           ensembl_protein='ENSP1.1', protein_sha256='a'*64,
                           protein_position=717, region_tags=tags,
                           model=dict(status='RESEARCH_SCORE', score=0.6769, mode='ANY_SCORE',
                                      classification='LP_P', available_features=12))
            records.append(dict(query=['21',25891784,'C',alt],
                                status='MISSENSE_CONTEXTS',contexts=[context]))
        # Write the reports into a temporary folder.
        with TemporaryDirectory() as d:
            folder,_ = write_reports(records,('RaSP','PROVEAN'),d)
            text = (folder/'summary.txt').read_text()
            # Summary shows each domain once and refers back for repeated alleles.
            self.assertEqual(text.count('APP amyloid C'),1)
            self.assertEqual(text.count('Same annotations and regional metrics'),2)
            self.assertIn('Additional unverified overlaps: 255',text)
            # Unverified and non-overlapping regions must not appear in the summary.
            for bad in ('PDB0','Unrelated','Spatially contained','not a clinical class','binary group'):
                self.assertNotIn(bad,text)
            self.assertLess(len(text.splitlines()),65)
            # JSONL output must equal the input records exactly.
            self.assertEqual([json.loads(x) for x in (folder/'results.jsonl').read_text().splitlines()],records)
            # CSV has one row per variant and no duplicated domain IDs.
            with (folder/'results.csv').open(encoding='utf-8-sig') as f:
                rows=list(csv.DictReader(f,delimiter=';'))
            self.assertEqual(len(rows),3)
            self.assertEqual(rows[0]['region_annotations'].count('IPR019543'),1)

    # Binding sites for different ligands at the same residue stay separate;
    # a disulfide bond only counts at its two end points, not in between.
    def test_different_ligands_and_endpoints(self):
        a=tag('BINDING_SITE','ATP',10,10,native_group='UniProt:BINDING')
        b=tag('BINDING_SITE','RNA',10,10,native_group='UniProt:BINDING')
        c=tag('DISULFIDE','Bond',5,20,relationship='BOND_ENDPOINT')
        result=compact_regions(dict(protein_position=10,region_tags=[a,b,c]))
        self.assertEqual(len(result),2)
        self.assertEqual({r['names'][0] for r in result},{'ATP','RNA'})
