"""Shared region definitions from the frozen regional benchmark."""
import re

# These definitions must remain identical to the benchmark rules.
FAMILY={'MEMBRANE':{'TRANSMEMBRANE','INTRAMEMBRANE','TOPOLOGICAL_DOMAIN'},
 'STRUCTURAL':{'HELIX','BETA_STRAND','TURN','COILED_COIL'},'DISORDER':{'DISORDER'},
 'FUNCTIONAL':{'ACTIVE_SITE','BINDING_SITE','FUNCTIONAL_SITE','MOTIF','CONSERVED_SITE'},
 'DOMAINS':{'DOMAIN','REPEAT'},'MOLECULAR_INTERACTIONS':{'DNA_BINDING','ZINC_FINGER','NUCLEOTIDE_BINDING','CALCIUM_BINDING','BINDING_SITE'},
 'MODIFICATIONS':{'MODIFIED_RESIDUE','GLYCOSYLATION','DISULFIDE','POST_TRANSLATIONAL_MODIFICATION','LIPIDATION','CROSS_LINK'},
 'PROTEIN_FAMILIES':{'FAMILY','HOMOLOGOUS_SUPERFAMILY'}}
DOMAIN={'DOMAIN','FAMILY','HOMOLOGOUS_SUPERFAMILY','REPEAT','MEMBER_SIGNATURE'}
LIGANDS={'DNA':r'\bDNA\b|deoxyribonucleic acid','RNA':r'\bRNA\b|ribonucleic acid',
 'ATP':r'\bATP\b|adenosine[ -]triphosphate','ADP':r'\bADP\b|adenosine[ -]diphosphate',
 'GTP':r'\bGTP\b|guanosine[ -]triphosphate','GDP':r'\bGDP\b|guanosine[ -]diphosphate',
 'CALCIUM':r'\bcalcium\b|\bCa2\+','MAGNESIUM':r'\bmagnesium\b|\bMg2\+',
 'ZINC':r'\bzinc\b|\bZn2\+','IRON':r'\biron\b|\bFe[23]\+','COPPER':r'\bcopper\b|\bCu[12]\+',
 'WATER':r'\bwater\b|\bH2O\b','NAD':r'\bNAD(?:H)?\b','NADP':r'\bNADP(?:H)?\b',
 'FAD':r'\bFAD\b|flavin adenine dinucleotide','HEME':r'\bheme\b|\bhaem\b',
 'LIPID':r'\blipid\b|\bphospholipid\b','PROTEIN':r'\bprotein[- ]binding\b',
 'MANGANESE':r'\bmanganese\b|\bMn2\+','POTASSIUM':r'\bpotassium\b','SODIUM':r'\bsodium\b'}
DOMAINS={'KINASE':r'\bkinase\b','SH2':r'\bSH2\b|Src homology 2','SH3':r'\bSH3\b|Src homology 3',
 'PDZ':r'\bPDZ\b','RRM':r'\bRRM\b|RNA recognition motif','WD40':r'\bWD[- ]?40\b|WD repeat'}


def named(row, ligands=()):
    """Identify named groups using the same taxonomy as the benchmark."""
    category = row['category']
    name = row['group_name']
    tags = set()
    # Some native feature categories already identify the function.
    direct = {
        'DNA_BINDING': 'DNA_BINDING_REGION',
        'NUCLEOTIDE_BINDING': 'NUCLEOTIDE_BINDING_REGION',
        'CALCIUM_BINDING': 'CALCIUM_BINDING_REGION',
        'ZINC_FINGER': 'ZINC_FINGER',
    }
    if category in direct:
        tags.add(direct[category])

    for ligand, pattern in LIGANDS.items():
        # A named ligand is supported by a native qualifier or an explicit
        # binding-site name. A protein family name alone is not sufficient.
        qualifier_match = any(re.search(pattern, value, re.I) for value in ligands)
        name_match = re.search(pattern, name, re.I) and (
            'binding' in name.lower() or re.fullmatch(pattern, name.strip(), re.I))
        if category == 'BINDING_SITE' and (qualifier_match or name_match):
            tags.add(ligand + '_BINDING_SITE')
        if (category in ('DNA_BINDING', 'NUCLEOTIDE_BINDING', 'CALCIUM_BINDING', 'REGION', 'DOMAIN')
                and re.search(pattern, name, re.I) and 'binding' in name.lower()):
            tags.add(ligand + '_BINDING_REGION')

    if category in ('DOMAIN', 'MEMBER_SIGNATURE', 'REPEAT'):
        for group, pattern in DOMAINS.items():
            if re.search(pattern, name, re.I):
                tags.add(group + '_DOMAIN')
    if (category in ('MODIFIED_RESIDUE', 'POST_TRANSLATIONAL_MODIFICATION')
            and re.search(r'phospho(?:serine|threonine|tyrosine|histidine|rylation)', name, re.I)):
        tags.add('PHOSPHORYLATION')
    return tags
