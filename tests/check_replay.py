"""Compare online/offline outputs, not transport metadata. Standard library only."""
import json
import sys

def read(path):
# Open the file with UTF-8 encoding and convert each non-empty line into a JSON object
    with open(path, encoding='utf8') as f:
        rows = [json.loads(s) for s in f if s.strip()]
# Clean up meta-fields that may vary depending on prior study/access status.
    for row in rows:
        row.pop('data_access', None)
        row.pop('rsid_resolution', None)
    return rows
    
def main():
# Read two output files (e.g., online and offline results) from the command line.
    a, b = map(read, sys.argv[1:])
# Verify that the results are not empty and that there are no differences between the two files.
    if not a or a != b:
        raise SystemExit('FAIL: online/offline results differ or are empty') 
# Gather all contextual instances of 'missense' variants from all records.
    missense = [
        x for row in a
        for x in row.get('contexts', [])
        if x.get('consequence') == 'missense'
    ]
# At least one missense context must have been evaluated.
    if not missense:
        raise SystemExit('FAIL: no missense contexts evaluated')
# In each missense context, verify that all 12 expected score components are complete.
    if not all(len(x['scores']) == 12 for x in missense):
        raise SystemExit('FAIL: missing component keys')
# If all checks have passed, print a summary success message
    print(
        'ONLINE/OFFLINE REPLAY PASS',
        len(a),
        'alleles,',
        len(missense),
        'missense contexts',
    )
    
if __name__ == '__main__':
    main()

