"""Compare online/offline outputs, not transport metadata. Standard library only."""
import json
import sys

def read(path):
    with open(path,encoding='utf8') as f:rows=[json.loads(s) for s in f if s.strip()]
    for row in rows:
        row.pop('data_access',None)
        row.pop('rsid_resolution',None)
    return rows

def main():
    a,b=map(read,sys.argv[1:])
    if not a or a!=b:raise SystemExit('FAIL: online/offline results differ or are empty')
    missense=[x for row in a for x in row.get('contexts',[]) if x.get('consequence')=='missense']
    if not missense:raise SystemExit('FAIL: no missense contexts evaluated')
    if not all(len(x['scores'])==12 for x in missense):raise SystemExit('FAIL: missing component keys')
    print('ONLINE/OFFLINE REPLAY PASS',len(a),'alleles,',len(missense),'missense contexts')
if __name__=='__main__':main()
