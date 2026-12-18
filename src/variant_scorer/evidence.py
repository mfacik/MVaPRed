"""Research evidence annotation for exactly the validated MVaPRed Ridge model."""
import bisect
import hashlib
import json
import math
from pathlib import Path

# Expected SHA-256 hashes for the calibrated profile and benchmark metrics JSON files
PROFILE_SHA256 = "3b95973530338fe8a5c946e3c6c0b4cdbde606abc30779a0b261c5c2305e3af7"
METRICS_SHA256 = "61e2a7bda708cce8ebb84f7eaacf22758842cec4bbfdf65cb8a7afefe86e876e"

def fingerprint(model):
    """Match inference parameters, not file formatting or unused four-way cuts."""
    # Pull out the core model fields so formatting changes do not break matching
    fields={k:model[k] for k in ('mode','features','preprocess','beta','binary_threshold')}

    # Support both naming conventions for Ridge coefficients and lambda
    fields['coefficients']=model.get('coefficients',model.get('ridge_coefficients'))
    if fields['coefficients'] is None:raise ValueError('missing Ridge coefficients')
    fields['lambda_ridge']=model.get('lambda_ridge',model.get('lambda'))
    if fields['lambda_ridge'] is None:raise ValueError('missing model lambda')

    # Hash canonical JSON so key order or whitespace does not change the digest
    return hashlib.sha256(json.dumps(fields,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()

def _verified(path,sha):
    # Read raw bytes first so the checksum matches the exact file on disk
    raw=Path(path).read_bytes()
    if hashlib.sha256(raw).hexdigest()!=sha:raise ValueError('MVaPRed metadata checksum mismatch: '+str(path))
    return json.loads(raw)

class Evidence:
    def __init__(self,model,profile_path):
        # Load the verified profile and check that the model matches its fingerprint
        self.profile=_verified(profile_path,PROFILE_SHA256)
        self.mode=model['mode'];self.model=self.profile['modes'][self.mode]
        if fingerprint(model)!=self.model['model_fingerprint']:
            raise ValueError('Ridge inference parameters differ from the evidence-calibrated release')

        # Validate that the evidence bins cover [0, 1] with no gaps or overlaps
        self.bins=self.model['bins']
        if not self.bins or self.bins[0]['lower']!=0 or self.bins[-1]['upper']!=1:
            raise ValueError('invalid evidence intervals')
        for i,r in enumerate(self.bins):
            if r['bin']!=i or r['lower']>=r['upper'] or (i and self.bins[i-1]['upper']!=r['lower']):
                raise ValueError('invalid evidence interval sequence')

        # Keep upper bin edges (except 1.0) for fast binary search during annotation
        self.cuts=[r['upper'] for r in self.bins[:-1]]
        self.threshold=self.model['binary_threshold']
    def annotate(self,score):
        # Missing/HOLD results must not appear as zero pathogenicity.
        if score is None:
            return dict(binary_prediction=None,evidence='NOT_EVALUATED',evidence_lr=None,
                        evidence_lr_ci95=None,evidence_interval=None,research_only=True)

        # Reject NaN, infinities, or probabilities outside [0, 1]
        p=float(score)
        if not math.isfinite(p) or not 0<=p<=1:raise ValueError('invalid model score')

        # Pick the matching bin and build the research evidence dictionary
        r=self.bins[bisect.bisect_right(self.cuts,p)]
        return dict(binary_prediction='PATHOGENIC_LIKE' if p>=self.threshold else 'BENIGN_LIKE',
                    binary_threshold=self.threshold,evidence=r['evidence'],evidence_lr=r['lr'],
                    evidence_lr_ci95=[r['lr_low'],r['lr_high']],
                    evidence_interval=[r['lower'],r['upper']],
                    evidence_support_count=r['benign']+r['pathogenic'],
                    evidence_support_groups=r['groups'],
                    evidence_calibration_status='B_OOF_RESEARCH_ONLY',research_only=True)

def load_benchmark_metrics(path):
    """Cohort-level performance, not variant-level confidence."""
    # Load and verify cohort metrics using the same pinned SHA-256 check
    return _verified(path,METRICS_SHA256)

if __name__=='__main__':
    import argparse
    # Simple CLI to annotate a single score from a model JSON and profile JSON
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--model',type=Path,required=True)
    parser.add_argument('--profile',type=Path,required=True)
    parser.add_argument('--score',type=float,required=True)
    a=parser.parse_args()
    print(json.dumps(Evidence(json.loads(a.model.read_text()),a.profile).annotate(a.score),indent=2,allow_nan=False))
