"""Research likelihood ratios from the support-aware B-only adaptive profile."""
import bisect
import math

from .evidence import _verified, fingerprint

PROFILE_SHA = 'ee22384f850565b28e3f4704d8a615f0cd45f824baa6c2eb9f14723c1602f03a'


class AdaptiveEvidence:
    def __init__(self, model, profile_path):
        profile = _verified(profile_path, PROFILE_SHA)['modes'][model['mode']]
        if fingerprint(model) != profile['model_fingerprint']:
            raise ValueError('Adaptive evidence model fingerprint mismatch')
        self.mode = model['mode']
        self.threshold = profile['binary_threshold']
        self.bins = profile['bins']
        self.edges = profile['edges']
        self.observed_min = profile['observed_min']
        self.observed_max = profile['observed_max']
        if self.edges[0] != 0 or self.edges[-1] != 1 or len(self.edges) != len(self.bins)+1:
            raise ValueError('Invalid adaptive intervals')
        for i, row in enumerate(self.bins):
            if (row['bin'] != i or not row['supported'] or row['lower'] != self.edges[i]
                    or row['upper'] != self.edges[i+1] or row['lower'] >= row['upper']):
                raise ValueError('Invalid adaptive interval')

    def annotate(self, score):
        # The binary model can classify a score even when the LR strength
        # falls below the predefined supporting threshold.
        if score is None:
            return dict(binary_prediction=None, evidence='NOT_EVALUATED',
                        evidence_lr=None, evidence_lr_ci95=None, evidence_interval=None,
                        evidence_extrapolation=None, evidence_interpretation='NOT_EVALUATED', research_only=True)
        p = float(score)
        if not math.isfinite(p) or not 0 <= p <= 1:
            raise ValueError('Invalid model score')
        row = self.bins[bisect.bisect_right(self.edges[1:-1], p)]
        binary = 'LP_P' if p >= self.threshold else 'B_LB'
        extrapolated = not self.observed_min <= p <= self.observed_max
        if row['evidence'] == 'BELOW_SUPPORTING_THRESHOLD':
            interpretation = 'UNRESOLVED_BELOW_SUPPORTING_THRESHOLD'
        elif extrapolated:
            interpretation = 'POOLED_EVIDENCE_OUTSIDE_OBSERVED_RANGE'
        elif row['evidence'].startswith('PATHOGENIC_') != (binary == 'LP_P'):
            interpretation = 'BINARY_AND_EVIDENCE_DISAGREE'
        else:
            interpretation = 'SUPPORTS_BINARY_GROUP'
        return dict(
            binary_prediction=binary,
            binary_threshold=self.threshold, evidence=row['evidence'], evidence_lr=row['lr'],
            evidence_lr_ci95=[row['monotone_lr_low'],row['monotone_lr_high']],
            evidence_interval=[row['lower'],row['upper']],
            evidence_support_count=row['benign']+row['pathogenic'], evidence_support_groups=row['groups'],
            evidence_extrapolation=extrapolated, evidence_interpretation=interpretation,
            evidence_calibration_status='B_OOF_ADAPTIVE_RESEARCH_ONLY',
            research_only=True)
