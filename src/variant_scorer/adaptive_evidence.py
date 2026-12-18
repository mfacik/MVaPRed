"""Research likelihood ratios from the support-aware B-only adaptive profile."""
import bisect
import math

from .evidence import _verified, fingerprint

# Expected SHA-256 hash for the profile JSON file
PROFILE_SHA = 'ba486b0624ecb2fbe9ec21b01ffc6ef4059101b784a54db5aa54956707502cd4'


class AdaptiveEvidence:
    def __init__(self, model, profile_path):
        # Load and verify the profile, then pick the section for this model mode
        profile = _verified(profile_path, PROFILE_SHA)['modes'][model['mode']]

        # Make sure the model matches the fingerprint saved in the profile
        if fingerprint(model) != profile['model_fingerprint']:
            raise ValueError('Adaptive evidence model fingerprint mismatch')

        # Save basic settings and bin edges from the profile
        self.mode = model['mode']
        self.threshold = profile['binary_threshold']
        self.bins = profile['bins']
        self.edges = profile['edges']
        self.observed_min = profile['observed_min']
        self.observed_max = profile['observed_max']

        # Check that edges cover [0, 1] and match the number of bins
        if self.edges[0] != 0 or self.edges[-1] != 1 or len(self.edges) != len(self.bins)+1:
            raise ValueError('Invalid adaptive intervals')

        # Check that every bin is supported, ordered, and lines up with the edges
        for i, row in enumerate(self.bins):
            if (row['bin'] != i or not row['supported'] or row['lower'] != self.edges[i]
                    or row['upper'] != self.edges[i+1] or row['lower'] >= row['upper']):
                raise ValueError('Invalid adaptive interval')

    def annotate(self, score):
        # The binary model can classify a score even when the LR strength
        # falls below the predefined supporting threshold.
        if score is None:
            # No score, so return empty/not-evaluated fields
            return dict(binary_prediction=None, evidence='NOT_EVALUATED',
                        evidence_lr=None, evidence_lr_ci95=None, evidence_interval=None,
                        evidence_extrapolation=None, evidence_interpretation='NOT_EVALUATED', research_only=True)

        # Validate that score is a finite probability in [0, 1]
        p = float(score)
        if not math.isfinite(p) or not 0 <= p <= 1:
            raise ValueError('Invalid model score')

        # Find which bin p falls into using binary search on the inner edges
        row = self.bins[bisect.bisect_right(self.edges[1:-1], p)]

        # Turn the score into a binary label using the threshold
        binary = 'LP_P' if p >= self.threshold else 'B_LB'

        # Check if p is outside the observed score range
        extrapolated = not self.observed_min <= p <= self.observed_max

        # Pick a short interpretation label based on evidence and extrapolation
        if row['evidence'] == 'BELOW_SUPPORTING_THRESHOLD':
            interpretation = 'UNRESOLVED_BELOW_SUPPORTING_THRESHOLD'
        elif extrapolated:
            interpretation = 'POOLED_EVIDENCE_OUTSIDE_OBSERVED_RANGE'
        elif row['evidence'].startswith('PATHOGENIC_') != (binary == 'LP_P'):
            interpretation = 'BINARY_AND_EVIDENCE_DISAGREE'
        else:
            interpretation = 'SUPPORTS_BINARY_GROUP'

        # Return the full evidence summary dictionary
        return dict(
            binary_prediction=binary,
            binary_threshold=self.threshold, evidence=row['evidence'], evidence_lr=row['lr'],
            evidence_lr_ci95=[row['monotone_lr_low'],row['monotone_lr_high']],
            evidence_interval=[row['lower'],row['upper']],
            evidence_support_count=row['benign']+row['pathogenic'], evidence_support_groups=row['groups'],
            evidence_extrapolation=extrapolated, evidence_interpretation=interpretation,
            evidence_calibration_status='B_OOF_ADAPTIVE_RESEARCH_ONLY',
            research_only=True)
