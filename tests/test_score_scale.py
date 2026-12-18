"""Tests for the presentation scale without changes to model inference."""
import json
import math
import unittest
from pathlib import Path

from src.variant_scorer.score_scale import normalized_score, display_fields
from src.variant_scorer.adaptive_evidence import AdaptiveEvidence


class ScoreScaleTests(unittest.TestCase):
    def test_endpoints_and_order(self):
        self.assertIsNone(normalized_score(None))
        self.assertEqual(normalized_score(0), 0)
        self.assertEqual(normalized_score(0.5), 50)
        self.assertEqual(normalized_score(1), 100)
        points = [0, 1e-8, .0001, .002643, .01, .05, .5, .95, .999, 1]
        scores = [normalized_score(p) for p in points]
        self.assertTrue(all(a < b for a, b in zip(scores, scores[1:])))
        for p in points[1:-1]:
            expected = 100 / (1 + math.exp(-math.log(p/(1-p))/4))
            self.assertAlmostEqual(normalized_score(p), expected, places=11)
        for bad in (-.01, 1.01, float('nan'), float('inf')):
            with self.assertRaises(ValueError):
                normalized_score(bad)

    def test_original_thresholds_and_evidence(self):
        assets = Path(__file__).resolve().parents[1] / 'models' / 'clinical'
        for mode in ('ANY_SCORE', 'ALL12'):
            model = json.loads((assets / f'model_{mode}.json').read_text())
            evidence = AdaptiveEvidence(model, assets / 'adaptive_evidence_profile.json')
            threshold = evidence.threshold
            # Test original decision and every exact internal evidence boundary.
            for p in [0, 1, threshold, threshold-1e-9, threshold+1e-9,
                      *[b['lower'] for b in evidence.bins]]:
                raw = evidence.annotate(p)
                output = dict(raw, score=p, threshold=threshold)
                before = output.copy()
                output.update(display_fields(output))
                self.assertEqual({k: output[k] for k in before}, before)
                self.assertEqual(p >= threshold,
                                 output['normalized_score'] >= output['normalized_threshold'])

    def test_missing_value(self):
        out = display_fields({'score': None, 'threshold': .3216})
        self.assertIsNone(out['normalized_score'])
        self.assertGreater(out['normalized_threshold'], 0)
