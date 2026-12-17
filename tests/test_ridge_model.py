"""Tests for the frozen MVaPRed model (src/variant_scorer/ridge_model_v1.py).

Each test checks one step of the formulas described in the report:
  1. missing values -> training median + missing indicator (24 inputs)
  2. Ridge logistic regression: p = sigmoid(w . [z; m] + b0)
  3. beta calibration: p_cal = sigmoid(a + b ln p - c ln(1 - p))
  4. classification: p_cal >= threshold -> P_LP_LIKE, else B_LB_LIKE
Run with:  python -m unittest tests.test_ridge_model -v
"""
import json
import math
import unittest
from pathlib import Path

import numpy as np

from src.variant_scorer.ridge_model_v1 import predict, score_one

# Resolve path to the frozen model configuration file relative to the project root
MODEL_PATH = Path(__file__).resolve().parents[1] / 'models' / 'model.json'


def manual_score(model, x):
    """Re-implements the model formulas step by step with plain Python math."""
    n = len(model['features'])
    z, m = [], []

    # Build imputed feature values and binary missingness indicators
    for j in range(n):
        missing = x[j] is None
        z.append(model['median'][j] if missing else x[j])
        m.append(1.0 if missing else 0.0)

    # Concatenate imputed values and missing indicators into a 24-element input vector
    inputs = z + m

    # Compute raw Ridge logistic regression logit and clip probability to [eps, 1 - eps]
    s = sum(w * v for w, v in zip(model['raw_weights'], inputs)) + model['raw_intercept']
    eps = model['epsilon']
    p = min(max(1 / (1 + math.exp(-s)), eps), 1 - eps)

    # Apply beta calibration to the clipped probability and clip the final output
    a, b, c = model['beta_weights']
    t = a + b * math.log(p) - c * math.log(1 - p)
    return min(max(1 / (1 + math.exp(-t)), eps), 1 - eps)


class RidgeModelTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        # Load the frozen model JSON once for all test methods in the class
        cls.model = json.loads(MODEL_PATH.read_text(encoding='utf-8'))
        cls.features = cls.model['features']
        cls.median = cls.model['median']

    def test_model_shape(self):
        """12 features, 24 weights (value + missing indicator), 3 beta parameters."""
        # Check expected parameter counts and valid probability threshold range
        self.assertEqual(len(self.features), 12)
        self.assertEqual(len(self.median), 12)
        self.assertEqual(len(self.model['raw_weights']), 24)
        self.assertEqual(len(self.model['beta_weights']), 3)
        self.assertTrue(0 < self.model['threshold'] < 1)

    def test_matches_manual_formula(self):
        """The NumPy implementation gives the same number as the written formulas."""
        # Use a seeded RNG to test randomized feature perturbations and missing patterns
        rng = np.random.default_rng(0)
        for _ in range(20):
            x = [float(v + rng.normal(0, 1)) for v in self.median]

            # Randomly mask between 0 and 5 features as None
            for j in rng.choice(12, size=int(rng.integers(0, 6)), replace=False):
                x[j] = None

            # Convert None to np.nan for predict() and compare against manual_score()
            got = predict(self.model, np.array([[np.nan if v is None else v for v in x]]))[0]
            self.assertAlmostEqual(got, manual_score(self.model, x), places=12)

    def test_output_is_probability(self):
        """Even extreme scores give a value strictly between 0 and 1."""
        # Test extreme positive/negative inputs alongside the median vector
        X = np.array([[1e6] * 12, [-1e6] * 12, self.median])
        out = predict(self.model, X)
        self.assertTrue(np.all((out > 0) & (out < 1)))

    def test_missing_uses_median(self):
        """A missing value is replaced by the training median; only the indicator differs."""
        x = list(self.median)
        x_missing = list(self.median)
        x_missing[0] = None

        # Index 12 corresponds to the missing indicator weight for the first feature
        w_indicator = self.model['raw_weights'][12]  # weight of ESM1b's missing indicator
        p_full = manual_score(self.model, x)
        p_miss = manual_score(self.model, x_missing)

        # Output should change when the indicator weight is non-zero, and stay equal if zero
        if w_indicator == 0:
            self.assertAlmostEqual(p_full, p_miss)
        else:
            self.assertNotAlmostEqual(p_full, p_miss)

        # Verify vectorized predict() matches manual_score() for a single NaN feature
        got = predict(self.model, np.array([[np.nan] + x[1:]]))[0]
        self.assertAlmostEqual(got, p_miss, places=12)

    def test_all_missing_is_hold(self):
        """If all 12 scores are missing, the variant is not scored."""
        # Pass all None values and assert hold status with no computed score
        result = score_one(self.model, {f: None for f in self.features})
        self.assertEqual(result['status'], 'HOLD_ALL_MISSING')
        self.assertIsNone(result['score'])
        self.assertEqual(result['available_features'], 0)

    def test_threshold_classification(self):
        """The label follows the 0.365 threshold on the calibrated score."""
        # Score the median feature dictionary and verify label assignment against threshold
        result = score_one(self.model, dict(zip(self.features, self.median)))
        expected = 'P_LP_LIKE' if result['score'] >= self.model['threshold'] else 'B_LB_LIKE'
        self.assertEqual(result['status'], 'SCORED_RESEARCH_ONLY')
        self.assertEqual(result['classification'], expected)
        self.assertEqual(result['missing_features'], [])

    def test_beta_calibration_is_monotonic(self):
        """Beta calibration (b, c >= 0) keeps the order of the raw probabilities."""
        # Evaluate calibrated scores across a dense grid of raw probabilities
        a, b, c = self.model['beta_weights']
        p = np.linspace(0.001, 0.999, 500)
        cal = 1 / (1 + np.exp(-(a + b * np.log(p) - c * np.log1p(-p))))

        # Confirm strictly increasing values across consecutive points
        self.assertTrue(np.all(np.diff(cal) > 0))

    def test_rejects_bad_input(self):
        """Infinite values, unknown features and wrong shapes are refused."""
        # Reject non-finite values, mismatched feature counts, and unrecognized feature names
        with self.assertRaises(ValueError):
            predict(self.model, np.array([[np.inf] * 12]))
        with self.assertRaises(ValueError):
            predict(self.model, np.zeros((1, 11)))
        with self.assertRaises(ValueError):
            score_one(self.model, {'NotAFeature': 1.0})


if __name__ == '__main__':
    unittest.main()
