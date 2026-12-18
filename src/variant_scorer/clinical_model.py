"""Frozen Ridge inference on the verified clinical feature vector."""
import math

import numpy as np
from scipy.special import expit

from .evidence import Evidence


class ScoreContext:
    def __init__(self, model, profile_path, evidence_factory=Evidence):
        self.model = model
        self.evidence = evidence_factory(model, profile_path)
        self.features = model['features']

    def score(self, native):
        """Return research inference and separate likelihood-ratio evidence."""
        # Only None represents a verified missing score. Failed retrievals must
        # be handled before calling this method, not silently imputed.
        values = []
        for feature in self.features:
            value = native[feature]
            if value is None:
                values.append(np.nan)
                continue
            value = float(value)
            if not math.isfinite(value):
                raise ValueError('Nonfinite native feature: ' + feature)
            values.append(value)

        x = np.asarray([values], dtype=float)
        pp = self.model['preprocess']
        z = x[:, np.asarray(pp['observed'], dtype=bool)]
        missing = ~np.isfinite(z)
        if missing.all() or (self.model['mode'] == 'ALL12' and not np.isfinite(x).all()):
            return dict(status='HOLD_INSUFFICIENT_SCORES', model_score=None,
                        **self.evidence.annotate(None))

        # Use only the development-set preprocessing parameters.
        z = np.where(missing, pp['median'], z)
        if pp['indicators']:
            z = np.column_stack((z, missing.astype(float)))
        z = (z - pp['mean']) / pp['scale']

        # The first coefficient is the intercept; the remaining values are
        # the standardized scores and, for the Flexible-Score Model, missingness indicators.
        weights = np.asarray(self.model.get('coefficients', self.model.get('ridge_coefficients')))
        raw = np.clip(expit(np.column_stack((np.ones(len(z)), z)) @ weights),
                      1e-8, 1 - 1e-8)
        a, b, c = self.model['beta']
        calibrated = float(np.clip(expit(a * np.log(raw) - b * np.log1p(-raw) + c),
                                   1e-8, 1 - 1e-8)[0])
        return dict(status='RESEARCH_SCORE', model_score=calibrated,
                    mode=self.model['mode'], **self.evidence.annotate(calibrated))
