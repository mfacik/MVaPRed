"""Readable 0–100 scale for the frozen, calibrated model score."""
import math


def normalized_score(score):
    """Compress log-odds by a factor of four; do not recalibrate the model."""
    if score is None:
        return None
    p = float(score)
    if not math.isfinite(p) or not 0 <= p <= 1:
        raise ValueError('Invalid calibrated score')
    # Fourth roots are equivalent to dividing log-odds by four.
    # This form also handles the exact endpoints without taking log(0).
    positive = p ** 0.25
    negative = (1 - p) ** 0.25
    return 100 * positive / (positive + negative)


def display_fields(model):
    """Additive display fields only; original values still drive all decisions."""
    return {
        'normalized_score': normalized_score(model.get('score')),
        'normalized_threshold': normalized_score(model.get('threshold')),
    }
