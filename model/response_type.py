"""Translate response choices at the job boundary, keeping Parameters unchanged."""
from dataclasses import replace

NAMES = ("Linear", "Saturating", "Sigmoidal")
PAIRS = ((0, 1), (1, 1), (1, 2))


def response_pair(value):
    if value not in range(len(PAIRS)):
        raise ValueError("Response type must be 0 (linear), 1 (saturating) or 2 (sigmoidal)")
    return PAIRS[int(value)]


def comparison_value(p, key):
    if key == "response_type":
        return float(PAIRS.index((p.gamma, p.beta)))
    return getattr(p, key)


def comparison_case(base, key, value):
    if key == "response_type":
        gamma, beta = response_pair(value)
        return replace(base, gamma=gamma, beta=beta)
    if key in ("gamma", "beta"):
        if value != int(value):
            raise ValueError("Grazing switches require integer values")
        value = int(value)
    return replace(base, **{key: value})
