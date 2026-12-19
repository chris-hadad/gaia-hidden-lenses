"""Compare complete aggregate reports, including diagnostics and failures."""

import math
from common import require


def agreement(value, reference, label="report"):
    if isinstance(reference, dict):
        require(
            isinstance(value, dict) and value.keys() == reference.keys(),
            label + " fields",
        )
        for k, t in reference.items():
            agreement(value[k], t, label + "/" + k)
    elif isinstance(reference, (list, tuple)):
        require(
            isinstance(value, (list, tuple)) and len(value) == len(reference),
            label + " length",
        )
        for i, (x, y) in enumerate(zip(value, reference, strict=True)):
            agreement(x, y, label + "/" + str(i))
    elif type(reference) is float:
        require(
            type(value) is not bool
            and math.isfinite(value)
            and math.isclose(value, reference, rel_tol=1e-7, abs_tol=2e-11),
            label + " number",
        )
    elif reference is None or type(reference) in (str, int, bool):
        require(
            type(value) is type(reference) and value == reference, label + " discrete"
        )
    else:
        raise ValueError(label + " unexpected field")
