"""The two five-read controllers. Supply log scores as exact integers or Fractions.

The possible images and their projection are specified by the paper. This
interface makes ties and examples reproducible. A real implementation would
need certified input comparisons. Random uniforms are part of the mathematical
law, not a promise that a finite-precision generator is an exact uniform.
"""

from fractions import Fraction
from math import floor

CHAINS = ((-56, -54, -52, -48, -46), (2, 4, -2, 6))


def decide(read, draw=None):
    """With draw, use the brightness rule. Without it, use the older bounded rule.

    read(day) supplies both unrounded log scores. draw() gives one common
    number in [0,1) for each read. Return True for the alternative.
    """
    counts = [0, 0]
    a = b = 0
    for step in range(5):
        lead = 0 if not step or a - b >= (2 if draw is not None else 0) else 1
        day = CHAINS[lead][counts[lead]]
        counts[lead] += 1
        x, y = read(day)
        coin = draw() if draw is not None else Fraction(1, 2)
        if (
            any(type(v) not in (int, Fraction) for v in (x, y, coin))
            or not 0 <= coin < 1
        ):
            raise ValueError("uncertified score or rounding offset")
        i, j = floor(10 * x + coin), floor(10 * y + coin)
        a += i
        b += j
        if draw is None and (max(abs(i), abs(j)) > 180 or max(abs(a), abs(b)) > 220):
            return False
    return a >= 29 or b >= 27 if draw is not None else a >= 31 or b >= 26
