"""Additional failure case. Independent velocity offsets for different pairs."""

from pathlib import Path
import json
import math
import numpy as np
from visits import moves
from model import U, V, require


def evaluate_survey(readings, shifts, complete, coin, scores):
    centre, motion, bend, average, difference = readings
    x = average + shifts
    order = complete.cumsum(axis=1)
    estimated = np.where(complete & (order <= 160), x, 0.0).sum(axis=1) / 160
    u = x - estimated[:, None]
    line = -12 * difference / (8 * U)
    v = np.hypot(abs(motion), u)
    b = np.hypot(abs(bend), line)
    proj = np.abs((motion * bend.conjugate()).real + u * line) / np.maximum(b, 1e-80)
    cosine = abs((motion * centre.conjugate()).real) / (v * abs(centre))
    index = (cosine > 0.5).astype(int) + (cosine > math.sqrt(0.75))
    snr = np.hypot(
        abs(bend) / (0.0075 * math.sqrt(1.5)), difference / (0.03 * math.sqrt(2))
    )
    group = (snr > 3.5).astype(int) + (snr > 9.0)
    velocity = np.where(group == 0, v, proj) * np.sqrt(abs(centre)) / V
    level = np.minimum((10 * velocity).astype(int), np.where(group == 0, 14, 8))
    cell = np.where(group == 0, 0, 45 + 27 * (group - 1)) + 3 * level + index
    yes = (scores[cell] > coin) & complete & (order > 160) & (order <= 610)
    return (yes.sum(axis=1) >= 152) & (order[:, -1] >= 610)


def controls():
    rng = np.random.default_rng(9542731)
    test = json.loads(Path(__file__).with_name("choices.json").read_bytes())["test"]
    scores = np.array(test["scores"])
    group = 2048
    data = []
    n = 32768
    for _ in range(52):
        rows = moves(rng, n, True, True)
        pos = rows[2]
        ok = rows[1] & (abs(pos) >= 8000) & (abs(pos) <= 12000)
        motion, bend, h, v = rows[7][0]
        sign = rng.choice([-1, 1], n)
        data.append(
            [col[ok] for col in (pos, motion, bend, (v + rows[9]) * sign, h * sign)]
        )
    inputs = [np.concatenate(a)[: group * 800].reshape(group, 800) for a in zip(*data)]
    present = rng.random((group, 800)) < 0.8
    coin = rng.random((group, 800))

    def test_shift(b):
        return evaluate_survey(inputs, b, present, coin, scores)

    zero = test_shift(0.0)
    constant = test_shift(0.10)
    require(np.array_equal(zero, constant), "the reference must remove a shared offset")
    bad = test_shift(0.10 * rng.normal(size=(group, 800)))
    return dict(
        worlds=group,
        complete=int((present.sum(axis=1) >= 610).sum()),
        ordinary=int(zero.sum()),
        shared=int(constant.sum()),
        individual=int(bad.sum()),
    )


if __name__ == "__main__":
    print(json.dumps(controls(), sort_keys=True, indent=2))
