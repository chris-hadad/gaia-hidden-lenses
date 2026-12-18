"""A small rectangle covers both physical densities. No assumed likelihood fit."""

from functools import lru_cache
import numpy as np
from early import UNIT, TARGET_B, DRAG, STAR, RADIATION
from horizons import GAMMA, mesh, rulers
from common import require

BHALF = 0.000625
B0 = TARGET_B - BHALF
B1 = TARGET_B + BHALF
MBAND = (0.28, 0.31)
HIGH = 1.06
LOW = 1.0
STEP = 0.00005
BSTEP = 0.000005


def scale(law, m, b, ref=0.31):
    rd, rs, g, j = rulers(law, m, b, 0.0)
    t = np.sqrt(ref / m) * 147 / rd
    return t, 100 * rs / rd, t * (-g[:2] / rd - [0.5 / m, 0.0])


@lru_cache(maxsize=6)
def surfaces(law, factor=1):
    m = np.linspace(*MBAND, 600 * factor + 1)
    b = np.linspace(B0, B1, 250 * factor + 1)

    def grid(epoch):
        if law == "scaled":
            f = (
                147
                * (m[:, None] / 0.30) ** (-0.23)
                * (b[None, :] / TARGET_B) ** (-0.13)
            )
            return f if epoch == DRAG else f / 1.02
        require(law == "integrated", "ruler")
        x, w = mesh(0.0, epoch ** (-1), "a")
        return (UNIT * w / np.sqrt(3 * (RADIATION + m[:, None] * x))) @ (
            1 / np.sqrt(1 + 0.75 / GAMMA * x[:, None] * b)
        )

    drag = grid(DRAG)
    photon = grid(STAR)
    f = np.sqrt(0.31 / m[:, None]) * 147 / drag
    ratio = 100 * photon / drag
    require(
        np.min(f) > LOW + 0.001
        and np.max(f) < HIGH - 0.001
        and np.min(ratio) > 95
        and np.max(ratio) < 100,
        "ruler range",
    )
    require(np.max(np.diff(f, axis=0)) < 0 and np.min(np.diff(f, axis=1)) > 0, "slopes")
    for i, j in ((0, 0), (-1, -1), (365, 55), (5, 137)):
        y, z, _ = scale(law, m[i], b[j])
        require(abs(y - f[i, j]) < 1e-12 and abs(z - ratio[i, j]) < 1e-10, "tensor")
    return m, b, f, ratio


def target(law):
    return 147 / rulers(law, 0.3, TARGET_B, None)[0]
