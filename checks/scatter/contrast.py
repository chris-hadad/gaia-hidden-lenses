"""Full residual spaces. Each column choice uses the design alone."""

from collections import deque
import math
import numpy as np
from scipy import linalg as la
from scipy.sparse import csr_matrix
from common import require


def sym(a):
    return (a + a.T) * 0.5


def norm(a):
    return float(la.norm(a))


def forest(keys, labels):
    """Orient original edges from value to survey. Retain each fundamental cycle."""
    k, h = np.unique(keys, return_inverse=True)
    g, s = np.unique(labels, return_inverse=True)
    n = len(h)
    require(n == len(s) and n > 0, "incidence")
    nodes = len(k) + len(g)
    adj = [[] for _ in range(nodes)]
    parents = list(range(nodes))

    def root(i):
        while parents[i] != i:
            i = parents[i]
        return i

    cycles = []
    redundant = []
    for i, (x, y) in enumerate(zip(h, s + len(k), strict=True)):
        u, v = root(x), root(y)
        if u != v:
            parents[u] = v
            adj[x].append((y, i, 1))
            adj[y].append((x, i, -1))
            continue
        # The old tree supplies a path from y back to x.
        visit = {y: None}
        todo = deque([y])
        while x not in visit:
            cur = todo.popleft()
            for j, e, sgn in adj[cur]:
                if j not in visit:
                    visit[j] = (cur, e, sgn)
                    todo.append(j)
        row = np.zeros(n, dtype=np.int8)
        row[i] = 1
        j = x
        while j != y:
            j, e, w = visit[j]
            row[e] = w
        cycles.append(row)
        redundant.append(i)

    count = len({root(a) for a in range(nodes)})
    a = np.asarray(cycles).reshape((-1, n))
    require(
        len(a) == n - nodes + count and np.array_equal(a[:, redundant], np.eye(len(a))),
        "cycle rank",
    )
    # One omitted survey column per component. The remaining columns are independent.
    used = set()
    retain = []
    for j in range(len(g)):
        c = root(len(k) + j)
        if c in used:
            retain.append(j)
        used.add(c)
    require(len(used) == count, "isolated value node")
    b = csr_matrix(
        (
            np.ones(2 * n, dtype=np.int32),
            (np.tile(np.arange(n), 2), np.r_[h, s + len(k)]),
        ),
        shape=(n, nodes),
    )
    require(np.all((b.T @ a.T) == 0), "both nuisance families")
    columns = np.r_[np.arange(len(k)), len(k) + np.array(retain, dtype=int)]
    return a.astype(float), b[:, columns].toarray().astype(float), count


def independent(x):
    """Select a column basis by symmetric fraction-free elimination on an integer Gram."""
    require(
        x.ndim == 2
        and x.dtype == np.int64
        and len(x) > 0
        and len(x) * int(np.abs(x).max()) ** 2 < 2**62,
        "bounded design",
    )
    g = (x.T @ x).astype(object)
    previous = 1
    keep = []
    for i in range(g.shape[0]):
        p = g[i, i]
        require(p >= 0, "Gram sign")
        if not p:
            require(not np.any(g[i, i:]), "dependent row")
            continue
        keep.append(i)
        q = g[i, i + 1 :]
        z = g[i + 1 :, i + 1 :] * p - np.outer(q, q)
        require(not np.any(z % previous), "fraction-free")
        g[i + 1 :, i + 1 :] = z // previous
        previous = p
    return np.asarray(keep, dtype=int)


def curve(z, groups, width=2500):
    """Hat functions in printed 1e-5 units, continuous piecewise linear in z."""
    t = np.asarray([int(v * 100000) for v in z], dtype=np.int64)
    require(
        width > 0
        and 240000 % width == 0
        and len(t) == len(groups)
        and all(x == v * 100000 for x, v in zip(t.tolist(), z, strict=True))
        and min(t) >= 0
        and max(t) <= 240000,
        "knot support",
    )
    m = 240000 // width
    cells = np.minimum(t // width, m - 1)
    w = t - cells * width
    x = np.zeros((len(z), m + 1), dtype=np.int64)
    x[np.arange(len(t)), cells] = width - w
    x[np.arange(len(t)), cells + 1] = w
    require(
        np.all(x.sum(axis=1) == width) and np.array_equal(x @ np.arange(m + 1), t),
        "constant and slope",
    )
    _, idx = np.unique(groups, return_inverse=True)
    full = np.column_stack((np.eye(idx.max() + 1, dtype=np.int64)[idx], x))
    keep = independent(full)
    return full[:, keep].astype(float), full.astype(float), w.astype(float)


def rank_audit(x, full):
    norms = la.norm(full, axis=0)
    y = full[:, norms > 0] / norms[norms > 0]
    v = la.svdvals(y)
    k = x.shape[1]
    require(
        k > 0 and v[k - 1] > 1e-7 and np.all(v[k:] < 1e-10), "integer rank disagreement"
    )
    return float(v[k - 1])


def protected_operator(p, x):
    """R=P-PX(X'PX)^(-1)X'P with a two-sided relative-to-P error allowance."""
    # The finite matrix T is a certificate proposal. Recompute B=XT explicitly.
    u = la.cholesky(p)
    norms = la.norm(x, axis=0)
    require(np.min(norms) > 0, "empty column")
    _, h = la.qr(u @ (x / norms), mode="economic")
    k = h.shape[0]
    t = la.solve_triangular(h, np.eye(k)) / norms[:, None]
    b = x @ t
    z = p @ b
    g = b.T @ z
    r = sym(p - z @ z.T)
    # For the supplied experiment verify the two norm limits on opening.
    # Check the same bounds on the synthetic scale fixture.
    require(la.norm(p, np.inf) < 1136, "precision units")
    gamma = 2e-12
    eb = gamma * norm(np.abs(x) @ np.abs(t))
    ez = gamma * norm(np.abs(p) @ np.abs(b))
    egram = norm(g - np.eye(k)) + gamma * (1 + norm(b) * norm(z))
    egram += 1136 * eb * (2 * norm(b) + eb) + norm(b) * ez
    ew = math.sqrt(1136) * eb + math.sqrt(8.17) * ez
    charge = egram + (2 * math.sqrt(1 + egram) + ew) * ew
    charge += 8.17 * gamma * (norm(p) + norm(z) ** 2)
    require(egram < 0.01 and charge < 1e-4, "projection resolution")
    return r, float(charge * 1.01 + 1e-10)


def cycle_operator(p, c, values, groups):
    """Compare integer fundamental cycles with simultaneous dense precision removal."""
    a, x, ncomp = forest(values, groups)
    k = len(a)
    require(k > 0, "no cycle")
    v = sym(a @ c @ a.T)
    b = la.solve_triangular(la.cholesky(v, lower=True), a, lower=True)
    r = b.T @ b
    # Independent coordinates: differences to the first member of each value.
    _, idx, inv = np.unique(values, return_index=True, return_inverse=True)
    j = np.setdiff1d(np.arange(len(values)), idx)
    _, lab = np.unique(groups, return_inverse=True)
    z = np.eye(lab.max() + 1)[lab]
    e = z[j] - z[idx[inv[j]]]
    rank = int(np.linalg.matrix_rank(e))
    require(len(j) - rank == k and rank == z.shape[1] - ncomp, "independent count")
    # No assumption that cycles sharing a measurement have independent noise.
    px = p @ x
    rhs = la.solve_triangular(la.cholesky(sym(x.T @ px), lower=True), px.T, lower=True)
    direct = p - rhs.T @ rhs
    defect = norm(direct - r) / norm(r)
    white = norm(b @ c @ b.T - np.eye(k))
    corr = v / np.sqrt(np.outer(v.diagonal(), v.diagonal()))
    require(defect < 1e-8 and white < 1e-8, "cycle operator")
    return r, dict(
        values=len(idx),
        rank=k,
        links=rank,
        components=ncomp,
        differences=len(j),
        comparison=defect,
        whitening=white,
        nonzero_rows=int(np.any(a != 0, axis=0).sum()),
        max_correlation=float(np.max(abs(corr - np.eye(k)))),
    )


def all_contrasts(p, c, x, full):
    """Full covariance solution in an orthogonal complement, independent of P quotient."""
    n, k = x.shape
    floor = rank_audit(x, full)
    require(k < n and la.norm(c, np.inf) < 8.17, "contrast units")
    r, charge = protected_operator(p, x)
    # Form A explicitly. Project every column and invert the entire marginal covariance.
    a = la.qr(x / la.norm(x, axis=0), mode="full")[0][:, k:].T.copy()
    miss = float(np.max(abs(a @ full)) / la.norm(full))
    u = la.cholesky(sym(a @ c @ a.T), lower=True)
    b = la.solve_triangular(u, a, lower=True)
    white = norm(b @ c @ b.T - np.eye(n - k))
    err = norm(r - b.T @ b) / norm(r)
    require(max(err, white, miss) < 1e-8, "two representations")
    return (
        r,
        b,
        dict(
            rank=n - k,
            nuisance=k,
            nominal_columns=full.shape[1],
            floor=floor,
            comparison=err,
            whitening=white,
            cancellation=miss,
            charge=charge,
        ),
    )
