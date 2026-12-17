"""Four original files only. Parse two redshifts, local equality and the two noise laws."""

from common import regular, require, sha
from reference import bao
from readers import HD, NPZ
from equality import project

folder = None


def prepare(path):
    global folder
    require(path.is_dir(), "supply an input directory")
    for k in bao.FILES.values():
        file = path / k
        require(file.is_file() and not file.is_symlink(), "expected acoustic file")
    bao.load(path)
    folder = path


def acoustic_file():
    f = folder / bao.FILES["cov"]
    require(
        f.is_file() and not f.is_symlink() and f.stat().st_size < 8192,
        "acoustic covariance",
    )
    b = f.read_bytes()
    require(sha(b) == bao.PINS["cov"], "acoustic bytes")
    return b


def load():
    require(folder is not None, "supply the four original files")
    return project(regular(folder / HD, 1 << 20), regular(folder / NPZ, 34 << 20))
