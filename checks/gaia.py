"""Bounded, anonymous input reader for the DR4 examples.

Only fetch() needs the network. It is called solely by the command-line
option --fetch in replay.py or strips.py. Nothing here sends a local file.
"""

import base64
import math
from pathlib import Path
import struct
from urllib.parse import urlencode
import urllib.request
from xml.etree import ElementTree as ET

# Primary and neighbouring all_source_astrometry rows. Gaia DR4 only.
PAIRS = {
    "0834": ("5259294798082907904", "5259294798075949952"),
    "0996": ("5281198478449037312", "5281198478449037184"),
}
COLS = (
    "source_id",
    "ra",
    "dec",
    "ref_epoch",
    "pmra",
    "pmdec",
    "parallax",
    "raw_g_mean_mag",
    "source_ids_sharing_transits",
)
BASE = "https://gea.esac.esa.int/"
LIMIT = 8 * 1024**2
FORMATS = {
    "long": "q",
    "short": "h",
    "int": "i",
    "double": "d",
    "float": "f",
    "boolean": "B",
    "unsignedByte": "B",
}


def require(valid, reason):
    if not valid:
        raise ValueError(reason)


def urls():
    for label, (source, other) in PAIRS.items():
        query = f"SELECT {','.join(COLS)} FROM gaiadr4.all_source_astrometry WHERE source_id IN ({source},{other})"
        yield (
            f"positions-{label}.xml",
            BASE
            + "tap-server/tap/sync?"
            + urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable_plain", QUERY=query)),
        )
        for name, product in [
            (f"{label}-al", "ASTROMETRY"),
            (f"{label}-g", "PHOTOMETRY"),
            (f"image-{label}", "IMAGE"),
        ]:
            yield (
                name + ".xml",
                (
                    BASE + f"data-server/data?RETRIEVAL_TYPE=EPOCH_{product}"
                    f"&ID={source}&RELEASE=Gaia+DR4&FORMAT=VOTABLE"
                ),
            )


class NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, *args):
        return None


def fetch(directory, extra=()):
    """Bound each new file. Never replace an input."""
    directory = Path(directory)
    directory.mkdir(mode=0o700, parents=True, exist_ok=True)
    opener = urllib.request.build_opener(NoRedirect())
    for name, url in [*urls(), *extra]:
        dest = directory / name
        if dest.exists():
            print("Using existing", name)
            continue
        print("Fetching", name, flush=True)
        with opener.open(url, timeout=55 if "tap-server" in url else 180) as reply:
            data = reply.read(LIMIT + 1)
            require(reply.status == 200 and 0 < len(data) <= LIMIT, "Incomplete or oversized response")
        parse(data, "tap-server" in url)
        with dest.open("xb") as handle:
            handle.write(data)


def parse(data, tap):
    require(
        len(data) <= LIMIT and b"<!DOCTYPE" not in data.upper() and b"<!ENTITY" not in data.upper(),
        "Expected a small VOTable",
    )
    root = ET.fromstring(data)
    states = [x.get("value") for x in root.iterfind(".//{*}INFO") if x.get("name") == "QUERY_STATUS"]
    require(
        root.tag.split("}")[-1] == "VOTABLE" and (not tap or states) and all(s == "OK" for s in states),
        "Query failed or overflowed",
    )
    (table,) = root.findall(".//{*}TABLE")
    return root, table


def read(path, tap=False):
    require(path.is_file() and not path.is_symlink() and path.stat().st_size <= LIMIT, "Bad input file")
    return parse(path.read_bytes(), tap)


def companion(directory, key):
    _, t = read(directory / f"positions-{key}.xml", True)
    fields = [f.get("name") for f in t.findall("{*}FIELD")]
    require(len(fields) == len(set(fields)) and set(COLS).issubset(fields), "Missing position field")
    chosen = {}
    for row in t.find("{*}DATA/{*}TABLEDATA"):
        d = dict(zip(fields, (v.text or "" for v in row), strict=True))
        k = d["source_id"]
        if k in PAIRS[key]:
            require(k not in chosen and float(d["ref_epoch"]) == 2017.5, "Duplicate or wrong epoch")
            chosen[k] = d
    first, second = PAIRS[key]
    a, b = chosen[first], chosen[second]
    require(
        second in a["source_ids_sharing_transits"].split()
        and first in b["source_ids_sharing_transits"].split(),
        "Sharing links changed",
    )

    def delta(k):
        return float(b[k]) - float(a[k])

    east = delta("ra") * math.cos(math.radians(float(a["dec"]))) * 3.6e6
    north = delta("dec") * 3.6e6
    return [east, north, delta("parallax"), delta("pmra"), delta("pmdec")], 10 ** (
        -0.4 * delta("raw_g_mean_mag")
    )


def epochs(path, key, product):
    return read_product(path, PAIRS[key][0], product)


def read_product(path, source, product, *, version=None, keys_only=False):
    """Small BINARY2 parser for the scalar and array types in these products."""
    root, t = read(path)
    identifiers = {"release": "Gaia DR4", "source_id": source}
    if version is not None:
        identifiers["solution_id"] = version
    for k, v in identifiers.items():
        require(
            [p.get("value") for p in root.iterfind(".//{*}PARAM") if p.get("name") == k] == [v],
            "Source, solution or release mismatch",
        )
    fields = t.findall("{*}FIELD")
    meta = {f.get("name"): f for f in fields}
    require(len(meta) == len(fields) and meta["transit_id"].get("datatype") == "long", "ID type")
    units = {
        "al": {
            "obs_time_tcb": "ns",
            "obs_time_bary_corr": "ns",
            "scan_pos_angle": "deg",
            "centroid_pos_al": "mas",
            "centroid_pos_error_al": "mas",
        },
        "g": {"g_obs_time": "d", "g_mag": "mag"},
        "image": {
            "sm_samples": "electron", "af19_samples": "electron",
            "sample_pos_al": "mas", "sample_pos_ac": "mas",
            "sample_size_al": "mas", "sample_size_ac": "mas",
            "shear_term_al": "mas", "shear_term_ac": "mas",
            "scan_pos_angle": "deg", "al_win_coord": "0.9828e-3s", "res_ref_time": "50ns",
        },
    }[product]
    require(all(meta[x].get("unit", "").strip("'") == u for x, u in units.items()), "Unexpected units")
    if product == "al":
        require(meta["obs_time_tcb"].get("datatype") == "long", "Lossy observation times")
    if product in ("al", "image"):
        for name in ("ra0", "dec0"):
            values = [float(p.get("value")) for p in root.iterfind(".//{*}PARAM") if p.get("name") == name]
            require(len(values) == 1 and math.isfinite(values[0]), "Invalid tangent point")
    stream = t.find("{*}DATA/{*}BINARY2/{*}STREAM")
    require(stream.get("encoding") == "base64" and not stream.get("href"), "Expected embedded BINARY2")
    blob = base64.b64decode("".join(stream.text.split()), validate=True)
    offset = 0

    def take(fmt):
        nonlocal offset
        decoder = struct.Struct(">" + fmt)
        value = decoder.unpack_from(blob, offset)
        offset += decoder.size
        return value

    result = {}
    while offset < len(blob):
        mask = take(f"{(len(fields) + 7) // 8}B")
        row = {}
        for i, (name, field) in enumerate(meta.items()):
            array, kind = field.get("arraysize"), field.get("datatype")
            n = take("i")[0] if array == "*" else int(array or 1)
            require(0 <= n <= 256, "Unexpected field length")
            if keys_only and name not in ("transit_id", "source_id", "solution_id"):
                offset += struct.calcsize(">" + str(n) + FORMATS[kind])
                require(offset <= len(blob), "Truncated field")
                continue
            values = take(str(n) + FORMATS[kind])
            if mask[i // 8] & (128 >> (i % 8)):
                row[name] = None
                continue
            if kind == "boolean":
                values = tuple(
                    {
                        84: True,
                        116: True,
                        49: True,
                        70: False,
                        102: False,
                        48: False,
                        63: None,
                        32: None,
                        0: None,
                    }[v]
                    for v in values
                )
            row[name] = values if array else values[0]
        tid = row["transit_id"]
        require(
            isinstance(tid, int)
            and tid > 0
            and tid not in result
            and str(row.get("source_id", source)) == source
            and (version is None or str(row.get("solution_id", version)) == version),
            "Unexpected or repeated transit",
        )
        result[tid] = row
    require(result and len(result) == int(t.get("nrows", len(result))), "Wrong row count")
    return result
