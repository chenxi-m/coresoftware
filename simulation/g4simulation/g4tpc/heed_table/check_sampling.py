"""Validate the optional real-payload output of test_TpcHeedTable against the loaded distribution."""

import csv
import hashlib
import json
import math
from pathlib import Path
import struct
import sys

import numpy as np


def by_site(values, end):
    cumulative = np.cumsum(values, dtype=np.float64)
    return np.diff(np.r_[0., cumulative][np.r_[0, end]])


def check(directory):
    manifest = json.loads((directory / "manifest.json").read_text())
    path = directory / "tpc_heed_v1.bin"
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            digest.update(chunk)
    if digest.hexdigest() != manifest["sha256"][path.name]:
        raise ValueError("Payload SHA-256 mismatch")
    with (directory / "sample.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != len(manifest["beta_gamma"]) * len(manifest["absolute_eta_B"]):
        raise ValueError("Sample does not cover every grid node")
    writer = csv.writer(sys.stdout)
    writer.writerow(["beta_gamma", "eta_B", "quantity", "sample_cm", "table_cm", "sampling_se_cm", "pull"])
    largest = 0.
    with path.open("rb") as stream:
        stream.seek(64)
        for row in rows:
            bg, eta, length, ns, ne = struct.unpack("<3d2I", stream.read(32))
            if not math.isclose(bg, float(row["beta_gamma"]), rel_tol=1.e-6) or eta != float(row["eta_B"]):
                raise ValueError("Mismatched sample node")
            sites = np.fromfile(stream, dtype=[("e", "<f8"), ("start", "<u4"), ("end", "<u4")], count=ns)
            offsets = np.fromfile(stream, dtype="<f4", count=ne * 4).reshape(ne, 4)
            normal, projected = offsets[:, 1:3].T.astype(float)
            core = normal**2 + projected**2 <= .01
            # Four additive sums. Use the whole site as one random draw.
            moments = {
                "sites": np.ones(ns),
                "electrons": (sites["end"] - sites["start"]).astype(float),
                "core": by_site(core, sites["end"]),
                "normal2_um2": by_site(core * (1.e4 * normal)**2, sites["end"]),
            }
            for key, values in moments.items():
                if key == "normal2_um2":
                    sample = float(row["core_cm"]) * float(row["normal_rms_um"])**2
                else:
                    sample = float(row[key + "_cm"])
                expected = values.sum() / length
                # Compound Poisson variance per unit length is rate times E[site value squared].
                se = np.sqrt((values**2).sum() / (length * float(row["cm"])))
                pull = (sample - expected) / se
                if not np.isfinite(pull):
                    raise ValueError("Invalid pull")
                writer.writerow([bg, eta, key, sample, expected, se, pull])
                largest = max(largest, abs(pull))
    print(f"Maximum absolute pull {largest:.3f}", file=sys.stderr)
    if largest > 6.:
        raise ValueError("Inspect sampling discrepancies")


if __name__ == "__main__":
    check(Path(sys.argv[1]))
