"""Check the offline HEED scan before publishing its versioned calibration."""
import csv
import hashlib
import json
import sys
from pathlib import Path


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


src = Path(__file__).resolve().parent
out = Path(sys.argv[1])
with (out / "nodes.csv").open() as stream:
    nodes = list(csv.DictReader(stream))
grid = sorted({float(x["beta_gamma"]) for x in nodes})
angles = sorted({float(x["eta_B"]) for x in nodes})
cells = [(float(x["beta_gamma"]), float(x["eta_B"])) for x in nodes]
if (len(grid) != 10 or angles != [0, 0.6, 1.2] or
        cells != [(b, a) for b in grid for a in angles]):
    raise RuntimeError("unexpected HEED grid")
if "warning" in (out / "generate.log").read_text().lower():
    raise RuntimeError("inspect HEED warnings")
if any(float(x["max_helix_error_um"]) >= 10 or
       min(int(x["sites"]), int(x["electrons"])) <= 0 for x in nodes):
    raise RuntimeError("invalid training data")
counts = {key: sum(int(x[key]) for x in nodes) for key in
          ["tracks", "sites", "electrons", "sites_10_50keV", "sites_ge50keV"]}
payload = out / "tpc_heed_v1.bin.partial"
expected = 8 + 7 * 8 + 32 * len(nodes) + 16 * (counts["sites"] + counts["electrons"]) + 8
if payload.stat().st_size != expected:
    raise RuntimeError("incomplete payload")
result = {
    "version": 1,
    "training": "ana.581 Garfield++ TrackHeed, negative pions, direct cascades before electron drift",
    "gas_percent": {"Ar": 75, "CF4": 20, "iC4H10": 5},
    "temperature_K": 293.15,
    "pressure_Torr": 760,
    "field_T": [0, 0, 1.4],
    "transfer_exclusive_eV": 50000,
    "beta_gamma": grid,
    "absolute_eta_B": angles,
    "counts": counts,
    "bytes": expected,
    "source": {name: digest(src / name) for name in
               ["generate.cc", "Format.h", "build.sh", "manifest.py"]},
    "sha256": {name: digest(out / name) for name in ["nodes.csv", "generate.log"]},
}
result["sha256"]["tpc_heed_v1.bin"] = digest(payload)
payload.rename(out / "tpc_heed_v1.bin")
with (out / "manifest.json").open("x") as f:
    json.dump(result, f, indent=2)
    f.write("\n")
print(json.dumps(result, indent=2))
