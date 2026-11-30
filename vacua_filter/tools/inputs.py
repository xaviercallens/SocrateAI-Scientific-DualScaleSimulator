"""VF-J0.1 -- verify the judge's five inputs against vacua_filter/data/MANIFEST.json.

    python3 vacua_filter/tools/inputs.py            verify; exit 0 only if every hash matches
    python3 vacua_filter/tools/inputs.py --fetch    fetch the git-ignored covariance first, if absent

Fail-closed: a missing file is a failure, not a skip.
"""
import hashlib
import json
import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
MANIFEST = ROOT / "vacua_filter" / "data" / "MANIFEST.json"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def verify(root=ROOT, manifest=MANIFEST, override=None):
    """Return (ok, rows). `override` maps a manifest path to another file (used by the control)."""
    rows = []
    for item in json.loads(pathlib.Path(manifest).read_text())["inputs"]:
        p = pathlib.Path((override or {}).get(item["path"], root / item["path"]))
        if not p.exists():
            rows.append({"path": item["path"], "status": "MISSING"})
            continue
        got = sha256(p)
        rows.append({"path": item["path"], "status": "OK" if got == item["sha256"] else "MISMATCH", "sha256": got})
    return all(r["status"] == "OK" for r in rows), rows


def fetch(root=ROOT, manifest=MANIFEST):
    for item in json.loads(pathlib.Path(manifest).read_text())["inputs"]:
        p = root / item["path"]
        if "url" in item and not p.exists():
            subprocess.run(["curl", "-sSL", "--fail", "-o", str(p), item["url"]], check=True)


if __name__ == "__main__":
    if "--fetch" in sys.argv:
        fetch()
    ok, rows = verify()
    for r in rows:
        print(r["status"].ljust(9), r["path"])
    print("INPUTS:", "OK" if ok else "FAIL")
    sys.exit(0 if ok else 1)
