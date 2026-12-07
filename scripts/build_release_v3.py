#!/usr/bin/env python3
"""Build the v3.0 release bundles of the T-duality manuscript: one for Zenodo, one for the Hugging Face copy.

Run from the repository root, on a clean checkout of the commit you want to publish:

    python3 scripts/build_release_v3.py [OUT_DIR]

OUT_DIR defaults to /mnt/disks/disk-socrateai-local-1/dualscale_release_v3.0 (large files stay off the root disk).
Nothing is uploaded. The script only copies committed files, makes a source snapshot with `git archive`, and writes a
SHA-256 manifest for each bundle. It refuses to run on a dirty working tree, so that the snapshot matches the commit.

Outputs:
  OUT_DIR/zenodo/                 files to upload as the new Zenodo version (plus MANIFEST_SHA256.txt)
  OUT_DIR/zenodo/metadata.json    the metadata to type into the Zenodo form (from release/v3.0/zenodo_metadata.json)
  OUT_DIR/hf/                     the new content of the Hugging Face repo (README.md = release/v3.0/HF_README.md)
"""
import hashlib
import json
import os
import shutil
import subprocess
import sys

PAPER = os.path.join("papers", "T-dulaity alone")
FIGS = ["figure_cosmo_simulations.png", "figure_frontier_numerics.pdf", "figure_tda_mapper_seed0.pdf"]
REL = os.path.join("release", "v3.0")


def sh(*cmd, **kw):
    return subprocess.run(cmd, check=True, capture_output=True, text=True, **kw).stdout.strip()


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def copy(src, dst_dir, name=None):
    os.makedirs(dst_dir, exist_ok=True)
    dst = os.path.join(dst_dir, name or os.path.basename(src))
    shutil.copy2(src, dst)
    return dst


def manifest(root, commit):
    lines = []
    for dirpath, _, files in os.walk(root):
        for f in sorted(files):
            p = os.path.join(dirpath, f)
            rel = os.path.relpath(p, root)
            if rel == "MANIFEST_SHA256.txt":
                continue
            lines.append(f"{sha256(p)}  {rel}")
    lines.sort(key=lambda s: s.split("  ", 1)[1])
    with open(os.path.join(root, "MANIFEST_SHA256.txt"), "w") as fh:
        fh.write(f"# source commit {commit}\n" + "\n".join(lines) + "\n")
    return len(lines)


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else "/mnt/disks/disk-socrateai-local-1/dualscale_release_v3.0"
    if sh("git", "status", "--porcelain", "--untracked-files=no"):
        sys.exit("refusing to build: the working tree has uncommitted changes to tracked files")
    commit = sh("git", "rev-parse", "HEAD")
    short = commit[:7]
    if os.path.exists(out):
        shutil.rmtree(out)
    z, h = os.path.join(out, "zenodo"), os.path.join(out, "hf")

    common = [
        (os.path.join(PAPER, "T_duality_Alone.pdf"), ""),
        (os.path.join(PAPER, "T_duality_Alone.tex"), ""),
        (os.path.join(REL, "CORRECTION_NOTICE.md"), ""),
        ("DATA_ERRATA.md", ""),
        ("LICENSE", ""),
    ] + [(os.path.join(PAPER, "figures", f), "figures") for f in FIGS]
    for dst in (z, h):
        for src, sub in common:
            copy(src, os.path.join(dst, sub))
        # the pre-registered Mapper re-run, as a tarball of the committed directory
        tar = os.path.join(dst, "tda_mapper_rerun_v1.tar.gz")
        with open(tar, "wb") as fh:
            fh.write(subprocess.run(["git", "archive", "--format=tar.gz", f"--prefix=tda_mapper_rerun_v1/",
                                     f"HEAD:experiments/tda_mapper_rerun_v1"], check=True, capture_output=True).stdout)

    # Zenodo only: full source snapshot of the commit, bundle README, metadata
    snap = os.path.join(z, f"source_snapshot_{short}.tar.gz")
    with open(snap, "wb") as fh:
        fh.write(subprocess.run(["git", "archive", "--format=tar.gz", f"--prefix=DualScaleSimulator-{short}/", "HEAD"],
                                check=True, capture_output=True).stdout)
    copy(os.path.join(REL, "BUNDLE_README.md"), z, "README.md")
    meta = json.load(open(os.path.join(REL, "zenodo_metadata.json")))
    meta["notes"] = meta.get("notes", "").replace("{COMMIT}", commit)
    with open(os.path.join(z, "metadata.json"), "w") as fh:
        json.dump(meta, fh, indent=2, ensure_ascii=False)

    # Hugging Face: the model card
    copy(os.path.join(REL, "HF_README.md"), h, "README.md")

    nz, nh = manifest(z, commit), manifest(h, commit)
    print(f"commit {commit}")
    print(f"zenodo: {nz} files in {z}")
    print(f"hf:     {nh} files in {h}")


if __name__ == "__main__":
    main()
