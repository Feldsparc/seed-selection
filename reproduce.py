"""Check the pinned files, then reproduce the study in a fresh temporary directory."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parent
PAPER = 'seed-selection'
TEX_INPUTS = ('plot', 'neutral')
EPOCH = "1798405679"


def verify(work):
    manifest = ROOT / "manifest.json"
    if manifest.is_symlink():
        raise ValueError("Unsafe manifest path")
    data = json.loads(manifest.read_bytes())
    if data["paper"] != PAPER or data["version"] != "v1.0.0":
        raise ValueError("Wrong study or edition")
    expected = data["files"]
    observed = set()
    for path in (ROOT / "replication").rglob("*"):
        if path.is_symlink():
            raise ValueError("Unexpected link in the scientific files")
        if not path.is_dir():
            observed.add(path.relative_to(ROOT).as_posix())
    if observed != {k for k in expected if k.startswith("replication/")}:
        raise ValueError("The replication tree contains extra or missing files. Use a fresh checkout.")
    for name, pin in expected.items():
        path = ROOT / name
        if (not path.is_relative_to(ROOT) or path.relative_to(ROOT).as_posix() != name
                or ".." in path.parts or path.resolve() != path or not path.is_file()):
            raise ValueError("Missing or unsafe file " + name)
        raw = path.read_bytes()
        if {"sha256": sha256(raw).hexdigest(), "bytes": len(raw)} != pin:
            raise ValueError("Checksum mismatch for " + name)
        if work and (name in observed or name == "checks.py"):
            dst = work / name
            dst.parent.mkdir(parents=True, exist_ok=True)
            with dst.open("xb") as stream:
                stream.write(raw)
    print("Verified all", len(expected), "file hashes.", flush=True)


def typeset(work):
    compiler = shutil.which("tectonic")
    if not compiler:
        raise SystemExit("Use Tectonic 0.17.0 with a populated cache to rebuild the paper.")
    source = work / "replication" / "paper"
    target = work / "typeset"
    shutil.copytree(source, target, ignore=shutil.ignore_patterns("*.pdf"))
    env = dict(os.environ, SOURCE_DATE_EPOCH=EPOCH, TZ="UTC")
    for stem in TEX_INPUTS:
        subprocess.run([compiler, "-C", "--untrusted", stem + ".tex"], cwd=target, env=env, check=True)
        name = stem + ".pdf"
        if (target / name).read_bytes() != (source / name).read_bytes():
            raise SystemExit(name + " differs from the included PDF. Check the Tectonic version and cache.")
        print("Rebuilt", name, "byte for byte.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true", help="verify the SHA-256 manifest only")
    mode.add_argument("--quick", action="store_true", help="run only the independent checks after verification")
    mode.add_argument("--paper", action="store_true", help="rebuild and compare PDFs using cached Tectonic")

    args = parser.parse_args()
    if not __debug__ or sys.version_info < (3, 9):
        parser.error("Use Python 3.9 or later with assertions enabled.")
    if args.check:
        verify(None)
        return

    with TemporaryDirectory() as tmp:
        work = Path(tmp).resolve()
        verify(work)
        if args.paper:
            typeset(work)
            return
        folder = work / "replication"

        def run(name, *extra):
            subprocess.run([sys.executable, "-IBSu", name, *extra], cwd=folder, check=True)

        run("../checks.py")
        if args.quick:
            print("Independent checks passed.")
            return
        if not shutil.which("c++"):
            raise SystemExit("The full replay needs a C++17 compiler available as c++. Try --quick for Python-only checks.")
        print("Compiling the simulation drivers and running all designs. This can take several minutes.", flush=True)
        run("replay.py")
    print("PASS. Offline replication and manuscript checks agree.")


if __name__ == "__main__":
    main()
