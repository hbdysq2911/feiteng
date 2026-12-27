"""Verify or materialize one UDF source snapshot. Uses only Python's standard library."""
import argparse
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def safe_path(root, name):
    leaf = Path(name)
    if leaf.drive or leaf.root or '..' in leaf.parts or ':' in name:
        raise ValueError(f"Invalid relative name {name!r}")
    resolved = (root / leaf).resolve()
    if root not in resolved.parents:
        raise ValueError(f"Path escapes source tree {name!r}")
    return resolved


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read(entry):
    source = safe_path(ROOT, entry["path"])
    data = source.read_bytes()
    if sha(data) != entry["sha256"]:
        raise ValueError(f"SHA-256 mismatch in {source}")
    return data


def main():
    versions = json.loads((ROOT / "versions.json").read_text(encoding="utf8"))
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("version", choices=sorted(versions), nargs="?")
    cli.add_argument("output", type=Path, nargs="?")
    args = cli.parse_args()
    if bool(args.output) != bool(args.version):
        cli.error("Supply both version and new output directory, or neither to check all")
    if not args.output:
        for version, row in versions.items():
            for entry in row["files"].values():
                read(entry)
            print(f"{version}: {len(row['files'])} files OK")
        return
    data = {name: read(e) for name, e in versions[args.version]["files"].items()}
    target = args.output.resolve()
    target.mkdir(parents=True, exist_ok=False)
    for name, content in data.items():
        path = safe_path(target, name)
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as stream:
            stream.write(content)
        if sha(path.read_bytes()) != sha(content):
            raise IOError(f"Export failed for {name}")
    print(f"Verified and exported {len(data)} files into {target}")


if __name__ == "__main__":
    main()
