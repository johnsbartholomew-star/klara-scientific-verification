"""Check a release tree, or recreate a deterministic ZIP from that tree."""

import argparse
import hashlib
from pathlib import Path, PurePosixPath
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

ROOT = Path(__file__).resolve().parents[1]
NAME = "Klara-Scientific-Verification-Suite-0.1.1"


def members():
    names = set()
    listing = (ROOT / "SHA256SUMS").read_text(encoding="ascii")
    for line in listing.splitlines():
        expected, name = line.split("  ", 1)
        path = PurePosixPath(name)
        if (path.is_absolute() or ".." in path.parts or not path.parts
                or path.as_posix() != name or "\\" in name or ":" in name or name in names):
            raise SystemExit("Invalid member name")
        src = ROOT / path
        if not src.resolve().is_relative_to(ROOT) or src.is_symlink() or not src.is_file():
            raise SystemExit("Unavailable file: " + name)
        if hashlib.sha256(src.read_bytes()).hexdigest() != expected:
            raise SystemExit("Mismatch: " + name)
        names.add(name)
    if not {"LICENSE", "README.md", "index.html", "tools/bundle.py"} <= names or "SHA256SUMS" in names:
        raise SystemExit("Incomplete manifest")
    return sorted(names | {"SHA256SUMS"})


def bundle(names, destination):
    with ZipFile(destination, "x") as archive:
        for name in names:
            entry = ZipInfo(NAME + "/" + name, date_time=(2026, 12, 31, 0, 0, 0))
            entry.create_system = 3
            entry.external_attr = 0o100644 << 16
            archive.writestr(entry, (ROOT / name).read_bytes(), ZIP_DEFLATED, compresslevel=9)


def compare(names, source):
    with ZipFile(source) as archive:
        if archive.namelist() != [NAME + "/" + name for name in names]:
            raise SystemExit("Unexpected archive inventory")
        for name, item in zip(names, archive.infolist()):
            expected = (ROOT / name).read_bytes()
            if item.file_size != len(expected) or archive.read(item) != expected:
                raise SystemExit("Archive mismatch: " + name)
    print("Archive matched", len(names), "members")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--create", type=Path, help="New output ZIP. Never overwrites.")
    mode.add_argument("--compare", type=Path, help="Compare an existing ZIP against this tree.")
    args = parser.parse_args()
    files = members()
    print("Verified", len(files)-1, "listed files")
    if args.create:
        bundle(files, args.create)
    if args.create or args.compare:
        compare(files, args.create or args.compare)
