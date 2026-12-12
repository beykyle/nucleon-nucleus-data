"""Read-only, content-hashed snapshots of corpus data, for calibrations to pin their inputs.

A snapshot is a directory holding ``data/`` paths of this repository at one commit, with the leading ``data/``
stripped (so ``read.load`` reads it exactly as it reads ``data/``), plus a manifest ``snapshot.json``::

    {"nnd_commit": "<40 hex>", "paths": ["data/elm"], "created": "<UTC ISO time>",
     "content_hash": "<64 hex>", "files": {"elm/neutron_total/Ca_40.json": "<sha256>", ...}}

``content_hash`` is the sha256 of the lines ``"<file sha256>  <relative path>\\n"`` over every file except the
manifest, sorted by relative path. ``verify`` recomputes both from the directory alone.

    nnd-snapshot export --path data/elm --out DIR [--ref REF] [--allow-dirty]
    nnd-snapshot verify DIR [DIR ...]
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
import os
import shutil
import subprocess
import sys
import tarfile
import tempfile
from datetime import datetime, timezone
from pathlib import Path, PurePosixPath

MANIFEST = "snapshot.json"
#: the checkout this module lives in (the default repository to export from)
REPO_ROOT = Path(__file__).resolve().parents[2]


def _sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def content_hash(files: dict[str, str]) -> str:
    """The content hash of ``{relative path: file sha256}``."""
    return _sha256("".join(f"{files[p]}  {p}\n" for p in sorted(files)).encode())


def hash_files(root: str | os.PathLike) -> dict[str, str]:
    """``{relative path: sha256}`` of every file under ``root`` except the manifest."""
    root = Path(root)
    return {p.relative_to(root).as_posix(): _sha256(p.read_bytes())
            for p in root.rglob("*") if p.is_file() and p != root / MANIFEST}


def _git(repo: Path, *args: str) -> bytes:
    try:
        return subprocess.run(["git", "-C", str(repo), *args], check=True, capture_output=True).stdout
    except subprocess.CalledProcessError as exc:
        raise ValueError(f"git {' '.join(args)}: {exc.stderr.decode(errors='replace').strip()}") from None


def export(ref: str = "HEAD", paths=("data/elm",), *, out: str | os.PathLike,
           repo: str | os.PathLike = REPO_ROOT, allow_dirty: bool = False) -> dict:
    """Write ``paths`` at ``ref`` into the new directory ``out`` (read-only, with its manifest); return the manifest.

    The files come from the commit (``git archive``), never the working tree. Exporting ``HEAD`` while those paths
    have uncommitted changes is refused unless ``allow_dirty``, since the snapshot would not hold what the working
    tree shows. Atomic: written to a temporary directory beside ``out``, then renamed into place. ``out`` is a
    required keyword (no default directory), so a snapshot is never written somewhere the caller did not name.
    """
    repo, out, paths = Path(repo), Path(out), [PurePosixPath(p).as_posix() for p in paths]
    if not paths or any(PurePosixPath(p).parts[0] != "data" or ".." in PurePosixPath(p).parts for p in paths):
        raise ValueError(f"snapshot paths must lie under data/: {paths}")
    if out.exists():
        raise FileExistsError(f"{out} exists")
    commit = _git(repo, "rev-parse", "--verify", f"{ref}^{{commit}}").decode().strip()
    if ref == "HEAD" and not allow_dirty and _git(repo, "status", "--porcelain", "--", *paths).strip():
        raise RuntimeError(f"uncommitted changes under {paths}: commit them, or pass allow_dirty")
    tar = tarfile.open(fileobj=io.BytesIO(_git(repo, "archive", "--format=tar", commit, "--", *paths)))
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(tempfile.mkdtemp(prefix=f".{out.name}.", dir=out.parent))
    try:
        for m in tar.getmembers():
            if m.isfile():
                target = tmp.joinpath(*PurePosixPath(m.name).parts[1:])  # strip data/
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(tar.extractfile(m).read())
        files = hash_files(tmp)
        if not files:
            raise ValueError(f"no files under {paths} at {commit}")
        manifest = {"nnd_commit": commit, "paths": paths,
                    "created": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                    "content_hash": content_hash(files), "files": files}
        (tmp / MANIFEST).write_text(json.dumps(manifest, indent=1) + "\n")
        for p in [*tmp.rglob("*"), tmp]:
            p.chmod(0o555 if p.is_dir() else 0o444)
        os.rename(tmp, out)
    except BaseException:
        for p in [tmp, *tmp.rglob("*")]:
            p.chmod(0o755)
        shutil.rmtree(tmp)
        raise
    return manifest


def verify(directory: str | os.PathLike) -> list[str]:
    """What fails when a snapshot directory is re-hashed against its manifest; an empty list if nothing does."""
    directory = Path(directory)
    manifest = json.loads((directory / MANIFEST).read_text())
    want, have = manifest["files"], hash_files(directory)
    problems = [f"missing {p}" for p in sorted(want.keys() - have.keys())]
    problems += [f"unexpected {p}" for p in sorted(have.keys() - want.keys())]
    problems += [f"changed {p}" for p in sorted(want.keys() & have.keys()) if want[p] != have[p]]
    if content_hash(want) != manifest["content_hash"]:
        problems.append("manifest content_hash does not match its file list")
    return problems


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="nnd-snapshot", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    ex = sub.add_parser("export", help="export data paths at a commit into a new read-only directory")
    ex.add_argument("--ref", default="HEAD", help="commit, branch or tag (default HEAD)")
    ex.add_argument("--path", action="append", dest="paths", help="data path, repeatable (default data/elm)")
    ex.add_argument("--out", type=Path, required=True, help="snapshot directory to create")
    ex.add_argument("--repo", type=Path, default=REPO_ROOT, help="repository (default: this checkout)")
    ex.add_argument("--allow-dirty", action="store_true", help="export HEAD despite uncommitted changes")
    ve = sub.add_parser("verify", help="re-hash snapshot directories against their manifests")
    ve.add_argument("dirs", nargs="+", type=Path)
    a = ap.parse_args(argv)
    if a.cmd == "export":
        m = export(a.ref, a.paths or ["data/elm"], out=a.out, repo=a.repo, allow_dirty=a.allow_dirty)
        print(f"{a.out}: {len(m['files'])} files at {m['nnd_commit']}, content hash {m['content_hash']}")
        return 0
    bad = 0
    for d in a.dirs:
        try:
            problems = verify(d)
        except (OSError, ValueError, KeyError) as exc:
            problems = [f"unreadable manifest: {exc!r}"]
        print(f"{d}: " + ("OK" if not problems else "MISMATCH\n  " + "\n  ".join(problems)))
        bad += bool(problems)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
