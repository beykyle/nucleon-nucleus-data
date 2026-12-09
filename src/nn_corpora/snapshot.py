"""Frozen, content-hashed snapshots of corpus data, for calibrations to pin their inputs.

A snapshot is the ``data/`` tree of this repository at one commit, or part of it (``data/elm``), exported with
``git archive`` into a read-only directory ``corpus_<sha7>/`` and described by a pointer file ``corpus_<sha7>.json``
beside it::

    {"ref": "origin/main", "commit": "<40 hex>", "repo": "<path>", "paths": ["data/elm"],
     "content_hash": "<16 hex>", "files": 85}

The leading ``data/`` is stripped, so ``corpus_<sha7>/elm/neutron_total/Ca_40.json`` is
``data/elm/neutron_total/Ca_40.json`` at that commit, and :func:`nn_corpora.read.load` reads a snapshot exactly as it
reads ``data/``.

**Content hash.** sha256 of the ``sha256sum``-style listing of every file, ``"<sha256>  ./<relative path>\\n"``,
in path order (path components compared in turn, as ``pathlib`` orders paths), first 16 hex digits. This is the
definition the ELM calibrations (``make_corpus_snapshot.py``) and the sm3 campaign used, so every existing pointer
verifies unchanged (tests/test_snapshot.py).

Export reads the repository's object store only (``git archive`` of a commit): the working tree, and whatever branch
it has checked out, are never read. The ref must be given explicitly.

Command line::

    nnd-snapshot export --ref origin/main --path data/elm --dest DIR      # -> DIR/corpus_<sha7>{,.json}
    nnd-snapshot verify DIR/corpus_<sha7>.json                            # hash the directory beside the pointer
    nnd-snapshot verify DIR/corpus_<sha7>.json --from-git [--repo PATH]   # re-derive the hash from the commit
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
import os
import subprocess
import sys
import tarfile
from dataclasses import asdict, dataclass, field
from pathlib import Path, PurePosixPath

#: this repository (the default for export and --from-git verification)
REPO_ROOT = Path(__file__).resolve().parents[2]
#: the leading directory every exported path must lie in; stripped in the snapshot
DATA_PREFIX = "data"
#: hex digits of the sha256 kept as the content hash
HASH_DIGITS = 16


@dataclass
class Pointer:
    """The pointer file of a snapshot (``corpus_<sha7>.json``). Field order is the file's key order."""

    ref: str
    commit: str
    repo: str
    paths: list[str]
    content_hash: str
    files: int
    #: where the pointer was read from (not written)
    path: Path | None = field(default=None, compare=False, repr=False)

    @classmethod
    def read(cls, path: str | os.PathLike) -> "Pointer":
        path = Path(path)
        d = json.loads(path.read_text())
        missing = {"commit", "paths", "content_hash"} - set(d)
        if missing:
            raise ValueError(f"{path}: not a snapshot pointer (missing {sorted(missing)})")
        return cls(ref=d.get("ref", ""), commit=d["commit"], repo=d.get("repo", ""), paths=list(d["paths"]),
                   content_hash=d["content_hash"], files=int(d.get("files", -1)), path=path)

    def to_json(self) -> str:
        d = asdict(self)
        d.pop("path")
        return json.dumps(d, indent=1) + "\n"

    @property
    def directory(self) -> Path:
        """The snapshot directory beside the pointer: ``corpus_<sha7>.json`` -> ``corpus_<sha7>/``."""
        if self.path is None:
            raise ValueError("pointer has no file path")
        return self.path.with_suffix("")


# ---------------------------------------------------------------------------
# hashing
# ---------------------------------------------------------------------------


def _digest(listing: list[tuple[PurePosixPath, str]]) -> tuple[str, int]:
    """(content hash, file count) of [(relative path, file sha256)]."""
    lines = [f"{sha}  ./{rel}\n" for rel, sha in sorted(listing, key=lambda t: t[0])]
    return hashlib.sha256("".join(lines).encode()).hexdigest()[:HASH_DIGITS], len(lines)


def content_hash(root: str | os.PathLike) -> tuple[str, int]:
    """(content hash, file count) of a directory tree (symbolic links followed, as in the original definition)."""
    root = Path(root)
    if not root.is_dir():
        raise FileNotFoundError(f"{root}: no such directory")
    listing = [(PurePosixPath(p.relative_to(root).as_posix()), hashlib.sha256(p.read_bytes()).hexdigest())
               for p in root.rglob("*") if p.is_file()]
    return _digest(listing)


def _git(repo: Path, *args: str, binary: bool = False):
    out = subprocess.run(["git", "-C", str(repo), *args], check=True, capture_output=True)
    return out.stdout if binary else out.stdout.decode().strip()


def resolve_commit(ref: str, repo: str | os.PathLike = REPO_ROOT) -> str:
    """The full commit a ref names (branch, tag, remote branch or commit)."""
    if not ref:
        raise ValueError("a ref is required (a branch, tag or commit); the working tree is never exported")
    return _git(Path(repo), "rev-parse", "--verify", "--quiet", f"{ref}^{{commit}}")


def _archive_members(repo: Path, commit: str, paths: list[str]):
    """Yield (relative path without the leading data/, bytes) for every file of ``paths`` at ``commit``."""
    for p in paths:
        parts = PurePosixPath(p).parts
        if not parts or parts[0] != DATA_PREFIX or ".." in parts:
            raise ValueError(f"{p!r}: snapshot paths must lie under {DATA_PREFIX}/")
    tar = _git(repo, "archive", "--format=tar", commit, *paths, binary=True)
    with tarfile.open(fileobj=io.BytesIO(tar)) as tf:
        for m in tf.getmembers():
            name = PurePosixPath(m.name)
            if name.is_absolute() or ".." in name.parts or name.parts[0] != DATA_PREFIX:
                raise ValueError(f"unsafe archive member {m.name}")
            if m.isdir() or m.type == tarfile.XGLTYPE or m.name == "pax_global_header":
                continue
            if not m.isfile():
                raise ValueError(f"unexpected archive member {m.name} (type {m.type!r})")
            yield PurePosixPath(*name.parts[1:]), tf.extractfile(m).read()


def git_content_hash(commit: str, paths: list[str], repo: str | os.PathLike = REPO_ROOT) -> tuple[str, int]:
    """(content hash, file count) of ``paths`` at ``commit``, computed from the object store without extracting."""
    listing = [(rel, hashlib.sha256(data).hexdigest()) for rel, data in _archive_members(Path(repo), commit, paths)]
    if not listing:
        raise ValueError(f"no files under {paths} at {commit}")
    return _digest(listing)


# ---------------------------------------------------------------------------
# export and verify
# ---------------------------------------------------------------------------


def export(ref: str, paths: list[str] | tuple[str, ...] = ("data/elm",), dest: str | os.PathLike = ".",
           repo: str | os.PathLike = REPO_ROOT, read_only: bool = True) -> Pointer:
    """Export ``paths`` at ``ref`` to ``dest/corpus_<sha7>/`` and write ``dest/corpus_<sha7>.json``.

    If that snapshot already exists it is verified instead (its hash must equal the pointer's), and its pointer
    returned; nothing is rewritten.
    """
    repo, dest, paths = Path(repo).resolve(), Path(dest), list(paths)
    commit = resolve_commit(ref, repo)
    out = dest / f"corpus_{commit[:7]}"
    pointer_path = out.with_suffix(".json")
    if out.exists() or pointer_path.exists():
        pointer = Pointer.read(pointer_path)
        result = verify(pointer)
        if not result.ok:
            raise RuntimeError(f"{out} exists but does not verify: {result.message}")
        if pointer.commit != commit or sorted(pointer.paths) != sorted(paths):
            raise RuntimeError(f"{out} exists for commit {pointer.commit} paths {pointer.paths}, "
                               f"not {commit} {paths}")
        return pointer
    dest.mkdir(parents=True, exist_ok=True)
    out.mkdir()
    for rel, data in _archive_members(repo, commit, paths):
        target = out.joinpath(*rel.parts)
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)
    h, n = content_hash(out)
    pointer = Pointer(ref=ref, commit=commit, repo=str(repo), paths=paths, content_hash=h, files=n,
                      path=pointer_path)
    pointer_path.write_text(pointer.to_json())
    if read_only:
        for p in sorted(out.rglob("*"), reverse=True):
            os.chmod(p, 0o550 if p.is_dir() else 0o440)
        os.chmod(out, 0o550)
    return pointer


@dataclass
class Verification:
    pointer: Pointer
    #: "directory" (hash of the snapshot directory) or "git" (hash re-derived from the commit)
    method: str
    content_hash: str
    files: int

    @property
    def ok(self) -> bool:
        files_ok = self.pointer.files < 0 or self.files == self.pointer.files
        return self.content_hash == self.pointer.content_hash and files_ok

    @property
    def message(self) -> str:
        state = "OK" if self.ok else "MISMATCH"
        return (f"{state} ({self.method}): {self.content_hash} / {self.files} files; pointer "
                f"{self.pointer.content_hash} / {self.pointer.files} files")


def verify(pointer: Pointer | str | os.PathLike, *, directory: str | os.PathLike | None = None,
           from_git: bool = False, repo: str | os.PathLike | None = None) -> Verification:
    """Check a snapshot against its pointer.

    By default the directory beside the pointer (or ``directory``) is hashed. With ``from_git`` the hash is instead
    re-derived from the pointer's commit and paths in ``repo`` (default: the pointer's ``repo`` if it exists, else
    this repository), which checks that the pointer names a reproducible commit.
    """
    if not isinstance(pointer, Pointer):
        pointer = Pointer.read(pointer)
    if from_git:
        if repo is None:
            repo = pointer.repo if pointer.repo and Path(pointer.repo).is_dir() else REPO_ROOT
        h, n = git_content_hash(pointer.commit, pointer.paths, repo)
        return Verification(pointer, "git", h, n)
    h, n = content_hash(directory if directory is not None else pointer.directory)
    return Verification(pointer, "directory", h, n)


# ---------------------------------------------------------------------------
# command line
# ---------------------------------------------------------------------------


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="nnd-snapshot", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    ex = sub.add_parser("export", help="export data paths at a ref to DEST/corpus_<sha7>/ plus its pointer")
    ex.add_argument("--ref", required=True, help="branch, tag or commit (required: the working tree is never read)")
    ex.add_argument("--path", action="append", dest="paths",
                    help="data path to include, repeatable (default data/elm)")
    ex.add_argument("--dest", type=Path, required=True, help="directory to write corpus_<sha7>/ and its .json into")
    ex.add_argument("--repo", type=Path, default=REPO_ROOT)
    ex.add_argument("--writable", action="store_true", help="do not make the snapshot read-only")
    ve = sub.add_parser("verify", help="verify snapshot pointers")
    ve.add_argument("pointers", nargs="+", type=Path)
    ve.add_argument("--directory", type=Path, help="snapshot directory (default: beside the pointer)")
    ve.add_argument("--from-git", action="store_true", help="re-derive the hash from the pointer's commit")
    ve.add_argument("--repo", type=Path, help="repository for --from-git (default: the pointer's, else this one)")
    a = ap.parse_args(argv)
    if a.cmd == "export":
        p = export(a.ref, a.paths or ["data/elm"], a.dest, a.repo, read_only=not a.writable)
        print(f"{p.directory}: {p.files} files from {p.ref} = {p.commit}, content hash {p.content_hash}")
        return 0
    bad = 0
    for path in a.pointers:
        try:
            r = verify(path, directory=a.directory, from_git=a.from_git, repo=a.repo)
            print(f"{path}: {r.message}")
            bad += not r.ok
        except Exception as exc:  # noqa: BLE001 - reported per pointer
            print(f"{path}: ERROR {type(exc).__name__}: {exc}")
            bad += 1
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
