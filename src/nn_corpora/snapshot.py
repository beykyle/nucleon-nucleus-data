"""Frozen, content-hashed snapshots of corpus data, for calibrations to pin their inputs.

A snapshot is the ``data/`` tree of this repository at one commit, or part of it (``data/elm``), exported with
``git archive`` into a read-only directory ``corpus_<sha7>/`` and described by a pointer file ``corpus_<sha7>.json``
beside it::

    {"ref": "origin/main", "commit": "<40 hex>", "repo": "<path>", "paths": ["data/elm"],
     "content_hash": "<16 hex>", "files": 85, "remote": "https://github.com/beykyle/nucleon-nucleus-data"}

``repo`` is the local clone the snapshot was made from (informational); ``remote`` (optional, newer pointers) is the
public URL to clone to re-derive the hash anywhere. Neither is part of the hash.

The leading ``data/`` is stripped, so ``corpus_<sha7>/elm/neutron_total/Ca_40.json`` is
``data/elm/neutron_total/Ca_40.json`` at that commit, and :func:`nn_corpora.read.load` reads a snapshot exactly as it
reads ``data/``.

**Content hash.** Defined on the ``git archive`` output of the commit (so ``.gitattributes`` ``export-ignore`` /
``export-subst`` on these paths would change it; this repository sets neither): sha256 of the ``sha256sum``-style listing of every file, ``"<sha256>  ./<relative path>\\n"``,
in path order (path components compared in turn, as ``pathlib`` orders paths), first 16 hex digits. This is the
definition the ELM calibrations (``make_corpus_snapshot.py``) and the sm3 campaign used, so every existing pointer
verifies unchanged (tests/test_snapshot.py).

Export reads the repository's object store only (``git archive`` of a commit): the working tree, and whatever branch
it has checked out, are never read. The ref must be given explicitly.

Command line::

    nnd-snapshot export --ref origin/main --path data/elm --dest DIR      # -> DIR/corpus_<sha7>{,.json}
    nnd-snapshot verify DIR/corpus_<sha7>.json                            # hash the directory beside the pointer
    nnd-snapshot verify DIR/corpus_<sha7>.json --from-git [--repo PATH]   # re-derive the hash from the commit

``--from-git`` needs a clone that contains the commit: ``--repo``, else the pointer's ``repo`` if it exists here, else
the checkout this module is installed from. Outside a checkout, clone the pointer's ``remote`` and pass ``--repo``.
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
from dataclasses import asdict, dataclass, field
from pathlib import Path, PurePosixPath



def _find_checkout(start: Path) -> Path | None:
    """The git work tree containing ``start`` (a ``.git`` directory or worktree file), or None (e.g. an installed
    wheel)."""
    for d in (start, *start.parents):
        if (d / ".git").exists():
            return d
    return None


#: the checkout this module lives in, if any (the default repository for export and --from-git); None when the
#: package is installed outside a git checkout, in which case a repository must be given
def _own_checkout() -> Path | None:
    root = Path(__file__).resolve().parents[2]  # <root>/src/nn_corpora/snapshot.py
    # only a source checkout of this repository counts, not some other repository an installed copy sits in
    return root if (root / ".git").exists() and (root / "data").is_dir() and (root / "spec").is_dir() else None


REPO_ROOT: Path | None = _own_checkout()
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
    #: public URL of the repository (optional; not hashed): where to clone to verify from git
    remote: str | None = None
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
                   content_hash=d["content_hash"], files=int(d.get("files", -1)), remote=d.get("remote"),
                   path=path)

    def to_json(self) -> str:
        d = asdict(self)
        d.pop("path")
        if d["remote"] is None:  # the format of the pointers written before the field existed
            d.pop("remote")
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


def _repo(repo: str | os.PathLike | None) -> Path:
    """The repository to read: ``repo``, else this checkout; an error if neither is a git work tree."""
    path = Path(repo) if repo is not None else REPO_ROOT
    if path is None:
        raise ValueError("not running from a git checkout of nucleon_nucleus_data: pass repo= (a clone containing "
                         "the commit; the pointer's 'remote' says where to clone from)")
    if _find_checkout(path.resolve()) is None:
        raise ValueError(f"{path}: not a git repository")
    return path


def remote_url(repo: str | os.PathLike | None = None) -> str | None:
    """The public https URL of the repository's ``origin`` (an ssh GitHub URL is rewritten), or None."""
    try:
        url = _git(_repo(repo), "remote", "get-url", "origin")
    except (subprocess.CalledProcessError, ValueError):
        return None
    if url.startswith("git@github.com:"):
        url = "https://github.com/" + url.split(":", 1)[1]
    return url.removesuffix(".git") if url.startswith("https://") else None


def resolve_commit(ref: str, repo: str | os.PathLike | None = None) -> str:
    """The full commit a ref names (branch, tag, remote branch or commit)."""
    if not ref:
        raise ValueError("a ref is required (a branch, tag or commit); the working tree is never exported")
    repo = _repo(repo)
    try:
        return _git(repo, "rev-parse", "--verify", "--quiet", f"{ref}^{{commit}}")
    except subprocess.CalledProcessError:
        raise ValueError(f"{ref!r} is not a commit, branch or tag in {repo} (fetch it first?)") from None


def _check_paths(paths: list[str]) -> list[str]:
    """Paths under data/, no '..', no duplicates and none inside another (each file must be exported once)."""
    norm = []
    for p in paths:
        parts = PurePosixPath(p).parts
        if not parts or parts[0] != DATA_PREFIX or ".." in parts or PurePosixPath(p).is_absolute():
            raise ValueError(f"{p!r}: snapshot paths must lie under {DATA_PREFIX}/")
        norm.append(PurePosixPath(*parts))
    for i, a in enumerate(norm):
        for b in norm[i + 1:]:
            if a == b or a in b.parents or b in a.parents:
                raise ValueError(f"overlapping snapshot paths: {a} and {b}")
    return [str(p) for p in norm]


def _archive_members(repo: Path, commit: str, paths: list[str]):
    """Yield (relative path without the leading data/, bytes) for every file of ``paths`` at ``commit``."""
    paths = _check_paths(list(paths))
    try:
        tar = _git(repo, "archive", "--format=tar", commit, *paths, binary=True)
    except subprocess.CalledProcessError as exc:
        raise ValueError(f"git archive {commit} {' '.join(paths)} failed in {repo}: "
                         f"{exc.stderr.decode(errors='replace').strip()}") from None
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


def git_content_hash(commit: str, paths: list[str], repo: str | os.PathLike | None = None) -> tuple[str, int]:
    """(content hash, file count) of ``paths`` at ``commit``, computed from the object store without extracting."""
    listing = [(rel, hashlib.sha256(data).hexdigest()) for rel, data in _archive_members(_repo(repo), commit, paths)]
    if not listing:
        raise ValueError(f"no files under {paths} at {commit}")
    return _digest(listing)


# ---------------------------------------------------------------------------
# export and verify
# ---------------------------------------------------------------------------


def export(ref: str, paths: list[str] | tuple[str, ...] = ("data/elm",), dest: str | os.PathLike = ".",
           repo: str | os.PathLike | None = None, read_only: bool = True) -> Pointer:
    """Export ``paths`` at ``ref`` to ``dest/corpus_<sha7>/`` and write ``dest/corpus_<sha7>.json``.

    Atomic: the tree is written to a temporary directory beside the destination and renamed into place, then the
    pointer is written (also via rename), so an interrupted export leaves no partial snapshot. If the snapshot
    already exists it is verified instead (its hash must equal the pointer's), and its pointer returned.
    """
    repo, dest, paths = _repo(repo).resolve(), Path(dest), _check_paths(list(paths))
    commit = resolve_commit(ref, repo)
    out = dest / f"corpus_{commit[:7]}"
    pointer_path = out.with_suffix(".json")
    if out.exists() or pointer_path.exists():
        if not (out.is_dir() and pointer_path.is_file()):
            raise RuntimeError(f"{out}: incomplete snapshot (directory or pointer missing); remove it and re-export")
        pointer = Pointer.read(pointer_path)
        result = verify(pointer)
        if not result.ok:
            raise RuntimeError(f"{out} exists but does not verify: {result.message}")
        if pointer.commit != commit or sorted(pointer.paths) != sorted(paths):
            raise RuntimeError(f"{out} exists for commit {pointer.commit} paths {pointer.paths}, "
                               f"not {commit} {paths}")
        return pointer
    dest.mkdir(parents=True, exist_ok=True)
    tmp = Path(tempfile.mkdtemp(prefix=f".{out.name}.", dir=dest))
    try:
        for rel, data in _archive_members(repo, commit, paths):
            target = tmp.joinpath(*rel.parts)
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(data)
        h, n = content_hash(tmp)
        if read_only:
            for p in sorted(tmp.rglob("*"), reverse=True):
                os.chmod(p, 0o550 if p.is_dir() else 0o440)
            os.chmod(tmp, 0o550)
        os.rename(tmp, out)
    except BaseException:
        for p in [tmp, *tmp.rglob("*")] if tmp.exists() else []:
            os.chmod(p, 0o750 if p.is_dir() else 0o640)
        shutil.rmtree(tmp, ignore_errors=True)
        raise
    pointer = Pointer(ref=ref, commit=commit, repo=str(repo), paths=paths, content_hash=h, files=n,
                      remote=remote_url(repo), path=pointer_path)
    tmp_ptr = pointer_path.with_name(f".{pointer_path.name}.tmp")
    tmp_ptr.write_text(pointer.to_json())
    os.replace(tmp_ptr, pointer_path)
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
    re-derived from the pointer's commit and paths in ``repo`` (default: the pointer's ``repo`` if it is a git
    repository here, else the checkout this module lives in; outside a checkout, clone ``pointer.remote`` and pass
    it), which checks that the pointer names a reproducible commit.
    """
    if not isinstance(pointer, Pointer):
        pointer = Pointer.read(pointer)
    if from_git:
        if repo is None and pointer.repo and _find_checkout(Path(pointer.repo)) is not None:
            repo = pointer.repo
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
    ex.add_argument("--repo", type=Path, help="repository to export from (default: this checkout)")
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
