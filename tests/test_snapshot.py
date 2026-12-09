"""Snapshot export/verify (nn_corpora.snapshot) and the corpus reader (nn_corpora.read)."""

from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from nn_corpora import read, snapshot, spec

REPO = snapshot.REPO_ROOT

#: Every snapshot pointer the ELM calibrations wrote before this module existed (elm/calibrations/elm_lane*/,
#: ~/nnd-elm-heavy-fix/build/; 2026-10-15 to 2026-12-01), as (commit, paths, content hash, files). Their hashes
#: were made by elm_lane/make_corpus_snapshot.py; this module must reproduce them from the commits unchanged.
EXISTING_POINTERS = [
    ("249a06c61eeef9ef51c88e3ef08f95ca4566513b", ("data/elm",), "8c5b184ab3789689", 85),
    ("2a3156f00c4649fe50eabea51e0e0be541aaec26", ("data/elm",), "0b443f5cfd6c118a", 85),
    ("3747bf03fa51c52dcb3ee07b7b5aeec01da5db76", ("data/elm",), "03ea70aa8ba84c90", 85),
    ("3747bf03fa51c52dcb3ee07b7b5aeec01da5db76", ("data/elm_light",), "570d0b8ef55150c3", 67),
    ("44106204a63f7dd293a86c0095eda03f3f1d213c", ("data/elm",), "e6e3688f55e08f2c", 85),
    ("4ea0aade695aa8cf5df029e85ebeee45044f2cd2", ("data/elm",), "a273ccd2a4125d86", 85),
    ("4ea0aade695aa8cf5df029e85ebeee45044f2cd2", ("data/elm_light",), "ea0bdba5e8dd0eff", 67),
    ("583f6f40fc4022b820fc51b0123568bc50c90542", ("data/elm_light",), "415c36ff9e73f4e8", 67),
    ("594481d0bcd1011e8daca1431e7f7c5fb6c9c274", ("data/elm_light",), "a9ff5fa985eb949c", 67),
    ("6f9ace30e6472cd7ec8f152d4ca9a5f3c879a574", ("data/elm",), "8c5b184ab3789689", 85),
    ("72a191d91006c067db4f8d1a702324f95ae2fe89", ("data/elm",), "d5c4861f8570aded", 85),
    ("756ca021f4a22d1f093eea70c32118dfcce6819d", ("data/elm_light",), "012b6cdf5774fd8b", 67),
    ("981dc5def9a7138ebc51e98a87c4a59bd7320676", ("data/elm_light",), "43d443f070788404", 66),
    ("a24312e071e3e44dca72377e1201b0cd142c1367", ("data/elm",), "6446dd1e14c77d59", 85),
    ("c0209535e756c9afc096fbc2ded93f93f147ab50",
     ("data/elm", "data/test_evaluated/neutron_total", "data/test_evaluated/proton_reaction"), "9f8b183c07a07e84", 80),
    ("c149506203018989c13a40904c84f01711cba9ff", ("data/elm_light",), "5c044ac0793efe8f", 67),
    ("f4fae02a09cb890f3667bf253a2d8ac8ec87753f", ("data/elm_light",), "10bc26a9b0e591f0", 67),
]


def _have_commit(commit: str) -> bool:
    r = subprocess.run(["git", "-C", str(REPO), "cat-file", "-e", f"{commit}^{{commit}}"], capture_output=True)
    return r.returncode == 0


def _sha256sum_listing_hash(root: Path) -> str:
    """The original definition, written out independently: sha256sum lines over sorted pathlib paths."""
    lines = "".join(f"{hashlib.sha256(p.read_bytes()).hexdigest()}  ./{p.relative_to(root)}\n"
                    for p in sorted(q for q in root.rglob("*") if q.is_file()))
    return hashlib.sha256(lines.encode()).hexdigest()[:16]


def test_content_hash_matches_original_definition(tmp_path):
    # names chosen so that string order and path-component order differ ("a-b/x" < "a/x" as strings)
    for rel, text in {"a/x.json": "1", "a-b/x.json": "2", "a_b.json": "3", "z/y/w.json": "4"}.items():
        (tmp_path / rel).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / rel).write_text(text)
    h, n = snapshot.content_hash(tmp_path)
    assert n == 4
    assert h == _sha256sum_listing_hash(tmp_path)


def test_content_hash_detects_change(tmp_path):
    (tmp_path / "a.json").write_text("1")
    h0, _ = snapshot.content_hash(tmp_path)
    (tmp_path / "a.json").write_text("2")
    assert snapshot.content_hash(tmp_path)[0] != h0


@pytest.mark.parametrize("commit,paths,expected,files", EXISTING_POINTERS, ids=[f"{c[:7]}-{p[0][5:]}"
                                                                               for c, p, _, _ in EXISTING_POINTERS])
def test_existing_pointers_reproduce_from_git(commit, paths, expected, files):
    if not _have_commit(commit):
        pytest.skip(f"{commit[:7]} not in this clone (shallow or not fetched)")
    assert snapshot.git_content_hash(commit, list(paths), REPO) == (expected, files)


def test_existing_pointer_files_verify():
    """Opt-in: NND_SNAPSHOT_POINTERS = a colon-separated list of directories holding corpus_*.json pointers with
    their snapshot directories (e.g. the ELM calibrations). Each must verify by directory and from git."""
    dirs = [Path(d) for d in os.environ.get("NND_SNAPSHOT_POINTERS", "").split(":") if d]
    if not dirs:
        pytest.skip("NND_SNAPSHOT_POINTERS not set")
    pointers = sorted(p for d in dirs for p in d.glob("corpus_*.json"))
    assert pointers
    for p in pointers:
        ptr = snapshot.Pointer.read(p)
        if ptr.directory.is_dir():
            assert snapshot.verify(ptr).ok, p
        if _have_commit(ptr.commit):
            assert snapshot.verify(ptr, from_git=True, repo=REPO).ok, p


@pytest.fixture(scope="module")
def exported(tmp_path_factory):
    commit = EXISTING_POINTERS[9][0]  # 6f9ace3, the stage-1 heavy snapshot
    if not _have_commit(commit):
        pytest.skip("6f9ace3 not in this clone")
    dest = tmp_path_factory.mktemp("snap")
    return snapshot.export(commit, ["data/elm"], dest, REPO)


def test_export_writes_pointer_and_read_only_tree(exported):
    assert exported.content_hash == "8c5b184ab3789689" and exported.files == 85
    on_disk = json.loads(exported.path.read_text())
    keys = ["ref", "commit", "repo", "paths", "content_hash", "files"]
    assert list(on_disk) in (keys, keys + ["remote"])  # remote: only when origin is a public https/GitHub URL
    assert on_disk.get("remote", "https://").startswith("https://")
    assert exported.path.name == "corpus_6f9ace3.json"
    assert (exported.directory / "elm" / "neutron_total" / "Pb_208.json").is_file()
    assert not os.access(exported.directory / "elm" / "manifest.json", os.W_OK) or os.geteuid() == 0
    assert snapshot.verify(exported.path).ok
    assert snapshot.verify(exported.path, from_git=True, repo=REPO).ok


def test_export_again_verifies_instead_of_rewriting(exported):
    again = snapshot.export(exported.commit, ["data/elm"], exported.path.parent, REPO)
    assert again.content_hash == exported.content_hash


def test_verify_reports_tampering(tmp_path):
    commit = EXISTING_POINTERS[9][0]
    if not _have_commit(commit):
        pytest.skip("6f9ace3 not in this clone")
    p = snapshot.export(commit, ["data/elm"], tmp_path, REPO, read_only=False)
    f = p.directory / "elm" / "manifest.json"
    f.write_text(f.read_text() + " ")
    assert not snapshot.verify(p.path).ok


def test_export_requires_a_ref_and_data_paths(tmp_path):
    with pytest.raises(ValueError):
        snapshot.resolve_commit("", REPO)
    with pytest.raises(ValueError, match="not a commit"):
        snapshot.resolve_commit("no-such-branch-xyz", REPO)
    with pytest.raises(ValueError):
        snapshot.git_content_hash("HEAD", ["src"], REPO)
    with pytest.raises(ValueError, match="overlapping"):
        snapshot.git_content_hash("HEAD", ["data/elm", "data/elm/neutron_total"], REPO)
    with pytest.raises(ValueError, match="overlapping"):
        snapshot.git_content_hash("HEAD", ["data/elm", "data/elm"], REPO)
    with pytest.raises(ValueError, match="not a git repository"):
        snapshot.git_content_hash("HEAD", ["data/elm"], tmp_path)


def test_pointer_round_trip_keeps_old_format(tmp_path):
    old = {"ref": "main", "commit": "c" * 40, "repo": "/x", "paths": ["data/elm"], "content_hash": "0" * 16,
           "files": 1}
    (tmp_path / "corpus_ccccccc.json").write_text(json.dumps(old, indent=1) + "\n")
    p = snapshot.Pointer.read(tmp_path / "corpus_ccccccc.json")
    assert p.remote is None and json.loads(p.to_json()) == old
    p.remote = "https://github.com/beykyle/nucleon-nucleus-data"
    assert json.loads(p.to_json())["remote"] == p.remote


def test_export_is_atomic_on_failure(tmp_path, monkeypatch):
    commit = EXISTING_POINTERS[9][0]
    if not _have_commit(commit):
        pytest.skip("6f9ace3 not in this clone")

    def boom(root):
        raise RuntimeError("interrupted")

    monkeypatch.setattr(snapshot, "content_hash", boom)
    with pytest.raises(RuntimeError, match="interrupted"):
        snapshot.export(commit, ["data/elm"], tmp_path, REPO)
    assert list(tmp_path.iterdir()) == []


def test_read_and_snapshot_need_no_curation_dependencies():
    """nn_corpora.read / snapshot import with exfor_tools, x4i3, pandas and matplotlib unavailable (the core
    install: numpy and periodictable only)."""
    code = ("import sys\n"
            "for m in ('exfor_tools', 'x4i3', 'pandas', 'matplotlib'): sys.modules[m] = None\n"
            "from nn_corpora import read, snapshot\n"
            "print(read.parse_target('Ca-48'))\n")
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True,
                         env={**os.environ, "PYTHONPATH": str(REPO / "src")})
    assert out.returncode == 0, out.stderr
    assert out.stdout.strip() == "(48, 20)"


def test_cli_verify(exported, capsys):
    assert snapshot.main(["verify", str(exported.path)]) == 0
    assert "OK (directory)" in capsys.readouterr().out


# ---------------------------------------------------------------------------
# reader
# ---------------------------------------------------------------------------


def test_parse_target():
    assert read.parse_target("Ca-48") == (48, 20)
    assert read.parse_target("Pb_208") == (208, 82)
    assert read.parse_target("Fe-0") == (0, 26)
    assert read.parse_target("C-12") == (12, 6)


def test_reader_round_trips_the_records():
    path = spec.DATA_DIR / "elm" / "proton_reaction" / "Ca_48.json"
    raw = json.loads(path.read_text())
    got = read.load(spec.DATA_DIR, "elm", "proton_reaction", targets=[(48, 20)])
    assert len(got) == len(raw)
    for m, r in zip(got, raw):
        assert m.subentry == r["EXFORAccessionNumber"] and m.entry == r["EXFORAccessionNumber"][:5]
        assert m.target == (48, 20) and m.projectile == "proton" and m.is_integral
        np.testing.assert_array_equal(m.y, r["data"]["y"])
        np.testing.assert_array_equal(m.y_err, r["data"]["y_err"])
        assert m.norm_err == r["data"]["systematic_normalization_error"]


def test_reader_passes_unknown_fields_through():
    payload = {"type": "CS", "EXFORAccessionNumber": "X0000002", "source": "", "x_units": "MeV", "y_units": "b",
               "target": "Sn-0", "projectile": "neutron", "notes": [],
               "data": {"x": [1.0, 2.0], "y": [5.0, 5.1], "y_err": [0.1, 0.1], "y_err_stat": [0.05, None],
                        "region": ["unresolved", "smooth"], "bin_width": 0.01},
               "norm_group": "13569/Sn", "composition": {"kind": "natural"}}
    m = read.Measurement.from_payload(payload, corpus="elm", sector="neutron_total")
    assert m.target == (0, 50) and m.norm_err is None
    np.testing.assert_array_equal(m.get("y_err_stat"), [0.05, np.nan])
    assert m.get("region") == ["unresolved", "smooth"] and m.get("bin_width") == 0.01
    assert m.get("norm_group") == "13569/Sn" and m.get("composition") == {"kind": "natural"}


def test_reader_projectile_filter_and_extras():
    nn = read.load(spec.DATA_DIR, "elm", "elastic_diff_xs_direct", targets=[(208, 82)], projectile="neutron")
    pp = read.load(spec.DATA_DIR, "elm", "elastic_diff_xs_direct", targets=[(208, 82)], projectile="proton")
    assert nn and pp and all(m.projectile == "neutron" for m in nn) and all(m.projectile == "proton" for m in pp)
    m = nn[0]
    assert m.energy is not None and not m.is_integral
    assert m.get("ce_fraction_model").shape == m.y.shape
    assert 0 < m.get("compound_uncertainty") < 1


def test_snapshot_open_verifies(exported):
    snap = read.Snapshot.open(exported.path)
    assert "elm" in snap.corpora() and "neutron_total" in snap.sectors("elm")
    nt = snap.load("elm", "neutron_total")
    assert {m.target for m in nt} >= {(208, 82), (40, 20)}


def test_unknown_sector_is_an_error():
    with pytest.raises(FileNotFoundError):
        read.load(spec.DATA_DIR, "elm", "no_such_sector")
