"""Snapshot export/verify (nn_corpora.snapshot) and the corpus reader (nn_corpora.read)."""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys

import numpy as np
import pytest

from nn_corpora import read, snapshot, spec

RECORDS = ["elm/proton_reaction/Ca_48.json", "elm/neutron_total/Pb_208.json"]


def _git(repo, *args):
    subprocess.run(["git", "-C", str(repo), "-c", "user.name=t", "-c", "user.email=t@t", *args], check=True,
                   capture_output=True)


@pytest.fixture
def repo(tmp_path):
    """A small git repository holding two real corpus files under data/ and one file outside it."""
    r = tmp_path / "repo"
    for rel in RECORDS:
        (r / "data" / rel).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(spec.DATA_DIR / rel, r / "data" / rel)
    (r / "README").parent.mkdir(parents=True, exist_ok=True)
    (r / "README").write_text("not data\n")
    _git(r, "init", "-q")
    _git(r, "add", ".")
    _git(r, "commit", "-q", "-m", "init")
    return r


def _writable(root):
    for p in [root, *root.rglob("*")]:
        p.chmod(0o755)


def test_export_writes_read_only_tree_and_manifest(repo, tmp_path):
    out = tmp_path / "snap"
    m = snapshot.export("HEAD", ["data/elm"], out=out, repo=repo)
    head = subprocess.run(["git", "-C", str(repo), "rev-parse", "HEAD"], capture_output=True, text=True).stdout
    assert m["nnd_commit"] == head.strip() and m["paths"] == ["data/elm"]
    assert sorted(m["files"]) == sorted(RECORDS)
    assert m == json.loads((out / snapshot.MANIFEST).read_text())
    assert (out / RECORDS[0]).read_bytes() == (spec.DATA_DIR / RECORDS[0]).read_bytes()
    assert not (out / "README").exists()
    assert os.geteuid() == 0 or not os.access(out / RECORDS[0], os.W_OK)
    assert os.geteuid() == 0 or not os.access(out / "elm", os.W_OK)
    assert snapshot.verify(out) == []
    with pytest.raises(FileExistsError):
        snapshot.export("HEAD", ["data/elm"], out=out, repo=repo)


def test_content_hash_definition(repo, tmp_path):
    m = snapshot.export("HEAD", ["data/elm"], out=tmp_path / "snap", repo=repo)
    lines = "".join(f"{m['files'][p]}  {p}\n" for p in sorted(m["files"]))
    assert m["content_hash"] == hashlib.sha256(lines.encode()).hexdigest()
    assert m["files"][RECORDS[0]] == hashlib.sha256((spec.DATA_DIR / RECORDS[0]).read_bytes()).hexdigest()


def test_export_reads_the_commit_and_refuses_dirty_head(repo, tmp_path):
    first = subprocess.run(["git", "-C", str(repo), "rev-parse", "HEAD"], capture_output=True, text=True).stdout
    (repo / "data" / RECORDS[0]).write_text("[]")
    with pytest.raises(RuntimeError, match="uncommitted"):
        snapshot.export("HEAD", ["data/elm"], out=tmp_path / "a", repo=repo)
    assert not (tmp_path / "a").exists()
    # explicitly allowed, or an explicit commit: the committed content, never the working tree
    for name, ref, kw in [("b", "HEAD", {"allow_dirty": True}), ("c", first.strip(), {})]:
        snapshot.export(ref, ["data/elm"], out=tmp_path / name, repo=repo, **kw)
        assert (tmp_path / name / RECORDS[0]).read_bytes() == (spec.DATA_DIR / RECORDS[0]).read_bytes()
    # changes outside the exported paths do not count
    (repo / "data" / RECORDS[0]).write_bytes((spec.DATA_DIR / RECORDS[0]).read_bytes())
    (repo / "README").write_text("edited\n")
    snapshot.export("HEAD", ["data/elm"], out=tmp_path / "d", repo=repo)


def test_export_rejects_bad_input(repo, tmp_path):
    with pytest.raises(ValueError, match="under data/"):
        snapshot.export("HEAD", ["README"], out=tmp_path / "a", repo=repo)
    with pytest.raises(ValueError, match="under data/"):
        snapshot.export("HEAD", ["data/../README"], out=tmp_path / "a", repo=repo)
    with pytest.raises(ValueError):
        snapshot.export("no-such-branch", ["data/elm"], out=tmp_path / "a", repo=repo)
    with pytest.raises(ValueError):
        snapshot.export("HEAD", ["data/nothing_here"], out=tmp_path / "a", repo=repo)
    assert list(tmp_path.glob("a*")) == list(tmp_path.glob(".a*")) == []
    with pytest.raises(TypeError):
        snapshot.export("HEAD", ["data/elm"], repo=repo)  # out is a required keyword: no default directory
    with pytest.raises(TypeError):
        snapshot.export("HEAD", ["data/elm"], tmp_path / "a", repo=repo)  # and not positional


def test_export_is_atomic_on_failure(repo, tmp_path, monkeypatch):
    def boom(root):
        raise RuntimeError("interrupted")

    monkeypatch.setattr(snapshot, "hash_files", boom)
    with pytest.raises(RuntimeError, match="interrupted"):
        snapshot.export("HEAD", ["data/elm"], out=tmp_path / "out" / "snap", repo=repo)
    assert list((tmp_path / "out").iterdir()) == []


@pytest.mark.parametrize("tamper", ["change", "remove", "add", "manifest"])
def test_verify_detects_tampering(repo, tmp_path, tamper):
    out = tmp_path / "snap"
    snapshot.export("HEAD", ["data/elm"], out=out, repo=repo)
    _writable(out)
    f = out / RECORDS[0]
    if tamper == "change":
        f.write_text(f.read_text() + " ")
    elif tamper == "remove":
        f.unlink()
    elif tamper == "add":
        (out / "elm" / "proton_reaction" / "Ca_40.json").write_text("[]")
    else:  # edit a file hash in the manifest so it matches the tampered file, but not the content hash
        f.write_text("[]")
        m = json.loads((out / snapshot.MANIFEST).read_text())
        m["files"][RECORDS[0]] = snapshot._sha256(b"[]")
        (out / snapshot.MANIFEST).write_text(json.dumps(m))
    problems = snapshot.verify(out)
    assert len(problems) == 1, problems
    assert problems[0].split()[0] == {"change": "changed", "remove": "missing", "add": "unexpected",
                                      "manifest": "manifest"}[tamper]
    with pytest.raises(ValueError, match="does not verify"):
        read.Snapshot.open(out)
    assert read.Snapshot.open(out, verify=False).root == out
    assert snapshot.main(["verify", str(out)]) == 1


def test_cli(repo, tmp_path, capsys):
    out = tmp_path / "snap"
    assert snapshot.main(["export", "--repo", str(repo), "--path", "data/elm/neutron_total", "--out", str(out)]) == 0
    assert sorted(json.loads((out / snapshot.MANIFEST).read_text())["files"]) == [RECORDS[1]]
    assert snapshot.main(["verify", str(out)]) == 0
    assert "OK" in capsys.readouterr().out
    assert snapshot.main(["verify", str(tmp_path / "missing")]) == 1


def test_snapshot_open_and_load(repo, tmp_path):
    out = tmp_path / "snap"
    m = snapshot.export("HEAD", ["data/elm"], out=out, repo=repo)
    snap = read.Snapshot.open(out)
    assert snap.content_hash == m["content_hash"] and snap.nnd_commit == m["nnd_commit"]
    assert snap.corpora() == ["elm"] and snap.sectors("elm") == ["neutron_total", "proton_reaction"]
    got = snap.load("elm", "proton_reaction", targets=[(48, 20)])
    want = read.load(spec.DATA_DIR, "elm", "proton_reaction", targets=[(48, 20)])
    assert got and [g.subentry for g in got] == [w.subentry for w in want]
    np.testing.assert_array_equal(got[0].y, want[0].y)


def test_read_and_snapshot_need_no_curation_dependencies():
    """nn_corpora.read / snapshot import with exfor_tools, x4i3, pandas and matplotlib unavailable (the core
    install: numpy and periodictable only)."""
    code = ("import sys\n"
            "for m in ('exfor_tools', 'x4i3', 'pandas', 'matplotlib'): sys.modules[m] = None\n"
            "from nn_corpora import read, snapshot\n"
            "print(read.parse_target('Ca-48'))\n")
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True,
                         env={**os.environ, "PYTHONPATH": str(spec.REPO_ROOT / "src")})
    assert out.returncode == 0, out.stderr
    assert out.stdout.strip() == "(48, 20)"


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
    assert m.target == (0, 50) and m.norm_err is None and m.norm_err_or(0.05) == 0.05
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


def test_unknown_sector_is_an_error():
    with pytest.raises(FileNotFoundError):
        read.load(spec.DATA_DIR, "elm", "no_such_sector")


def test_norm_err_or_and_per_point_length_rule():
    payload = {"type": "CS", "EXFORAccessionNumber": "X0000003", "source": "", "x_units": "MeV", "y_units": "b",
               "target": "Ca-40", "projectile": "neutron", "notes": [],
               "data": {"x": [1.0, 2.0, 3.0], "y": [1.0, 1.0, 1.0], "y_err": [0.1, 0.1, 0.1],
                        "systematic_normalization_error": 0.03, "per_point": [1, 2, 3], "short": [1, 2]}}
    m = read.Measurement.from_payload(payload, corpus="elm", sector="neutron_total")
    assert m.norm_err == m.norm_err_or(0.05) == 0.03
    # a numeric list of len(x) is taken as per-point (float array); any other length is passed through as stored
    assert isinstance(m.get("per_point"), np.ndarray) and m.get("short") == [1, 2]
