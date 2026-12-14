"""scripts/decision_views.py: the generated views list the records kept with status excluded and those in a window
band, by reason, and count the records of each status and in a band."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture()
def views(tmp_path, monkeypatch):
    spec = importlib.util.spec_from_file_location("decision_views", ROOT / "scripts" / "decision_views.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    monkeypatch.setattr(mod, "DATA", tmp_path)

    def rec(sub, status=None, reasons=(), band=None):
        r = {"EXFORAccessionNumber": sub, "target": "C-12", "energy": 3.0,
             "data": {"x": [10.0, 20.0], "y": [1.0, 2.0], "y_err": [0.1, 0.2]},
             "chain": [{"op": "read", "args": {"subentry": sub}}]}
        if status:
            r["curation"] = {"status": status, "reasons": list(reasons)}
        if band:
            r.setdefault("curation", {"status": "use", "reasons": []})["window_band"] = band
        return r

    d = tmp_path / "x" / "elastic_diff_xs"
    d.mkdir(parents=True)
    (d / "C_12.json").write_text(json.dumps([
        rec("10000002"), rec("10000003", "use"),
        rec("10000004", "excluded", ["inside the 2.0-4.5 MeV resonance band"]),
        rec("10000005", band={"window": "ang", "range_MeV": [8.0, 10.24], "reason": "between the window edges",
                              "evidence": "resonance structure fades"})]))
    (tmp_path / "x" / "excluded.json").write_text(json.dumps(
        {"corpus": "x", "sectors": {"elastic_diff_xs": {"read": 4, "written": 4, "excluded_count": 0,
                                                        "excluded": []}}}))
    return mod


def test_kept_excluded_and_window_band_records_are_listed_by_reason(views):
    text = views.write_decisions("x", 40)
    assert "## kept, status excluded: 1 records" in text
    assert "> inside the 2.0-4.5 MeV resonance band" in text
    assert "## kept, in a window band: 1 records" in text and "> between the window edges" in text
    assert "status check" not in text
    assert "10000004" in text and "10000005" in text and "10000002" not in text


def test_coverage_counts_records_by_status(views):
    text = views.write_coverage("x")
    assert "records (use / excluded) | in a window band |" in text
    assert "| 3 / 1 | 1 |" in text
