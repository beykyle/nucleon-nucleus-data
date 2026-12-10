"""nn_corpora.split on mock records (D-2)."""
import numpy as np

from nn_corpora import split


def rec(sub, x, group=None, use=True, energy=None):
    r = {"EXFORAccessionNumber": sub, "data": {"x": x}, "selection": {"default_use": use}}
    if group:
        r["norm_group"] = group
    if energy is not None:
        r["energy"] = energy
    return r


def test_whole_groups_fixed_holdout_and_exclusions(monkeypatch):
    monkeypatch.setattr(split, "DRAW", "sequential")  # the v2 cumulative fill: hold-out share within [f, max_f]
    recs = [("neutron_total", "elm", (208, 82), rec(f"X{k:04d}002", [1.0 + 0.5 * i for i in range(10)])) for k in range(10)]
    recs.append(("neutron_total", "elm", (208, 82), rec("X0000003", [7.0, 8.0])))  # same entry X0000 as X0000002
    recs.append(("neutron_total", "elm", (208, 82), rec("Y0001002", [6.0], use=False)))
    recs.append(("proton_reaction_inverse", "elm", (20, 6), rec("E2174002", [40.0], use="holdout_only")))
    m = split.assign(recs, fraction=0.2, anchors=set())
    g = m["groups"]
    assert set(g["X0000"]["records"]) == {"elm/neutron_total/X0000002", "elm/neutron_total/X0000003"}  # one entry
    assert "elm/neutron_total/Y0001002" in m["excluded"]
    assert g["E2174"]["split"] == "holdout"
    sig = {k: v for k, v in g.items() if k.startswith("X")}
    held = sum(min(v["n_points"], split.POINT_CAP) for v in sig.values() if v["split"] == "holdout")
    total = sum(min(v["n_points"], split.POINT_CAP) for v in sig.values())
    assert 0.2 * total <= held <= 0.4 * total
    assert split.assign(recs, fraction=0.2, anchors=set()) == m  # deterministic


def test_anchors_pinned_and_entry_keyed_across_sectors():
    """review C: anchors never drawn; one entry measured in two sectors / corpora is one group."""
    recs = [("neutron_total", "elm", (48, 20), rec(f"A{k:04d}002", [1.0 + 0.5 * i for i in range(10)]))
            for k in range(10)]
    recs.append(("neutron_total", "elm", (48, 20), rec("14269003", [1.0, 2.0, 3.0])))
    recs.append(("elastic_diff_xs", "elm_light", (12, 6), rec("A0001003", [10, 20], energy=5.0)))
    m = split.assign(recs, fraction=0.5, anchors={"14269003"})
    assert m["groups"]["14269"]["split"] == "train" and m["groups"]["14269"]["anchor"]
    assert set(m["groups"]["A0001"]["records"]) == {"elm/neutron_total/A0001002", "elm_light/elastic_diff_xs/A0001003@5"}
    assert {"13753007", "13569005", "22072010", "13569010"} <= split.anchor_subentries()


def test_strata_and_single_group_stays_in_training():
    assert split.a_tier(12, 6) == "12C" and split.a_tier(0, 6) == "12C" and split.a_tier(90, 40) == "Zr-Sn"
    assert split.a_tier(58, 28) == "Ni-Sr" and split.a_tier(208, 82) == "heavy" and split.a_tier(0, 20) == "Ca"
    m = split.assign([("elastic_diff_xs", "elm", (40, 20), rec("A0001002", [10, 20, 30], energy=45.0))])
    (g,) = m["groups"].values()
    assert g["split"] == "train" and g["stratum"] == ["elastic_diff_xs", "Ca", "30-80"]
    assert g["why"] == "only free group of its stratum"


def test_per_group_hash_draw_is_stable_under_adding_groups():
    """Review 12-10: a group's role does not depend on the other groups (per-group seeded hash)."""
    from nn_corpora import split

    def rec(sub, n=50):
        return ("neutron_total", "elm", (208, 82), {"EXFORAccessionNumber": sub, "norm_group": sub[:5],
                                                     "data": {"x": list(np.linspace(1, 9, n))}, "selection": {}})
    base = [rec(f"{10000 + i}002") for i in range(40)]
    m1 = split.assign(base, anchors=set())
    m2 = split.assign(base + [rec(f"{20000 + i}002") for i in range(15)], anchors=set())
    assert split.DRAW == "per_group_hash" and m1["version"] == 3
    roles1 = {k: v["split"] for k, v in m1["groups"].items()}
    assert all(m2["groups"][k]["split"] == r for k, r in roles1.items())
    assert 0 < sum(r == "holdout" for r in roles1.values()) < 40
