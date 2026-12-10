"""nn_corpora.split on mock records (D-2)."""
from nn_corpora import split


def rec(sub, x, group=None, use=True, energy=None):
    r = {"EXFORAccessionNumber": sub, "data": {"x": x}, "selection": {"default_use": use}}
    if group:
        r["norm_group"] = group
    if energy is not None:
        r["energy"] = energy
    return r


def test_whole_groups_fixed_holdout_and_exclusions():
    recs = [("neutron_total", "elm", (208, 82), rec(f"X{k:04d}002", [1.0 + 0.5 * i for i in range(10)])) for k in range(10)]
    recs.append(("neutron_total", "elm", (208, 82), rec("X0000003", [7.0, 8.0])))  # same entry X0000 as X0000002
    recs.append(("neutron_total", "elm", (208, 82), rec("Y0001002", [6.0], use=False)))
    recs.append(("proton_reaction_inverse", "elm", (20, 6), rec("E2174002", [40.0], use="holdout_only")))
    m = split.assign(recs, fraction=0.2)
    g = m["groups"]["elm/neutron_total"]
    assert set(g["X0000"]["records"]) == {"X0000002", "X0000003"}  # one entry, one group
    assert "elm/neutron_total/Y0001002" in m["excluded"]
    assert m["groups"]["elm/proton_reaction_inverse"]["E2174"]["split"] == "holdout"
    held = sum(v["n_points"] for v in g.values() if v["split"] == "holdout")
    total = sum(v["n_points"] for v in g.values())
    assert 0.2 * total <= held <= 0.4 * total
    assert split.assign(recs, fraction=0.2) == m  # deterministic


def test_strata_and_single_group_stays_in_training():
    assert split.a_tier(12, 6) == "12C" and split.a_tier(0, 6) == "12C" and split.a_tier(90, 40) == "Zr-Sn"
    assert split.a_tier(58, 28) == "Ni-Sr" and split.a_tier(208, 82) == "heavy" and split.a_tier(0, 20) == "Ca"
    m = split.assign([("elastic_diff_xs", "elm", (40, 20), rec("A0001002", [10, 20, 30], energy=45.0))])
    (g,) = m["groups"]["elm/elastic_diff_xs"].values()
    assert g["split"] == "train" and g["stratum"] == ["Ca", "30-80"] and g["why"] == "only group of its stratum"
