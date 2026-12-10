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


def _strat_rec(sub, sector="neutron_total", AZ=(208, 82), n=50, e=(1.0, 9.0)):
    return (sector, "elm", AZ, {"EXFORAccessionNumber": sub, "norm_group": sub[:5],
                                "data": {"x": list(np.linspace(*e, n))}, "selection": {}})


def _check_boundary_move(m1, m2, stratum, seed=split.SEED):
    """Groups outside ``stratum`` keep their roles; inside it, the hold-out sets before / after are the drawn prefixes
    of one hash ranking: every group that changed role lies between the two boundaries (no reshuffle)."""
    g1, g2 = m1["groups"], m2["groups"]
    common = set(g1) & set(g2)
    for k in common:
        if g1[k]["stratum"] != stratum:
            assert g1[k]["split"] == g2[k]["split"], k
    rank = sorted((k for k in common if g1[k]["stratum"] == stratum), key=lambda k: split._u(seed, k))
    moved = [i for i, k in enumerate(rank) if g1[k]["split"] != g2[k]["split"]]
    if moved:
        # changed groups are consecutive in the ranking among the groups that are not skipped as too large
        fits = [k for k in rank if "max_fraction" not in g1[k]["why"] + g2[k]["why"]]
        idx = [fits.index(rank[i]) for i in moved if rank[i] in fits]
        assert idx == list(range(idx[0], idx[0] + len(idx))) if idx else True
        # and all move the same way (the boundary moved one direction)
        assert len({g2[rank[i]]["split"] for i in moved}) == 1
    return len(moved)


def test_stratified_hash_draw_moves_only_its_own_stratum_boundary():
    """v4 (Kyle 12-10): adding or removing a group moves only the boundary inside its own stratum."""
    assert split.DRAW == "stratified_hash"
    rng = np.random.default_rng(7)
    base = [_strat_rec(f"{10000 + i}002", n=int(rng.integers(5, 150))) for i in range(40)]
    base += [_strat_rec(f"{30000 + i}002", sector="elastic_diff_xs", AZ=(40, 20), n=int(rng.integers(5, 40)),
                        e=(45.0, 45.0)) for i in range(25)]
    base += [_strat_rec(f"{40000 + i}002", AZ=(12, 6), n=int(rng.integers(5, 150))) for i in range(12)]
    m1 = split.assign(base, anchors=set())
    assert m1["version"] == 4 and m1["draw"] == "stratified_hash"
    s_nt = ["neutron_total", "heavy", "0-10"]
    # point share in each stratum near the target (capped points)
    for st in (s_nt, ["elastic_diff_xs", "Ca", "30-80"], ["neutron_total", "12C", "0-10"]):
        gs = [v for v in m1["groups"].values() if v["stratum"] == st]
        tot = sum(min(v["n_points"], split.POINT_CAP) for v in gs)
        held = sum(min(v["n_points"], split.POINT_CAP) for v in gs if v["split"] == "holdout")
        assert 0.2 * tot <= held <= 0.4 * tot, (st, held, tot)
    moved_total = 0
    for i in range(30):  # add one group at a time, and remove one at a time
        extra = _strat_rec(f"{20000 + i}002", n=int(rng.integers(5, 150)))
        moved_total += _check_boundary_move(m1, split.assign(base + [extra], anchors=set()), s_nt)
        drop = base[:i] + base[i + 1:]
        st = m1["groups"][base[i][3]["norm_group"]]["stratum"]
        _check_boundary_move(m1, split.assign(drop, anchors=set()), st)
    # the 12C and Ca strata never moved when heavy groups were added (checked above); the heavy boundary did sometimes
    assert moved_total > 0


def test_stratified_hash_draw_is_the_v2_fill_ranked_by_the_same_hash(monkeypatch):
    """v2 ("sequential") sorted by the hex digest, v4 by u (its first 60 bits): the same order, the same roles."""
    rng = np.random.default_rng(3)
    recs = [_strat_rec(f"{10000 + i}002", n=int(rng.integers(5, 150))) for i in range(60)]
    m4 = split.assign(recs, anchors=set())
    monkeypatch.setattr(split, "DRAW", "sequential")
    m2 = split.assign(recs, anchors=set())
    assert {k: v["split"] for k, v in m4["groups"].items()} == {k: v["split"] for k, v in m2["groups"].items()}


def test_per_group_hash_draw_is_stable_under_adding_groups(monkeypatch):
    """v3 (review 12-10, kept as a switch): a group's role does not depend on the other groups."""
    monkeypatch.setattr(split, "DRAW", "per_group_hash")
    base = [_strat_rec(f"{10000 + i}002") for i in range(40)]
    m1 = split.assign(base, anchors=set())
    m2 = split.assign(base + [_strat_rec(f"{20000 + i}002") for i in range(15)], anchors=set())
    assert m1["version"] == 3
    roles1 = {k: v["split"] for k, v in m1["groups"].items()}
    assert all(m2["groups"][k]["split"] == r for k, r in roles1.items())
    assert 0 < sum(r == "holdout" for r in roles1.values()) < 40
