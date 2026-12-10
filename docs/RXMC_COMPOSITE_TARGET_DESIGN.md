# Design: a composite-target observable in rxmc (stage-4 D-8)

Status: design only (2026-12-09), for Kyle's review. rxmc is a separate repository; nothing here is implemented
there. The data side is in place in nucleon_nucleus_data: every integral record carries a `composition` block
(`integral_curate.composition`, design note `ELM_INTEGRAL_CURATION_DESIGN.md` §7.1) and `nn_corpora.composition.weights`
turns it into isotope weights.

## What the data give

Per record (`composition`):

| field | meaning |
|---|---|
| `kind` | `isotopic` (≥ 90 % one isotope), `enriched` (< 90 %, a mixture), `natural`, `compound`, `unknown` |
| `isotopes` | `[[A, Z, atom fraction], ...]` of the element measured (fractions may not sum to 1 when EXFOR itemises only some isotopes) |
| `fraction_err` | per-isotope uncertainties where the source states them, else null |
| `source` | EXFOR SAMPLE / ENR= codes, or natural abundances (periodictable 2.1.0: CIAAW representative values; U from a supplement table) |
| `other_elements` | compound samples (oxides, water, Zircaloy): what the authors subtracted, or did not |

`selection.default_use` is `False` for natural-element records (`Ca-0`, `Pb-0`, …) until the model below exists
(`elm_integral.EXCLUDE_NATURAL_ELEMENT`). Light natural elements ≥ 90 % one isotope (C, O, Ne, Si, S, Ar) keep the
stage-1 convention (the dominant isotope, `natural_target: true`); a calibration may instead model them as
composites with the same machinery. Manifests list `composition_kinds` and `isotopes_in_samples` per sector, so a
calibration knows which isotopes its inputs tables (E_F, r_ch, masses, …) must cover.

## The rxmc option

A `CompositeTarget` constraint (or observable wrapper) that bundles one jitr workspace per isotope and returns
the composition-weighted prediction for one data set.

```python
class CompositeTarget:
    def __init__(self, isotopes, weights, make_workspace, observable, kinematics="per_isotope",
                 min_fraction=0.0, weight_cov=None):
        # isotopes: [(A, Z)], weights: atom fractions (nn_corpora.composition.weights(record, min_fraction))
        # make_workspace(A, Z) -> jitr workspace with the isotope's own masses, Q, E_F, r_ch, ...
    def predict(self, params) -> np.ndarray:
        ...
```

- **Weighting by observable** (atom fractions w_i, isotope predictions O_i at the record's energies):
  - σ_tot, σ_R, dσ/dΩ, ratio to Rutherford: Σ_i w_i O_i (linear in the target density). For σ/σ_R the per-isotope
    Rutherford cross sections differ only through the reduced mass (≤ 0.3 %, as `talys_compound.natural_rutherford`
    notes); the composite ratio is Σ w_i σ_i / Σ w_i σ_R,i.
  - Analysing power: Σ_i w_i σ_i A_y,i / Σ_i w_i σ_i, so each workspace returns σ_i and A_y,i at the same angles.
  - (p,n) to the IAS: only isotope-resolved data (the IAS differs per isotope); composites are not used.
- **Kinematics:** each isotope at the record's lab energy with its own masses and c.m. transformation; c.m. angles
  of angular data are converted per isotope if the record's angles are lab angles (most are c.m.: then the record's
  frame is that of the nominal isotope and the sub-0.3 % difference is ignored, stated).
- **Cost and truncation:** one solve per isotope (natSn: 10). `min_fraction` drops minor isotopes; the remaining
  weights are renormalised (`Weights.dropped_fraction` reported in the run metadata, not hidden).
- **Composition uncertainty:** optional. With `fraction_err` (enrichment ± x), propagate either as an extra
  covariance term from the Jacobian of Σ w_i O_i with respect to w (cheap: the O_i are computed anyway), or by
  sampling w per likelihood evaluation. Natural abundances: CIAAW ranges are small for these elements; neglected by
  default, stated.
- **Caching:** workspaces keyed by (A, Z, projectile, energy grid) are shared across records, so a natural target
  measured by many experiments costs one set of solves per energy.
- **Interface to the corpus:** the reader (nn_corpora.read, D-4) exposes `composition` and `selection`; the
  calibration spec chooses per sector whether to use natural records (composite) or exclude them (default).

## Checks before use

- Natural-target predictions against isotopic data where both exist (natSn vs 112/116/120/124Sn σ_tot; natPb vs
  206/208Pb; natZr vs 90Zr), with the same posterior draws.
- A unit test with mock workspaces: weights summing to 1, A_y weighting, truncation bookkeeping.
- Timing for the largest composites (natSn, natSm, natMo) on the calibration energy grid.

## Open questions for Kyle

1. Natural light elements ≥ 90 %: keep the dominant-isotope convention, or model them as composites too?
2. Composition uncertainty: off by default, or propagated wherever `fraction_err` exists?
3. Default `min_fraction` (for example 1 %), with the dropped fraction recorded?
