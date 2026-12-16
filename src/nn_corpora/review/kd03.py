"""KD03 curves for the review figures: a visual cue drawn behind the data, never a curation input.

KD03 is computed with jitr alone, the way ``elm_predict`` computes its reference models (``calibrations/elm_predict/
elm_predict/observables.py``; there through rxmc's ``ElasticXS`` / ``IntegratedXS``, which wrap the same jitr calls):
jitr's elastic R-matrix workspace (``jitr.xs.elastic.Workspace``) with the mesh rxmc sizes (``_mesh``: channel radius
past the interaction range by a number of wavelengths at the highest energy of a call, basis from the zeros per node,
``jitr.utils.suggest_lmax``) and the potentials of jitr's KDUQ form ``kduq.KDUQ(projectile)`` at the Koning-Delaroche
2003 parameters ``kduq.get_kd03(projectile)`` (as ``elm_predict.pn_isovector``), with elm_predict's solver settings
per observable (``configs/extrapolation_v1.toml``: pel, sigr_p, tot_n, T_curve). Transmission coefficients T_lj for
the spacing D(E) of ``nn_corpora.averaging`` come from the same workspace (``observables.transmission_predictor``).

jitr is imported only when a curve is computed (the review extra, ``scripts/review_env.sh``). Curves are
cached as .npz (``NN_REVIEW_CACHE``, default ``build/review/kd03_cache`` in the repository), keyed
by observable, projectile, target, energy and grid; ``get_*(..., compute=False)`` reads the cache only and returns None
when a curve is missing (the plots then draw no KD03).

KD03's global fit covers 24 <= A <= 209 and 1 keV-200 MeV; outside, the curve is an extrapolation and labelled so.
"""
from __future__ import annotations

import hashlib
import json
import os
import tempfile
from functools import lru_cache
from pathlib import Path

import numpy as np

CACHE = Path(os.environ.get("NN_REVIEW_CACHE", Path(__file__).resolve().parents[3] / "build" / "review" / "kd03_cache"))
#: the jitr revision of the review extra (pyproject.toml); part of the cache key
JITR_REV = "18e4975a0524a479a299323b49d4580337eaa7e5"
VERSION = 2

#: elm_predict solver settings (configs/extrapolation_v1.toml)
SETTINGS = {
    "elastic": dict(wavelengths_beyond_range=2.0, zeros_per_node=8),       # obs.pel
    "reaction": dict(wavelengths_beyond_range=3.0, zeros_per_node=8),      # obs.sigr_p
    "total": dict(wavelengths_beyond_range=2.0, zeros_per_node=16),        # obs.tot_n
    "transmission": dict(wavelengths_beyond_range=2.0, zeros_per_node=16),  # obs.T_curve
}
QUANTITY = {"dsdo": "dXS/dA", "ratio": "dXS/dRuth", "ay": "Ay"}

#: standard grids (shared by the plots and the batch, so the cache hits)
THETA = np.linspace(1.0, 179.0, 179)
E_T = np.geomspace(0.002, 60.0, 3000)                                   #: the averaging diagnostic's grid (kd.py)
E_TOTAL = np.concatenate([E_T, np.geomspace(60.0, 250.0, 41)[1:]])      #: sigma_tot(n)
E_REACTION = np.geomspace(1.0, 250.0, 300)                              #: sigma_R(p)
LMAX_T = 20
FIT_A = (24, 209)


def in_fit_range(A: int) -> bool:
    return FIT_A[0] <= A <= FIT_A[1]


def label(A: int) -> str:
    return "KD03" if in_fit_range(A) else "KD03 (extrapolated: A outside 24-209)"


# --------------------------------------------------------------------------------------------------------------------
# cache
# --------------------------------------------------------------------------------------------------------------------

def _key(**kw) -> str:
    kw = {k: (np.round(np.asarray(v, float), 9).tolist() if isinstance(v, np.ndarray) else v) for k, v in kw.items()}
    return hashlib.sha1(json.dumps(dict(kw, v=VERSION, jitr=JITR_REV), sort_keys=True).encode()).hexdigest()[:16]


def _path(kind, proj, A, Z, key) -> Path:
    return CACHE / f"{kind}_{proj}_{Z}_{A}_{key}.npz"


def _cached(kind, proj, A, Z, compute, fn, **kw):
    key = _key(kind=kind, proj=proj, A=A, Z=Z, **kw)
    p = _path(kind, proj, A, Z, key)
    if p.exists():
        with np.load(p) as z:
            return z["y"]
    if not compute:
        return None
    y = np.asarray(fn(), float)
    CACHE.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(prefix=p.stem + ".", suffix=".tmp.npz", dir=CACHE)  # unique: concurrent jobs
    os.close(fd)
    try:
        np.savez(tmp, y=y, meta=json.dumps(dict(kind=kind, proj=proj, A=A, Z=Z)))
        os.replace(tmp, p)
    except BaseException:
        Path(tmp).unlink(missing_ok=True)
        raise
    return y


# --------------------------------------------------------------------------------------------------------------------
# the model calls (elm_predict's)
# --------------------------------------------------------------------------------------------------------------------

def available() -> bool:
    """jitr at ``JITR_REV`` (the revision in the cache key): another jitr computes nothing, so the cache never mixes
    revisions."""
    try:
        import jitr
    except Exception:  # noqa: BLE001
        return False
    return f"+g{JITR_REV[:9]}" in str(getattr(jitr, "__version__", ""))


def _proj(projectile: str) -> tuple[int, int]:
    return (1, 1) if projectile in ("p", "proton") else (1, 0)


def _nucleon(projectile: str) -> str:
    return "p" if projectile in ("p", "proton") else "n"


@lru_cache(None)
def reaction(nucleon: str, A: int, Z: int):
    """elm_predict.kinematics.reaction for an elastic channel: jitr's AME2020 masses, BMA where AME2020 has none."""
    import math

    import jitr

    def make(mk):
        return jitr.reactions.ElasticReaction(target=(A, Z), projectile=_proj(nucleon), mass_kwargs=mk)

    r = make(None)
    if not math.isfinite(float(r.target.m0)):
        r = make({"model": "BMA"})
    return r


@lru_cache(None)
def _params(nucleon: str):
    from jitr.optical_potentials import kduq

    return tuple(kduq.get_kd03(_proj(nucleon)))


MB_PER_B = 1000.0


@lru_cache(None)
def _omp(nucleon: str):
    from jitr.optical_potentials import kduq

    return kduq.KDUQ(_proj(nucleon))


def _mesh(reaction, kinematics, kind: str):
    """Channel radius (fm), basis size and lmax for the energies of one call (rxmc ``reactions.elastic.mesh``): the
    radius reaches ``wavelengths_beyond_range`` wavelengths past the interaction range at the highest energy, the
    basis resolves that energy, every partial wave to ``jitr.utils.suggest_lmax``."""
    import jitr

    st = SETTINGS[kind]
    k = np.atleast_1d(kinematics.k)
    radius = jitr.utils.interaction_range(reaction.target.A) + 2 + st["wavelengths_beyond_range"] * 2 * np.pi / k.max()
    N = jitr.utils.suggested_basis_size(k.max() * radius, st["zeros_per_node"])
    return radius, N, jitr.utils.suggest_lmax(k, radius)


def _workspace(nucleon: str, A: int, Z: int, E, kind: str):
    """The angle-free jitr elastic workspace over the lab energies ``E`` (one or many)."""
    import jitr

    rx = reaction(nucleon, A, Z)
    kin = rx.kinematics(np.atleast_1d(np.asarray(E, float)))
    radius, N, lmax = _mesh(rx, kin, kind)
    return jitr.xs.elastic.Workspace(rx, kin, radius, lmax, N)


def _potential(ws, nucleon: str):
    """KD03's central, spin-orbit and Coulomb potentials on the workspace mesh (rxmc ``OpticalModel.potential``)."""
    from jitr.xs.coupled import Potential

    central, spin_orbit, coulomb = _omp(nucleon)(ws.r, ws.reaction, ws.kinematics, *_params(nucleon))
    return Potential(central=central, spin_orbit=spin_orbit if ws.s > 0 else None,
                     coulomb=coulomb if np.any(coulomb) else None)


def compute_angular(obs: str, projectile: str, A: int, Z: int, E: float, theta_deg) -> np.ndarray:
    nuc = _nucleon(projectile)
    ws = _workspace(nuc, A, Z, float(E), "elastic").at_angles(np.radians(np.asarray(theta_deg, float)))
    xs = ws.xs(_potential(ws, nuc))
    if obs == "dsdo":
        return np.asarray(xs.dsdo[0], float) / MB_PER_B
    if obs == "ratio":
        return np.asarray(xs.dsdo[0] / ws.rutherford[0], float)
    return np.asarray(xs.Ay[0], float)


#: the mesh (channel radius, basis) is sized by the highest energy of a call: one call per range below. A range that
#: starts at keV energies must not stop low (its radius grows with the wavelength: sigma_tot 2x off at 2 keV), and one
#: call 2 keV-250 MeV is 0.7 % off at keV energies; 2 keV-60 MeV in one call reproduces the averaging diagnostic's
#: KD03 (kd.py, fixed 22 fm radius) to 2e-5.
SPLIT_MEV = (60.0,)


def _ranges(E, split=SPLIT_MEV):
    E = np.asarray(E, float)
    edges = [-np.inf, *split, np.inf]
    return [E[(E > a) & (E <= b)] for a, b in zip(edges[:-1], edges[1:]) if ((E > a) & (E <= b)).any()]


def compute_integral(kind: str, projectile: str, A: int, Z: int, E, split=SPLIT_MEV) -> np.ndarray:
    """sigma_tot ("total", n) or sigma_R ("reaction", p) in b, one workspace per energy range (``SPLIT_MEV``); with
    ``split=()`` one, elm_predict's exact call."""
    nuc = _nucleon(projectile)
    out = []
    for e in _ranges(E, split):
        ws = _workspace(nuc, A, Z, e, kind)
        xs = ws.xs(_potential(ws, nuc))
        out.append(np.asarray(xs.t if kind == "total" else xs.rxn, float) / MB_PER_B)
    return np.concatenate(out)


def compute_transmission(A: int, Z: int, E, lmax: int = LMAX_T) -> np.ndarray:
    """T_lj (NE, lmax+1, 2) [j = l+1/2, l-1/2] for neutrons (observables.transmission_predictor)."""
    L = lmax + 1
    out = []
    for e in _ranges(E):
        ws = _workspace("n", A, Z, e, "transmission")
        S = ws.smatrix(_potential(ws, "n"))
        T = 1.0 - np.abs(np.asarray(ws.to_lj(S))) ** 2
        t = np.zeros((T.shape[0], L, 2))
        k = min(L, T.shape[1])
        t[:, :k] = T[:, :k]
        out.append(t)
    return np.concatenate(out)


# --------------------------------------------------------------------------------------------------------------------
# cached access
# --------------------------------------------------------------------------------------------------------------------

def angular(obs: str, projectile: str, A: int, Z: int, E: float, theta=THETA, compute: bool = True):
    """KD03 dXS/dA (b/sr), dXS/dRuth or Ay at CM angles ``theta`` (deg) and lab energy E; None if not cached and not
    computable."""
    if obs not in QUANTITY or A < 1:
        return None
    E = round(float(E), 6)
    return _guard(lambda: _cached(f"ang-{obs}", _nucleon(projectile), A, Z, compute and available(),
                                  lambda: compute_angular(obs, projectile, A, Z, E, theta), E=E, theta=np.asarray(theta)))


def integral(projectile: str, A: int, Z: int, E=None, compute: bool = True):
    """(E, KD03 sigma) for sigma_tot(n) or sigma_R(p) (b) on the standard grid; None if unavailable."""
    nuc = _nucleon(projectile)
    kind = "total" if nuc == "n" else "reaction"
    E = (E_TOTAL if nuc == "n" else E_REACTION) if E is None else np.asarray(E, float)
    y = _guard(lambda: _cached(kind, nuc, A, Z, compute and available(),
                               lambda: compute_integral(kind, nuc, A, Z, E), E=E))
    return None if y is None else (E, y)


def transmission(A: int, Z: int, compute: bool = True):
    """(E_T, T_lj) for the spacing D(E); None if unavailable."""
    y = _guard(lambda: _cached("T", "n", A, Z, compute and available(), lambda: compute_transmission(A, Z, E_T),
                               E=E_T, lmax=LMAX_T))
    return None if y is None else (E_T, y)


def integral_mixture(projectile: str, weights, compute: bool = True):
    """(E, sum_i w_i sigma_i) for a sample of isotopes [(A, Z, w)]; None if any isotope is unavailable."""
    tot, E = None, None
    for a, z, w in weights:
        r = integral(projectile, a, z, compute=compute)
        if r is None:
            return None
        E, y = r
        tot = w * y if tot is None else tot + w * y
    return None if tot is None else (E, tot)


_FAILED: dict = {}


def _guard(fn):
    """A curve that fails (e.g. masses missing for an exotic nucleus) is reported once and skipped."""
    try:
        return fn()
    except Exception as exc:  # noqa: BLE001
        key = repr(exc)[:200]
        if key not in _FAILED:
            _FAILED[key] = exc
            print(f"KD03 skipped: {type(exc).__name__}: {str(exc)[:200]}")
        return None
