"""Scenario set Amendment 3 (docs/PERSEUS_ME_RERUN_PLAN.md): the bau_fia_matched schedule of the tree list engines.

Shared by engines/fvs/run_scenarios.py (--fia-matched) and engines/treelist (run_treelist.py --fia-matched), so FVS,
AcadianGY 14.1 and OSM get the same schedule. Owner regime BAU entry interval E_g and removal fraction f_g come from the
frozen scenario file with the bau scales (regime_scaling_rule as in run_scenarios.harvest_years). Entry probability per
5 year period p_g = min(1, k_a x step / E_g); draws u(s, j) uniform on (0, 1) for every stand s (sorted stand ids) and
period j (offsets step .. horizon) from numpy default_rng(seed); stand s is entered at offset step x (j + 1) when
u(s, j) < p_g. Removal fraction min(cap, k_r x f_g). k_a is solved so that the design based harvested area of the
entries at the window offsets (5 and 10), per year, is the realized value closest to the FIA harvested area rate.
Writes nothing; returns aggregates only.
"""
import re, sys
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "workflow" / "scripts"))
from fiaest import Design  # noqa: E402

SEED = 20261103
AC_HA = 2.4710538
WINDOW = (5, 10)


def regime_params(sc):
    """{regime: (E, f)} of the bau management for the partial regimes, and the removal fraction cap"""
    regimes = {k: v for k, v in sc["owner_regimes"].items() if isinstance(v, dict)}
    rule = sc["regime_scaling_rule"]; bau = {m["id"]: m for m in sc["management"]}["bau"]
    out = {}
    for g, reg in regimes.items():
        if reg.get("type") != "partial":
            continue
        e = max(int(rule["partial_entry_floor"]), round(reg["E"] * bau["rotation_scale"]))
        e = max(5, int(round(e / 5.0) * 5))
        out[g] = (e, min(float(rule["removal_fraction_cap"]), reg["f"] * bau["removal_scale"]))
    return out, float(rule["removal_fraction_cap"])


def draws(stand_ids, nper, seed=SEED):
    ids = sorted(stand_ids)
    U = np.random.default_rng(seed).random((len(ids), nper))
    return {s: U[i] for i, s in enumerate(ids)}


def p_period(ka, E, step):
    return min(1.0, ka * step / E)


def entries(u, p, step):
    return [step * (j + 1) for j in range(len(u)) if u[j] < p]


class AreaFrame:
    """plot level condition area (CONDPROP_UNADJ x condition adjustment, acres per plot footprint) and the design"""

    def __init__(self, F, aoi, inv):
        self.S = F["S"][["stand_id", "PLT_CN", "STATE", "CONDPROP_UNADJ", "cadj"]].copy()
        self.S["a"] = self.S.CONDPROP_UNADJ.astype(float) * self.S.cadj.astype(float)
        self.des = {st: Design(Path(inv), aoi["evalids"][st]["current"]) for st in aoi["states"]}

    def total_ha(self, mult):
        """design based total (ha) of a x mult (mult: Series indexed by stand_id)"""
        y = self.S.a * self.S.stand_id.map(mult).fillna(0.0).astype(float).values
        t = 0.0
        for st, des in self.des.items():
            m = (self.S.STATE == st).values
            t += des.total(pd.Series(y[m]).groupby(self.S.PLT_CN.values[m]).sum())[0]
        return t / AC_HA


def solve(F, aoi, inv, regime_of, sc, target_ha_yr, horizon, step, seed=SEED, ka=None):
    """returns dict(ka, U, params, cap, window_area_ha_yr, frame_area_ha, area_by_offset_ha_yr) for the bau_fia_matched
    schedule; ka solved by bisection on (0, 4) unless given"""
    params, cap = regime_params(sc)
    nper = horizon // step
    U = draws(list(regime_of), nper, seed)
    AF = AreaFrame(F, aoi, inv)
    E = {s: params[g][0] if g in params else None for s, g in regime_of.items()}

    def n_window(k):
        return {s: float(sum(1 for o in entries(U[s], p_period(k, E[s], step), step) if o in WINDOW)) if E[s] else 0.0
                for s in regime_of}

    def area(k):
        return AF.total_ha(n_window(k)) / (WINDOW[-1])

    if ka is None:
        lo, hi = 0.0, 4.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if area(mid) < target_ha_yr:
                lo = mid
            else:
                hi = mid
        ka = lo if abs(area(lo) - target_ha_yr) <= abs(area(hi) - target_ha_yr) else hi
    by_off = {}
    for j in range(nper):
        o = step * (j + 1)
        n = {s: float(E[s] is not None and U[s][j] < p_period(ka, E[s], step)) for s in regime_of}
        by_off[o] = AF.total_ha(n) / step
    return dict(ka=float(ka), U=U, params=params, cap=cap, E=E, window_area_ha_yr=area(ka),
                frame_area_ha=AF.total_ha({s: 1.0 for s in regime_of}), area_by_offset_ha_yr=by_off, seed=seed,
                target_ha_yr=float(target_ha_yr))


def stand_schedule(sol, stand_id, regime, kr, step):
    """(entry offsets, removal fraction) of one stand"""
    if regime not in sol["params"]:
        return [], 0.0
    E, f = sol["params"][regime]
    return entries(sol["U"][stand_id], p_period(sol["ka"], E, step), step), min(sol["cap"], kr * f)


def parse_kr(spec, arms):
    """'2.4' -> every arm; 'default=2.4,study_recal=2.5' -> per arm (every arm must be given)"""
    spec = str(spec).strip()
    if "=" not in spec:
        return {a: float(spec) for a in arms}
    d = {k.strip(): float(v) for k, v in (x.split("=") for x in re.split(r"[,+;]", spec) if x.strip())}   # + survives sbatch --export
    miss = [a for a in arms if a not in d]
    assert not miss, f"--fia-matched-kr has no value for {miss}"
    return d


def summary(sol, kr):
    """aggregates for the run meta (no stand ids)"""
    return dict(ka=sol["ka"], kr=kr, seed=sol["seed"], target_harvested_area_ha_yr=sol["target_ha_yr"],
                window_offsets=list(WINDOW), window_harvested_area_ha_yr=sol["window_area_ha_yr"],
                frame_forest_area_ha=sol["frame_area_ha"],
                harvested_area_ha_yr_by_offset={str(k): v for k, v in sol["area_by_offset_ha_yr"].items()},
                regimes={g: dict(E=E, f_bau=f, p_period=p_period(sol["ka"], E, 5)) for g, (E, f) in sol["params"].items()},
                removal_fraction_cap=sol["cap"],
                rule="entry probability per 5 yr period min(1, ka x 5 / E_g), Bernoulli per stand and period (seeded); "
                     "removal fraction min(cap, kr x f_g); THINDBH over all diameters (docs/PERSEUS_ME_RERUN_PLAN.md)")
