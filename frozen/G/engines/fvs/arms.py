"""FVS calibration arms: names, pins, calibration domain and keyword blocks.

Arms (fvs.arms in the AOI config):
  default             FVS variant equations as compiled in the pinned binary, no calibration keywords.
  fvsmodern_bayes     fvs-modern posterior median multiplier set (FvsConfigLoader(variant, "calibrated")) of the pinned
                      trees. Alias: calibrated (the v0.1 name), kept for old configs.
  study_recal         the NCASI study's gated FVS arm: the fvsmodern_bayes block with the registered per variant mortality
                      recalibration (s41 plan of 15 Oct 2026 and amendments 1 and 2; settings file pinned by md5 in
                      config/fvs/arms.yaml). The study's pre-specified primary arm.
  study_recal_state   the study's per state fallback (Lake States only); reported, not primary, excluded from the
                      study's scenarios.
  fvsconus            hook for the unified CONUS component model (holoros/fvs-conus-pipeline); raises NotImplementedError
                      with what is missing.

modkw and fixmort_lines are copied unchanged from the study driver s41/fvs/fvsmr_run_20261015e.py
(md5 769527f602ecd64ee9e8e34713d42865, lines 45 to 53 and 63 to 80), so the keyword records are byte identical.
"""
import csv, hashlib, os
from pathlib import Path

ALIASES = {"calibrated": "fvsmodern_bayes"}
KNOWN = ("default", "fvsmodern_bayes", "study_recal", "study_recal_state", "acd_default", "fvsconus", "default_growcal")
# Track B mortcal (docs/PERSEUS_ME_MORTCAL_PLAN.md): default_growcal = the default arm plus one all species BAIMULT record,
# multiplier from MMF_FVS_BAIMULT (fitted on the fit half of the registered Maine pair split; never a default value).
GROWCAL_ENV = "MMF_FVS_BAIMULT"
STUDY_ARMS = ("study_recal", "study_recal_state")
# arms that run another variant binary on the stand's own keyfile, no calibration keywords: arm -> {FIA variant: host
# binary key in fvs.extra_bins}. acd_default: FVS-ACD (Acadian) binary on NE stands (PERSEUS-ME plan, 2 Nov 2026).
BIN_ARMS = {"acd_default": {"ne": "acd"}}

FVSCONUS_MISSING = (
    "fvs arm fvsconus: no calibrated coefficient set of the unified CONUS model is ready to apply through the fvs-modern "
    "config loader. holoros/fvs-conus-pipeline (clone at ff12f81) CONUS_MODEL_SPECIFICATION.md is a draft specification "
    "of new equation forms (ORGANON diameter growth, height growth, height to crown base and gompit survival, metric, "
    "species by ecodivision random effects, climate covariates), not multipliers on an FVS variant's equations, so it "
    "cannot be written as keywords for the pinned FVSne or FVSls binaries. Missing: (1) the Phase 4 export "
    "(38_posterior_to_json_conus.R, a CONUS JSON config and a CONUS variant in config_loader.py), none of which exists in "
    "the clone; (2) an FVS build or engine that evaluates those equations; (3) per stand climate (ClimateNA EMT and TD, "
    "required by greg_block_preview.json, whose upstream tag is TBD-confirm-with-author) and site inputs (ClimateSI or "
    "BGI; FIA SICOND is not used by the model) in the inventory bundle.")


class NotApplicable(Exception):
    """the arm has no registered setting for this variant or state"""


def canonical(name):
    n = ALIASES.get(str(name).strip(), str(name).strip())
    if n not in KNOWN:
        raise ValueError(f"unknown fvs arm {name!r}; known: {list(KNOWN)} (alias calibrated -> fvsmodern_bayes)")
    return n


def parse_arms(spec):
    """'default,calibrated' or a list -> canonical names in order, duplicates dropped, plus the alias map used"""
    items = spec.split(",") if isinstance(spec, str) else list(spec)
    out, used = [], {}
    for x in items:
        if not str(x).strip():
            continue
        c = canonical(x)
        if c != str(x).strip():
            used[str(x).strip()] = c
        if c not in out:
            out.append(c)
    if "fvsconus" in out:
        raise NotImplementedError(FVSCONUS_MISSING)
    return out, used


def md5_file(p):
    return hashlib.md5(Path(p).read_bytes()).hexdigest()


def md5_text(s):
    return hashlib.md5(s.encode()).hexdigest()


# ---- copied unchanged from s41/fvs/fvsmr_run_20261015e.py ------------------------------------------------------------
def fixmort_lines(fa, n, ncyc, y0=0):
    """FIXMORT, all species, all DBH, mode 1 (add to the model's own mortality of the survivors), point code 0.
    The cycle proportion is 1 - (1 - fa)^n so the annual rate is the same whatever the cycle length; one record per cycle."""
    if not fa:
        return ""
    p = 1.0 - (1.0 - fa) ** n
    dates = [""] if ncyc == 1 else [str(int(y0) + n * c) for c in range(ncyc)]   # calendar year of each cycle start
    return "\n" + "\n".join(f"{'FIXMORT':<10}{d:>10}{0:>10d}{p:>10.6f}{0.0:>10.1f}{999.0:>10.1f}{1:>10d}{0:>10d}" for d in dates)


def modkw(cal, kB=1.0, PL=55.0, PU=85.0, kS=1.0):
    """Recalibrated mortality keywords inside the calibrated block. Growth keywords untouched."""
    out, put_mm = [], False
    for l in cal.split("\n"):
        if l.startswith("MORTMULT"):
            if not put_mm:
                out.append(f"{'MORTMULT':<10}{'':>10}{0:>10d}{kB:>10.4f}{0.0:>10.1f}{999.0:>10.1f}")
                put_mm = True
            if kB != 1.0:
                sp, m, d1, d2 = l[20:30], float(l[30:40]), l[40:50], l[50:60]
                l = f"{'MORTMULT':<10}{'':>10}{sp}{m * kB:>10.4f}{d1}{d2}"
        elif l.startswith("SDIMAX") and kS != 1.0:
            l = f"{l[:20]}{float(l[20:30]) * kS:>10.1f}{l[30:]}"
        out.append(l)
    if not put_mm:
        out.append(f"{'MORTMULT':<10}{'':>10}{0:>10d}{kB:>10.4f}{0.0:>10.1f}{999.0:>10.1f}")
    out.append(f"{'SDIMAX':<10}{'':>10}{'':>10}{'':>10}{'':>10}{PL:>10.1f}{PU:>10.1f}")
    return "\n".join(out)
# -----------------------------------------------------------------------------------------------------------------------


def load_settings(path, expect_md5):
    """registered settings (fvs_mortrecal_chosen_20261015.csv), md5 checked"""
    got = md5_file(path)
    if got != expect_md5:
        raise ValueError(f"{path}: md5 {got} is not the registered settings file ({expect_md5})")
    rows = []
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            rows.append(dict(variant=r["variant"].strip().lower(), scope=r["scope"].strip(), state=r["state"].strip().upper(),
                             kB=float(r["kB"]), PL=float(r["PL"]), PU=float(r["PU"]), kS=float(r["kS"]), fa=float(r["fa"])))
    return rows


def setting(rows, arm, variant, state):
    """registered row for the arm, or raise NotApplicable"""
    v, st = variant.lower(), state.upper()
    if arm == "study_recal":
        m = [r for r in rows if r["variant"] == v and r["scope"] == "variant"]
    elif arm == "study_recal_state":
        m = [r for r in rows if r["variant"] == v and r["scope"] == "state" and r["state"] == st]
    else:
        raise ValueError(arm)
    if len(m) != 1:
        raise NotApplicable(f"{arm}: no registered setting for variant {v} state {st} ({len(m)} rows)")
    return m[0]


def bin_key(arm, variant):
    """host binary key an arm runs for a stand of FIA variant `variant` (the variant itself unless BIN_ARMS maps it)"""
    m = BIN_ARMS.get(canonical(arm))
    if m is None:
        return variant
    if variant.lower() not in m:
        raise NotApplicable(f"{arm}: no binary for FIA variant {variant}")
    return m[variant.lower()]


_MD5 = {}


def binary(H, arm, variant):
    """path of the binary an arm runs for variant; extra binaries (host fvs.extra_bins) are md5 pinned in arms.yaml"""
    k = bin_key(arm, variant)
    if k == variant:
        return Path(H["bin_dir"], H["bins"][variant])
    p = Path(H["extra_bins"][k])
    if str(p) not in _MD5:
        import yaml
        cfg = yaml.safe_load((Path(__file__).resolve().parents[2] / "config" / "fvs" / "arms.yaml").read_text())
        want, got = cfg[canonical(arm)]["binary_md5"][k], md5_file(p)
        if got != want:
            raise ValueError(f"{arm}: binary {p} md5 {got} is not the pinned {want}")
        _MD5[str(p)] = got
    return p


def growcal_line():
    """BAIMULT, date blank (cycle 1, stays in effect), species 0 (all), multiplier; fvs-modern config_loader layout"""
    v = os.environ.get(GROWCAL_ENV, "").strip()
    if not v:
        raise ValueError(f"arm default_growcal needs {GROWCAL_ENV} (docs/PERSEUS_ME_MORTCAL_PLAN.md)")
    g = float(v)
    if not 0.05 <= g <= 3.0:
        raise ValueError(f"{GROWCAL_ENV}={g} outside [0.05, 3]")
    return f"{'BAIMULT':<10}{'':10}{0:10d}{g:10.4f}"


def keywords(arm, variant, state, cal_block, rows, inv_year, ncyc, cylen):
    """keyword block of an arm for one stand. cal_block is the fvsmodern_bayes block of the variant."""
    arm = canonical(arm)
    if arm == "default_growcal":
        return growcal_line()
    if arm == "default" or arm in BIN_ARMS:
        return ""
    if arm == "fvsmodern_bayes":
        return cal_block
    if arm in STUDY_ARMS:
        s = setting(rows, arm, variant, state)
        return modkw(cal_block, s["kB"], s["PL"], s["PU"], s["kS"]) + fixmort_lines(s["fa"], cylen, ncyc, inv_year)
    raise NotImplementedError(FVSCONUS_MISSING)


def arm_domain(arm, variant, state, cfg, rows):
    """(status, reason) of one arm for one variant and state; cfg is config/fvs/arms.yaml"""
    arm = canonical(arm)
    if arm == "default":
        return "in_domain", "variant equations of the pinned binary"
    if arm == "default_growcal":
        return "in_domain", "default variant equations with one all species BAIMULT fitted on the fit half of the Maine pairs"
    if arm == "fvsmodern_bayes":
        return "in_domain", "fvs-modern posterior fitted to the variant's region"
    if arm in BIN_ARMS:
        try:
            k = bin_key(arm, variant)
        except NotApplicable as e:
            return "not_supported", str(e)
        return "in_domain", f"{arm}: variant equations of the pinned {k} binary on {variant} keyfiles, no calibration keywords"
    try:
        setting(rows, arm, variant, state)
    except NotApplicable as e:
        return "not_supported", str(e)
    fitted = [s.upper() for s in cfg["study_recal"]["fitted_states"].get(variant.lower(), [])]
    if state.upper() in fitted:
        return "in_domain", f"{arm}: fitted on FIA remeasured pairs of {fitted} ({variant})"
    return "extrapolation", f"{arm}: fitted on FIA remeasured pairs of {fitted} ({variant}); {state} is outside"


def check_base_block(variant, cal_block, cfg):
    """the study arms are defined on the study's calibrated block; refuse any other"""
    want = cfg["study_recal"]["base_block_md5"].get(variant.lower())
    got = md5_text(cal_block)
    if want is None or got != want:
        raise ValueError(f"study arms: {variant} calibrated keyword block md5 {got} is not the study's ({want})")
    return got
