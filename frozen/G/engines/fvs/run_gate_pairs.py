#!/usr/bin/env python3
"""FVS pair gate run (gate.type: pairs) for one state, or a county subset of it, and one or more arms.

--pairs-source study      the study's own inputs (fvs/work pairs, trees, emulator coefficients): reproduction stage a
--pairs-source framework  engines/fvs/pairs.build_pairs on --fia-root: the framework's own pair builder
--build-only              write the built pair table, trees and emulator and stop (pair list check, no FVS)
--tie-rule                condid (framework v1.1, default) or file_order (the study's rule; reproduction stage a)

Bootstrap: one generator per (AOI, arm) (gate_pairs.arm_rng) for framework pair sources; the study pair source
(stage a) keeps one generator per run. Pair and tree ids are written quoted (pairs.write_ids_csv).

Outputs in --out (a run folder, never committed): pairs_built.csv and trees_built.csv (framework source), pair_rows.csv
(per pair FVS rows), gate_pairs_verdicts.csv (one row per arm and quantity), gate_pairs_wide.csv (the registered
results layout) and engine_meta.json. Pair ids stay in the run folder; nothing printed carries one.
"""
import argparse, hashlib, json, os, sys, time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import arms as A  # noqa: E402
import counts as C  # noqa: E402
import pairs as PG  # noqa: E402
import gate_pairs as GP  # noqa: E402

STUDY_ARM = {"default": "default", "fvsmodern_bayes": "calibrated", "study_recal": "recal_variant", "study_recal_state": "recal_state",
             "acd_default": "none (framework arm, PERSEUS-ME)", "default_growcal": "none (framework arm, PERSEUS-ME mortcal)"}


def md5(p):
    return hashlib.md5(Path(p).read_bytes()).hexdigest()


def assert_attribute_only(paths):
    """Cardinal runs attribute AOIs only (adjudication item 6): refuse any restricted bundle path"""
    for p in paths:
        if p and "restricted" in str(p).lower():
            raise SystemExit(f"refused: restricted path {p} in a pair gate run")


def in_sample(arm, P, H):
    """holdout pairs in each arm's training data (adjudication item 15)"""
    fit_hold = int(H.pair_id.isin(set(P.pair_id[P.half == "fit"])).sum())
    base = ("unknown: fvs-modern posterior fitted on a seeded random subsample (FVS_MAX_OBS 30000, set.seed 42) of all remeasured "
            "trees of the variant's states (calibration/R/02_fit_diameter_growth.R lines 207-217, 04_fit_mortality.R lines 129-138; "
            "calibrated json calibration.fia_data_source rFIA); no plot list or holdout is recorded, so labeled in-sample")
    if arm == "default" or arm in A.BIN_ARMS:
        return dict(label="unknown", detail="FVS variant equations of the pinned binary; their fitting data are not recorded with the binary")
    if arm == "fvsmodern_bayes":
        return dict(label="in-sample (unknown)", detail=base)
    if arm == "default_growcal":
        return dict(label="unknown (default equations); BAIMULT fitted on the fit half only", holdout_pairs_in_growcal_fit=0,
                    detail="docs/PERSEUS_ME_MORTCAL_PLAN.md: the one BAIMULT factor is fitted on the fit half of this split")
    return dict(label="in-sample (unknown) through the fvsmodern_bayes block", holdout_pairs_in_recalibration_fit=fit_hold,
                detail="recalibration grid fitted on the fit half only (plan lines 34-39), so 0 holdout pairs by construction; " + base)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--state", required=True); ap.add_argument("--pairs-source", choices=["study", "framework"], required=True)
    ap.add_argument("--study-work", default=""); ap.add_argument("--fia-root", default="")
    ap.add_argument("--host", required=True); ap.add_argument("--gate", default=str(ROOT / "config" / "gate" / "gate_pairs_v1.yaml"))
    ap.add_argument("--arms", default="default,fvsmodern_bayes,study_recal,study_recal_state")
    ap.add_argument("--counties", default="", help="COUNTYCD list (framework source): domain subset of the state's holdout pairs")
    ap.add_argument("--aoi-id", default=""); ap.add_argument("--bin-dir", default="", help="override of the host bin_dir (stage a: study binary)")
    ap.add_argument("--workers", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", "4")))
    ap.add_argument("--build-only", action="store_true"); ap.add_argument("--out", required=True)
    ap.add_argument("--tie-rule", choices=["condid", "file_order"], default="condid")
    ap.add_argument("--half", choices=["hold", "fit"], default="hold", help="Track B mortcal: fit half for fitting only")
    ap.add_argument("--min-plots", type=int, default=30, help="min_plots_release: smaller half and class counts are written as <N")
    a = ap.parse_args()
    assert_attribute_only([a.study_work, a.fia_root, a.out])
    gate = yaml.safe_load(Path(a.gate).read_text()); assert gate["type"] == "pairs"
    H_ = yaml.safe_load(Path(a.host).read_text())["fvs"]
    st = a.state.upper(); out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    vmap = gate["pairs"]["variant_by_state"]["value"]
    if st not in vmap:
        raise SystemExit(f"pair gate: no variant pinned for {st} in {a.gate}")
    variant = vmap[st]
    meta = dict(engine="fvs", gate_id=gate["gate_id"], gate_type="pairs", gate_md5=md5(a.gate), state=st, variant=variant,
                aoi_id=a.aoi_id or (f"{st.lower()}_state" if not a.counties else f"{st.lower()}_counties_{a.counties.replace(',', '_')}"),
                pairs_source=a.pairs_source, implementation="port", deviations=[], run_start=time.strftime("%Y-%m-%dT%H:%M:%S%z"))
    t0 = time.time()
    if a.pairs_source == "study":
        P, T, coef = PG.load_study(a.study_work, st)
        meta["inputs_md5"] = {f: md5(Path(a.study_work, f)) for f in (f"pairs_{st}.csv", f"trees_{st}.csv", "emul_coef_20261015.csv")}
    else:
        P, T, coef, counts = PG.build_pairs(a.fia_root, st, tuple(gate["pairs"]["invyr_window"]["value"]), tie_rule=a.tie_rule)
        meta["fia_root"] = a.fia_root; meta["build_counts"] = counts
        meta["fia_md5"] = {f"{st}_{t}.csv": md5(Path(a.fia_root, f"{st}_{t}.csv")) for t in ("PLOT", "COND")}
        PG.write_ids_csv(P, out / "pairs_built.csv"); PG.write_ids_csv(T, out / "trees_built.csv")
        (out / "emulator_built.json").write_text(json.dumps({str(k): v for k, v in coef.items()}))
    meta["build_s"] = round(time.time() - t0, 1)
    P = PG.prepare(P)
    meta["pair_key_sha256"] = dict(all=PG.pair_key_hash(P), hold=PG.pair_key_hash(P[P.half == "hold"]),
                                   hold_ids_unstripped=PG.holdout_id_hash(P))   # file only, not printed
    meta["condprop_tie_rule"] = a.tie_rule if a.pairs_source == "framework" else "study inputs"
    meta["count_suppression"] = C.RULE.format(a.min_plots - 1, a.min_plots)
    if a.build_only:
        meta["counts_half_cls"] = C.suppress_counts({f"{h}:{c}": int(n) for (h, c), n in P.groupby(["half", "cls"]).size().items()},
                                                    a.min_plots, group=C.by_prefix)
        (out / "engine_meta.json").write_text(json.dumps(meta, indent=1, default=str)); print("BUILD_ONLY_DONE", st, len(P)); return
    H = P[P.half == a.half]; meta["half"] = a.half; meta["MMF_FVS_BAIMULT"] = os.environ.get("MMF_FVS_BAIMULT")
    if a.counties:
        if "COUNTYCD" not in P:
            raise SystemExit("--counties needs the framework pair source (COUNTYCD)")
        cc = [int(x) for x in a.counties.split(",")]
        H = H[H.COUNTYCD.isin(cc)]
        meta["domain_subset"] = dict(countycd=cc, rule=gate["framework_choices"]["domain_subset"])
    # released counts on the scored domain H (the holdout half, after any county subset): its class cells and its total
    # holdout_pairs are one suppression system; runs = arms x holdout pairs is released only with that total
    meta["counts_half_cls"], HT = C.suppress_table({f"hold:{c}": int(n) for c, n in H.groupby("cls").size().items()}, a.min_plots,
                                                   {"holdout_pairs": [f"hold:{c}" for c in sorted(set(H.cls))]})
    tg = dict(tuple(T.groupby("pair_id")))
    cfg = yaml.safe_load((ROOT / "config" / "fvs" / "arms.yaml").read_text())
    arms_req, alias = A.parse_arms(a.arms)
    rows = A.load_settings(ROOT / cfg["study_recal"]["settings"], cfg["study_recal"]["settings_md5"])
    import run_gate as RG
    tree = H_["calibrated_tree"].get(variant, H_["calibrated_tree"]["default"])
    cal = RG.cal_keywords(variant, tree) if set(arms_req) - {"default"} else ""
    arms, dom = [], {}
    for arm in arms_req:
        s, r = A.arm_domain(arm, variant, st, cfg, rows)
        dom[arm] = [s, r]
        if s == "not_supported":
            meta["deviations"].append(f"arm {arm} not run: {r}"); continue
        if arm in A.STUDY_ARMS:
            A.check_base_block(variant, cal, cfg)
        arms.append(arm)
    meta["arm_domain"] = dom; meta["arms"] = arms; meta["calibrated_block_md5"] = A.md5_text(cal)
    keys = {A.bin_key(x, variant) for x in arms}
    assert len(keys) == 1, f"one binary per pair run: run arms {arms} that need other binaries ({keys}) separately"
    binary = Path(a.bin_dir, H_["bins"][variant]) if a.bin_dir else A.binary(H_, arms[0], variant)
    meta["binary"] = str(binary); meta["binary_md5"] = md5(binary)
    meta["keyfile_builder_md5"] = md5(Path(H_["keyfile_builder_dir"], "inventory_keyfile.py"))
    assert meta["keyfile_builder_md5"] == H_["keyfile_builder_md5"], "inventory_keyfile.py md5 changed"

    def kwfun(arm, inv_year, cyc):
        return A.keywords(arm, variant, st, cal, rows, inv_year, 1, cyc)
    jobs = PG.make_jobs(variant, H, tg, coef, arms, kwfun, binary, H_["keyfile_builder_dir"], os.environ.get("TMPDIR", "/tmp"))
    t1 = time.time()
    with ProcessPoolExecutor(a.workers) as ex:
        R = pd.DataFrame(list(ex.map(PG.run_pair, jobs, chunksize=8)))
    meta["fvs_wall_s"] = round(time.time() - t1, 1); meta["runs"] = C.released_or(HT["holdout_pairs"], len(R))
    R["arm"] = [j["arm"] for j in jobs]; R["cycle"] = [j["cycle"] for j in jobs]; R["state"] = st
    PG.write_ids_csv(R, out / "pair_rows.csv")
    seed = int(gate["scoring"]["bootstrap"]["seed"])
    rng = np.random.default_rng(seed)                     # stage a (study pair source): one generator per run
    meta["bootstrap_rng"] = "one per run (stage a)" if a.pairs_source == "study" else "one per (AOI, arm): gate_pairs.arm_rng"
    long, wide = [], []
    for arm in arms:
        x, nf = GP.pair_table(R[R.arm == arm], P)
        g = rng if a.pairs_source == "study" else GP.arm_rng(seed, meta["aoi_id"], arm)
        s = GP.score_arm(x, g, int(gate["scoring"]["bootstrap"]["draws"]), float(gate["scoring"]["quantities"]["dense_gross_growth"]["dense_min_B1_Mgha"]))
        long += GP.long_rows(s, gate, dict(aoi_id=meta["aoi_id"], engine="fvs", arm=arm, study_arm=STUDY_ARM[arm], fvs_failed=nf,
                                           calibration_domain=dom[arm][0], in_sample=in_sample(arm, P, H)["label"]))
        wide.append(GP.wide_row(st, variant.upper(), arm, s, nf))
        meta.setdefault("in_sample", {})[arm] = in_sample(arm, P, H)
    pd.DataFrame(long).to_csv(out / "gate_pairs_verdicts.csv", index=False)
    pd.DataFrame(wide).to_csv(out / "gate_pairs_wide.csv", index=False)
    meta["holdout_pairs"] = HT["holdout_pairs"]; meta["wall_s"] = round(time.time() - t0, 1)
    (out / "engine_meta.json").write_text(json.dumps(meta, indent=1, default=str))
    print(pd.DataFrame(wide)[["state", "arm", "pairs", "fvs_failed", "ratio_gross", "ratio_mort", "ratio_net", "ratio_dense_gross"]].to_string())


if __name__ == "__main__":
    main()
