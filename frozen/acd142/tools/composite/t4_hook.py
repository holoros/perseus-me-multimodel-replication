"""PERSEUS-ME composite T7: opt in hook for the T4 scorer (tools/score/score.py --dump-draws PATH).

Called once inside score.main after the component table is built. Saves the point value and the 1,000 bootstrap draws of
every component S (comp_tab) and computes the bau_fia_matched C4 (2050 index against the FIA 2004 to 2024 trend) on the same
plot multiplicities (bd1) and FIA trend draws (IF) that T4 used for its C4. Draws no random numbers, writes no T4 output.
Writes PATH (npz, aggregates and draws only) and PATH with suffix _bfm_by_domain.csv (aggregate index by domain).
"""
from pathlib import Path
import numpy as np
import pandas as pd


def dump(path, L, dom_matrix):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    B, K, R, bd1, dom, domains, IF, aw = L["B"], L["K"], L["R"], L["bd1"], L["dom"], L["domains"], L["IF"], L["aw"]
    ln, wmean, label = L["ln"], L["wmean"], L["label"]
    out = {"aw": np.asarray(aw), "IF2050_pt": IF[2050][0], "IF2050_bt": IF[2050][1], "domains": np.array(domains)}
    for (eng, arm, c, var), (s_pt, s_bt, n_pt, n_bt, by_dom) in L["comp_tab"].items():
        k = f"S|{eng}|{arm}|{c}|{var}"
        out[k + "|pt"] = np.array([s_pt]); out[k + "|bt"] = np.asarray(s_bt, float); out[k + "|by_domain"] = np.array([bool(by_dom)])
    P = R / "rerun/plot_values"
    pv = {("fvs", a): P / "fvs_bau_fia_matched_c1" / f"fvs__{a}__bau_fia_matched.parquet"
          for a in ("default", "fvsmodern_bayes", "study_recal", "acd_default")}
    pv[("acd141", "acd_v141")] = P / "acd141_c1/acd141__acd_v141__bau_fia_matched.parquet"
    pv[("osm", "segmented")] = P / "osm_c1/osm__segmented__bau_fia_matched.parquet"
    pv[("cem", "engine_seeded_v2")] = P / "cem/cem__engine_seeded_v2__bau_fia_matched.csv.gz"
    pv.update(getattr(L["a"], "mpi2_pv", None) or {})   # MPI v2 new rows (tools/mpi2/ext.py); empty otherwise
    rows = []
    for (eng, arm), f in pv.items():
        X = pd.read_parquet(f) if str(f).endswith("parquet") else pd.read_csv(f, dtype={"PLT_CN": str})
        X["PLT_CN"] = X.PLT_CN.astype(str); X = X.set_index("PLT_CN")
        T = {y: (bd1.point(dom_matrix(bd1, X[str(y)], dom, domains)), bd1.boot(dom_matrix(bd1, X[str(y)], dom, domains))) for y in (2025, 2050)}
        i_pt = T[2050][0] / T[2025][0]; i_bt = T[2050][1] / T[2025][1]
        e_pt = ln(i_pt, IF[2050][0]); e_bt = ln(i_bt, IF[2050][1])
        s_pt = float(wmean(np.abs(e_pt[:K])[None][None], True)[0]); s_bt = wmean(np.abs(e_bt[:, :K])[:, None], True)
        k = f"S|{eng}|{arm}|C4bfm|primary"
        out[k + "|pt"] = np.array([s_pt]); out[k + "|bt"] = np.asarray(s_bt, float); out[k + "|by_domain"] = np.array([True])
        out[f"E|{eng}|{arm}|C4bfm"] = e_pt[:K]
        lo, hi = np.percentile(i_bt, [2.5, 97.5], axis=0)
        for j, d in enumerate(domains + ["statewide"]):
            rows.append(dict(engine=eng, arm=arm, scenario="bau_fia_matched", domain=d, domain_label=label.get(d, d), year=2050,
                             index_model=i_pt[j], index_lo95=lo[j], index_hi95=hi[j], index_fia_trend=IF[2050][0][j], e=e_pt[j],
                             area_weight=aw[j] if j < K else 1.0,
                             source=str(f.parent).replace(str(R) + "/", "") + " (restricted per plot)"))
    tr = pd.read_csv(R / "rerun/release/trajectory_all.csv")
    for eng, arm in (("landis", "registered_tables"), ("cbm_gated", "FVS_FIAW_NEW"), ("cbm_af", "papa2023")):
        t = tr[(tr.engine == eng) & (tr.arm == arm) & (tr.scenario == "bau_fia_matched")].set_index("year").ag_live_TgC
        i = float(t[2050] / t[2025])
        e_pt = float(ln(i, IF[2050][0][K])); e_bt = ln(i, IF[2050][1][:, K])
        k = f"S|{eng}|{arm}|C4bfm|primary"
        out[k + "|pt"] = np.array([abs(e_pt)]); out[k + "|bt"] = np.abs(np.asarray(e_bt, float)); out[k + "|by_domain"] = np.array([False])
        out[f"E|{eng}|{arm}|C4bfm"] = np.array([e_pt])
        rows.append(dict(engine=eng, arm=arm, scenario="bau_fia_matched", domain="statewide", domain_label="statewide", year=2050,
                         index_model=i, index_lo95=np.nan, index_hi95=np.nan, index_fia_trend=IF[2050][0][K], e=e_pt, area_weight=1.0,
                         source="rerun/release/trajectory_all.csv (Tg C)"))
    np.savez(path, **out)
    pd.DataFrame(rows).to_csv(str(path).replace(".npz", "_bfm_by_domain.csv"), index=False, float_format="%.6g")
