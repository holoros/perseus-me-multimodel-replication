"""R0.4 tag checks (A2): share of matched survivors with same species and DBH2 >= DBH1 - 1.27 cm; duplicate links; match rate."""
import json, sqlite3
from pathlib import Path
import numpy as np, pandas as pd
R = Path.home() / "perseus_me/me_state/acd142"; res = {}
def summ(m, sp1, sp2, d1, d2):
    ok = (m[sp1] == m[sp2]) & (m[d2] >= m[d1] - 1.27)
    return dict(matched=int(len(m)), same_species=round(float((m[sp1] == m[sp2]).mean()), 4), all_checks=round(float(ok.mean()), 4), pass_98=bool(ok.mean() >= 0.98))
# QC field tags (pass28qc frames): TREE is the field tag within STAND
q = Path.home() / "jobs/v142p14/in/pass28qc"
a = pd.read_csv(q / "bench_gyr_qc_c_tree_init.csv"); b = pd.read_csv(q / "bench_gyr_qc_c_tree_t2.csv")
dup = int(b.duplicated(["STAND", "PLOT", "TREE"]).sum()) + int(a.duplicated(["STAND", "PLOT", "TREE"]).sum())
m = a.merge(b, on=["STAND", "PLOT", "TREE"], suffixes=("1", "2"))
res["QC_fieldtag_qc_c"] = dict(summ(m, "SP1", "SP2", "DBH1", "DBH2"), t1_trees=len(a), match_rate_t1=round(len(m) / len(a), 4), duplicate_keys=dup)
# NB MAGPlot p14 extract: tree_num within plot_id across meas_num 0 -> 1
n = pd.read_csv(Path.home() / "jobs/v142p14/in/magp/p14_magp_nb_trees_DATA_2026-09-26.csv")
n0, n1 = n[n.meas_num == n.meas_num.min()], n[n.meas_num == n.meas_num.max()]
dup = int(n0.duplicated(["plot_id", "tree_num"]).sum() + n1.duplicated(["plot_id", "tree_num"]).sum())
m = n0.merge(n1, on=["plot_id", "tree_num"], suffixes=("1", "2")); m = m[m.tree_status2.astype(str).str.upper().str.startswith("L")]
res["NB_magplot_p14"] = dict(summ(m, "species_gs1", "species_gs2", "dbh1", "dbh2"), t1_trees=len(n0), duplicate_keys=dup,
                             meas_nums=sorted(n.meas_num.unique().tolist()))
# NS and NS_LONG in the pass28 standardized SQLite: Tree within PlotID across consecutive visits
con = sqlite3.connect(f"file:{Path.home()}/jobs/v142p29/in/pass28/db/ALL_Standardized_pass28.sqlite?mode=ro", uri=True)
for dsn in ("NS", "NS_LONG", "NB", "QC"):
    d = con.execute("select Dataset from S_Datasets where Name=?", (dsn,)).fetchone()[0]
    v = pd.read_sql("select VisitID, PlotID, YR from S_Visits where Dataset=?", con, params=(d,)).sort_values(["PlotID", "YR"])
    v["nextV"] = v.groupby("PlotID").VisitID.shift(-1); pr = v.dropna(subset=["nextV"])
    if len(pr) > 20000: pr = pr.sample(20000, random_state=20261107)
    t = pd.read_sql("select VisitID, Tree, SpeciesCD, DBH, Status from S_Trees where Dataset=?", con, params=(d,))
    t1 = t.merge(pr[["VisitID", "nextV"]], on="VisitID"); t2 = t.rename(columns={"VisitID": "nextV"})
    m = t1.merge(t2, on=["nextV", "Tree"], suffixes=("1", "2")); m = m[(m.Status1.between(1, 9)) & (m.Status2.between(1, 9))]
    res[f"{dsn}_pass28_sqlite_Tree"] = dict(summ(m, "SpeciesCD1", "SpeciesCD2", "DBH1", "DBH2"), visit_pairs=len(pr))
(R / "release/r0_tagcheck.json").write_text(json.dumps(res, indent=1)); print(json.dumps(res, indent=1))
