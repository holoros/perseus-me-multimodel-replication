# lineage: source tracks/acd143/tools/a3_statewide/acd_engine.py, original md5 680d2ad772de9295b885ba2f815ebf28
# rewritten by reproduce/lineage/rewrite_withheld.py (path roots replaced by PME_* environment variables or expanduser forms); logic otherwise unchanged; see reproduce/lineage/withheld_rewrite.tsv
"""PERSEUS-ME acd143 A3: AcadianGY 12.5.1 + 14.3 switches (arm A0) projector for the tree list engine core (run_treelist143.py).

Copy of engines/acd141/acd_engine.py of the T5 rerun repo (b92c437) with: the species table imported unchanged from the repo
file, per stand csi / esi / sdib / eco passed to the chunk (stands.csv), the chunk runner acd143_state_chunk.R (thin.year active,
deviation D13), a per chunk audit copy. Same record tables returned to tlcore (rid, origin, spcd, S, C, D, H, k = 0..10).
"""
import importlib.util, os, shutil, subprocess, tempfile
from pathlib import Path
import numpy as np
import pandas as pd

REPO = Path(os.environ["PME_FROZEN_REPO"])
_spec = importlib.util.spec_from_file_location("acd141_engine_ref", REPO / "engines" / "acd141" / "acd_engine.py")
_ref = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(_ref)
HA, AGY, SPCD2ACD = _ref.HA, _ref.AGY, _ref.SPCD2ACD
acd_species, acd_to_spcd = _ref.acd_species, _ref.acd_to_spcd


def project_chunk(job):
    """returns {stand_id: dict(ok, note, tabs {mid: [DataFrame k=0..10]})}"""
    work = tempfile.mkdtemp(prefix="acd143_", dir=job["scratch"])
    res = {}
    try:
        tr, sd, sc = [], [], []
        for s in job["stands"]:
            sid = s["stand_id"]
            for j in range(len(s["dia"])):
                tr.append(dict(stand_id=sid, tree=j + 1, sp=acd_species(s["spcd"][j]), dbh=s["dia"][j] * 2.54,
                               ht=s["ht"][j] * 0.3048 if s["ht"][j] > 0 else np.nan, expf=s["tpa"][j] * HA))
            sd.append(dict(stand_id=sid, csi=s["csi"], elev_m=s["elev_m"], esi=s.get("esi", np.nan), sdib=s.get("sdib", np.nan),
                           eco=s.get("eco", "")))
            for m in job["mgmt"]:
                e = job["sched"][sid][m]
                if e["entries"]:
                    for o in e["entries"]:
                        sc.append(dict(stand_id=sid, mgmt=m, offset=o, fraction=e["fraction"]))
        p = {k: os.path.join(work, f"{k}.csv") for k in ("trees", "stands", "sched", "out")}
        pd.DataFrame(tr).to_csv(p["trees"], index=False); pd.DataFrame(sd).to_csv(p["stands"], index=False)
        pd.DataFrame(sc, columns=["stand_id", "mgmt", "offset", "fraction"]).to_csv(p["sched"], index=False)
        r = subprocess.run(["Rscript", job["chunk_r"], job["repo"], p["trees"], p["stands"], p["sched"], p["out"]],
                           capture_output=True, text=True, timeout=4 * 3600)
        if not os.path.exists(p["out"]) or os.path.getsize(p["out"]) < 5:
            for s in job["stands"]:
                res[s["stand_id"]] = dict(ok=False, note=f"R rc {r.returncode}: {r.stderr[-160:]}", tabs=None)
            return res
        for suf in (".audit.csv", ".cutlog.csv", ".fail.csv"):   # per chunk copies (no coordinates; stand id keyed)
            if job.get("audit_dir") and os.path.exists(p["out"] + suf):
                shutil.copy(p["out"] + suf, os.path.join(job["audit_dir"], f"chunk{job['idx']:04d}{suf}"))
        O = pd.read_csv(p["out"], dtype={"stand_id": str})
        Fl = pd.read_csv(p["out"] + ".fail.csv", dtype={"stand_id": str})
        fails = dict(zip(Fl.stand_id, Fl.note))
        for s in job["stands"]:
            sid = s["stand_id"]
            if sid in fails:
                res[sid] = dict(ok=False, note=f"R error: {fails[sid]}", tabs=None); continue
            o = O[O.stand_id == sid]; m = len(s["dia"])
            if o.empty:
                res[sid] = dict(ok=False, note="no output rows", tabs=None); continue
            tabs = {}
            for mid in job["mgmt"]:
                tl = []
                for k in range(11):
                    x = o[(o.mgmt == mid) & (o.k == k)]
                    if x.empty:
                        x = o[(o.mgmt == "no_harvest") & (o.k == k)]
                    org = np.where(x.tree.values <= m, x.tree.values - 1, -1)
                    spc = np.where(org >= 0, s["spcd"][np.maximum(org, 0)], [acd_to_spcd(c) for c in x.sp.values])
                    tl.append(pd.DataFrame(dict(rid=x.tree.astype(str).values, origin=org, spcd=spc, S=x.expf.values,
                                                C=x.cut.values, D=x.dbh.values, H=x.ht.values)))
                tabs[mid] = tl
            bad = int(sum(t.H.isna().sum() + t.D.isna().sum() for tl in tabs.values() for t in tl))
            res[sid] = dict(ok=bad == 0, note="" if bad == 0 else f"{bad} records with missing DBH or height", tabs=tabs if bad == 0 else None)
    except Exception as e:  # recorded, never silent
        for s in job["stands"]:
            res.setdefault(s["stand_id"], dict(ok=False, note=f"error {type(e).__name__}: {e}"[:200], tabs=None))
    finally:
        shutil.rmtree(work, ignore_errors=True)
    return res
