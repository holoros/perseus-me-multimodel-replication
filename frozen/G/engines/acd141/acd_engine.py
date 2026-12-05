"""AcadianGY 14.1 (FVS-ACD 14.1, the R release of holoros/fvs-acd main) projector for the tree list engine core.

Calls engines/acd141/acd141_chunk.R on a chunk of stands (Rscript; R 4.5.2 with dplyr) and turns its snapshots into the
record tables of engines/treelist/tlcore.py. Inputs per stand (docs/PERSEUS_ME_ENGINES_ADDENDUM.md):
  species   FIA SPCD to the 14.1 two letter code by the reverse of the AGY2SPCD table of the October 2026 benchmark runner
            (runner_p45_fb.R line 180), restricted to the codes the 14.1 user guide lists (125 -> RN, 541 -> WA, 761 -> PR);
            anything else to OS (SPCD < 300) or OH, as the guide prescribes
  dbh, ht   FIA DIA x 2.54 cm, HT x 0.3048 m (missing heights predicted by the engine)
  hcb, cr   NA: predicted by the engine
  expf      condition density TPA_UNADJ / CONDPROP_UNADJ x 2.4710538 trees ha-1 (what FVS sees), plot 1
  stand     csi 14 m (the benchmark's value where no ESI was available; no ESI at plots without coordinates), esi NA,
            elev FIA ELEV x 0.3048 m (AOI median where missing), region ME, stand.managed from FIA TRTCD1-3 = 10
"""
import os, shutil, subprocess, tempfile
from pathlib import Path
import numpy as np
import pandas as pd

HA = 2.4710538
AGY = dict(BF=12, RS=97, BS=95, WS=94, NS=91, WP=129, RN=125, JP=105, EH=261, WC=241, TA=71, RM=316, SM=318, YB=371, PB=375,
           GB=379, QA=746, BT=743, BP=741, EC=742, AB=531, WA=541, BA=543, GA=544, RO=833, BC=762, PR=761, ST=315, HH=701, SB=372,
           RB=370)
GUIDE = set("AB AS BA BC BF BP BS BT EC EH GA GB HH JP NS OH OS PB PC PR QA RB RM RN RO RS SB SM ST TA WA WC WP WS YB".split())
SPCD2ACD = {v: k for k, v in AGY.items()}
assert set(SPCD2ACD.values()) <= GUIDE


def acd_species(spcd):
    s = SPCD2ACD.get(int(spcd))
    return s if s else ("OS" if spcd < 300 else "OH")


def acd_to_spcd(code):
    """recruit species to an SPCD for the emulator (benchmark AGY2SPCD: PC 761, AS 541, OS 299 softwood, others 998)"""
    c = str(code).strip().upper()
    return AGY.get(c, {"PC": 761, "AS": 541, "OS": 299}.get(c, 998))


def project_chunk(job):
    """returns {stand_id: dict(ok, note, tabs {mid: [DataFrame k=0..10]})}"""
    work = tempfile.mkdtemp(prefix="acd_", dir=job["scratch"])
    res = {}
    try:
        tr, sd, sc = [], [], []
        for s in job["stands"]:
            sid = s["stand_id"]
            for j in range(len(s["dia"])):
                tr.append(dict(stand_id=sid, tree=j + 1, sp=acd_species(s["spcd"][j]), dbh=s["dia"][j] * 2.54,
                               ht=s["ht"][j] * 0.3048 if s["ht"][j] > 0 else np.nan, expf=s["tpa"][j] * HA))
            sd.append(dict(stand_id=sid, csi=s.get("csi", job["csi"]), elev_m=s["elev_m"], managed0=bool(s["managed0"]),
                           tst0=s.get("tst0", np.nan)))   # per stand csi and tst0: track C fix C1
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
