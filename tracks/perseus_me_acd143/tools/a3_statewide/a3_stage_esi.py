#!/usr/bin/env python3
# lineage: source tracks/acd143/tools/a3_statewide/a3_stage_esi.py, original md5 960587435eb1cac0cbf42533fe549bc1
# rewritten by reproduce/lineage/rewrite_withheld.py (path roots replaced by PME_* environment variables or expanduser forms); logic otherwise unchanged; see reproduce/lineage/withheld_rewrite.tsv
"""A3: stage the minimal ESI table (PLT_CN, esi; the 6,963 statewide inventory plots) for the Cardinal statewide run and run the
fia-coordinates verification gate on it. Prints counts and md5 only, never a row value."""
import hashlib, re, sys, os
import pandas as pd
P = os.environ.get("PME_HOME", os.path.expanduser("~/perseus_me"))
src = f"{P}/me_state/acd142/restricted/esi_by_pltcn.csv"
inv = f"{P}/me_state/inventory/plots.parquet"
out_dir = os.environ.get("PME_STAGE_DIR", f"{P}/work/a3_esi_stage"); os.makedirs(out_dir, mode=0o700, exist_ok=True)
out = f"{out_dir}/esi_by_pltcn_min.csv"
plots = pd.read_parquet(inv, columns=["CN"]).CN.astype(str).str.strip().unique()
tbl = pd.read_csv(src, dtype={"PLT_CN": str}); input_cols = list(tbl.columns)
tbl["PLT_CN"] = tbl.PLT_CN.str.strip()
o = tbl.loc[tbl.PLT_CN.isin(set(plots)), ["PLT_CN", "esi"]].drop_duplicates("PLT_CN")
print("inventory plots", len(plots), "rows staged", len(o), "esi NA", int(o.esi.isna().sum()), "esi dtype", o.esi.dtype)
# gate 1: coordinate-like names
bad = [c for c in o.columns if re.search(r"lat|lon|coord|easting|northing|^x$|^y$", c.lower())]
if bad: print("ABORT: coordinate-like column", bad); sys.exit(1)
# gate 2: no locator-table column (TRUE.*, FUZZ.*, SUBP, INVYR, ELEV, SLOPE, ASPECT, PLOT_UID) other than the id
loc = {"true.lat", "true.lon", "subp", "invyr", "elev", "slope", "aspect", "plot_uid", "lat", "lon"}
leak = [c for c in o.columns if (c.lower() in loc or c.lower().startswith(("true.", "fuzz."))) and c != "PLT_CN"]
if leak: print("ABORT: locator column", leak); sys.exit(1)
# gate 3: exactly the approved columns, count, unique ids
assert list(o.columns) == ["PLT_CN", "esi"], list(o.columns)
assert len(o) == 6963, len(o)
assert o.PLT_CN.is_unique and pd.api.types.is_float_dtype(o.esi)
o.to_csv(out, index=False); os.chmod(out, 0o600)
print("source columns (names only):", input_cols)
print("GATE PASS; columns", list(o.columns), "rows", len(o), "md5", hashlib.md5(open(out, "rb").read()).hexdigest())
