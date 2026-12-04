#!/usr/bin/env python3
"""Scripted, reviewed rewrite of the previously withheld PERSEUS-ME ACD 14.3 files, and of the few already published files that still held a server
home path, into path-parameterised and scrubbed versions. Production code is never retyped: originals are byte copies, each literal rule must hit exactly
its expected count, and each rewritten file starts with a lineage header holding the original md5.
The strings to replace are the original server and cluster names; they are read from the environment so that this script itself carries none of them:
  OLD_SERVER_HOME (the home path of the source server), OLD_ACCOUNT and OLD_ALLOC (cluster account and allocation names).
usage: OLD_SERVER_HOME=... OLD_ACCOUNT=... OLD_ALLOC=... rewrite_withheld.py ORIG_WITHHELD_DIR PR_STAGE_DIR REPO_DIR"""
import hashlib, json, os, re, sys
from pathlib import Path
HOME, ACCT, ALLOC = os.environ["OLD_SERVER_HOME"], os.environ["OLD_ACCOUNT"], os.environ["OLD_ALLOC"]
O, S, RP = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]); R = RP / "tracks/perseus_me_acd143"
md5 = lambda b: hashlib.md5(b).hexdigest()
CARD = f"/fs/scratch/{ALLOC}/{ACCT}/mmframe"; FROZEN = f'Path("{CARD}/t5_rerun")'
HOW = "path roots replaced by PME_* environment variables or expanduser forms"
LIT = {  # source path -> (dest path, comment prefix, [(old, new, count)])
 "tools/a3_statewide/a143_run.sh": ("tools/a3_statewide/a143_run.sh", "#", [
   (f"A={CARD}/a2_acd143", 'A=${PME_A3_WORK:?set PME_A3_WORK, see config/paths.example.yaml}', 1),
   (f"RS={CARD}/perseus_me_runs/me_state", 'RS=${PME_A3_ME_STATE:?set PME_A3_ME_STATE, see config/paths.example.yaml}', 1),
   (f"REPO={CARD}/t5_rerun", 'REPO=${PME_FROZEN_REPO:?set PME_FROZEN_REPO, see config/paths.example.yaml}', 1),
   ("module purge; module load gcc/12.3.0; module load gdal/3.7.3 geos/3.12.0 proj/9.2.1; module load R/4.5.2",
    'eval "${PME_MODULE_SETUP:-:}"   # site module setup (the OSC Cardinal module lines are in reproduce/ENVIRONMENT.md)', 1),
   (f"source {CARD}/core_runs/venv/bin/activate", 'source "${PME_VENV:?set PME_VENV, see config/paths.example.yaml}/bin/activate"', 1),
   ("--host profiles/cardinal/host.yaml", "--host profiles/${PME_HOST_PROFILE:-cardinal}/host.yaml", 1)]),
 "tools/a3_statewide/acd_engine.py": ("tools/a3_statewide/acd_engine.py", "#", [(FROZEN, 'Path(os.environ["PME_FROZEN_REPO"])', 1)]),
 "tools/a3_statewide/mk143.py": ("tools/a3_statewide/mk143.py", "#", [(FROZEN, 'Path(os.environ["PME_FROZEN_REPO"])', 1)]),
 "tools/a3_statewide/run_treelist143.py": ("tools/a3_statewide/run_treelist143.py", "#", [(FROZEN, 'Path(os.environ["PME_FROZEN_REPO"])', 1)]),
 "tools/a3_statewide/run_treelist143.diff": ("tools/a3_statewide/run_treelist143.diff", None, [(FROZEN, 'Path(os.environ["PME_FROZEN_REPO"])', 1)]),
 "tools/a3_statewide/verify_full.py": ("tools/a3_statewide/verify_full.py", "#", [(f'A = "{CARD}/a2_acd143"', 'A = os.environ["PME_A3_WORK"]', 1)]),
 "tools/a3_statewide/engine143.yaml": ("tools/a3_statewide/engine143.yaml", "#", [
   (f"path: {CARD}/a2_acd143/engine/AcadianGY.R", "path: ${PME_A3_WORK}/engine/AcadianGY.R", 1),
   (f"path: {CARD}/a2_acd143/code/acd143_state_chunk.R", "path: ${PME_A3_WORK}/code/acd143_state_chunk.R", 1)]),
 "run/h1_cfg.yaml": ("run/h1_cfg.yaml.tmpl", "#", [
   (f"fia_root: {HOME}/fia_data", "fia_root: ${PME_FIA_ROOT}", 1),
   (f"run_root: {HOME}/perseus_me/me_state/hindcast_all", "run_root: ${PME_HOME}/me_state/hindcast_all", 1),
   (f"t3_release: {HOME}/perseus_me/me_state/hindcast/release", "t3_release: ${PME_HOME}/me_state/hindcast/release", 1),
   (f"t3_values: {HOME}/perseus_me/me_state/hindcast/restricted/values", "t3_values: ${PME_HOME}/me_state/hindcast/restricted/values", 1)]),
}
ESI = [('P = os.path.expanduser("~/perseus_me")', 'P = os.environ.get("PME_HOME", os.path.expanduser("~/perseus_me"))', 1),
       ('out_dir = os.path.expanduser("~/jobs/a3_esi_stage")', 'out_dir = os.environ.get("PME_STAGE_DIR", f"{P}/work/a3_esi_stage")', 1)]
LIT["tools/a3_stage_esi.py"] = ("tools/a3_stage_esi.py", "#", ESI); LIT["tools/a3_statewide/a3_stage_esi.py"] = ("tools/a3_statewide/a3_stage_esi.py", "#", ESI)
PROSE = [(re.escape(CARD) + "/", "<REMOTE_ROOT>/"), (re.escape(f"/fs/scratch/{ALLOC}/{ACCT}/") , "<REMOTE_SCRATCH>/"), (re.escape(f"/users/{ALLOC}/{ACCT}/"), "<REMOTE_HOME>/"),
         (rf"\bAccount {ACCT}, allocation {ALLOC}\b", "Account <hpc-user>, allocation <allocation>"), (rf"\b{ACCT}\b", "<hpc-user>"), (rf"\b{ALLOC}\b", "<allocation>"),
         (r"(?<![0-9A-Za-z.,])1[0-9]{7}(?![0-9A-Za-z,.])", "<jobid>")]
DOC = {"AMENDMENT_A1_nhvt_20261203.md": "docs/AMENDMENT_A1_nhvt_20261203.md", "AMENDMENT_A3_statewide_cardinal_20261203.md": "docs/AMENDMENT_A3_statewide_cardinal_20261203.md"}
# already published files (PR content) with a server home path: regex to expanduser form
HP = re.compile(r'"' + re.escape(HOME) + r'/perseus_me([^"\']*)"'); HPS = re.compile(r"'" + re.escape(HOME) + r"/perseus_me([^'\"]*)'")
PUB = {"ensfw/imf2tools/imf2_lib.py": "py", "ensfw/tools/assemble_ens.py": "py", "ensfw/tools/ens_mkcfg.py": "py", "ensfw/tools/ens_p3.py": "py", "ensfw/tools/ens_stage1.py": "py",
       "run/mkcfg_c5.py": "py", "tools/a143_second.R": "R"}
def put(rel, data): p = R / rel; p.parent.mkdir(parents=True, exist_ok=True); p.write_bytes(data)
def with_header(t, hl, pre):
    if pre is None: return "# " + hl[0] + "\n" + t
    if t.startswith("#!"): a, b = t.split("\n", 1); return a + "\n" + "\n".join(f"# {x}" for x in hl) + "\n" + b
    return "\n".join(f"# {x}" for x in hl) + "\n" + t
rows = []; counts = {}
for src, (dst, pre, rules) in LIT.items():
    b = (O / src).read_bytes(); t = b.decode()
    for old, new, n in rules:
        assert t.count(old) == n, (src, old[:30], t.count(old)); t = t.replace(old, new)
    om = md5(b); hl = [f"lineage: source tracks/acd143/{src}, original md5 {om}", f"rewritten by reproduce/lineage/rewrite_withheld.py ({HOW}); logic otherwise unchanged; see reproduce/lineage/withheld_rewrite.tsv"]
    t = with_header(t, hl, pre); put(dst, t.encode()); rows.append((src, dst, om, md5(t.encode()), "withheld"))
for src, dst in DOC.items():
    b = (O / src).read_bytes(); t = b.decode(); om = md5(b); cnt = {}
    for pat, rep in PROSE: t, n = re.subn(pat, rep, t); cnt[rep] = cnt.get(rep, 0) + n
    counts[src] = cnt
    t = f"<!-- lineage: source tracks/acd143/{src}, original md5 {om}; scrubbed by reproduce/lineage/rewrite_withheld.py (cluster paths, account and allocation names, scheduler job ids replaced by placeholders); no numbers or findings changed -->\n" + t
    put(dst, t.encode()); nm = md5(t.encode()); rows.append((src, dst, om, nm, "withheld"))
    ob = (O / (src[:-3] + ".md5")).read_bytes(); line = f"{nm}  {Path(dst).name}\n".encode()
    put(dst[:-3] + ".md5", line); rows.append((src[:-3] + ".md5", dst[:-3] + ".md5", md5(ob), md5(line), "withheld"))
for rel, kind in PUB.items():
    b = (S / "tracks/perseus_me_acd143" / rel).read_bytes(); t = b.decode(); om = md5(b); n = 0
    if kind == "py":
        t, n1 = HP.subn(lambda m: f'__import__("os").path.expanduser("~/perseus_me{m.group(1)}")', t); t, n2 = HPS.subn(lambda m: f'__import__("os").path.expanduser("~/perseus_me{m.group(1)}")', t); n = n1 + n2
    else:
        t, n = re.subn(r'"' + re.escape(HOME) + r'/perseus_me([^"]*)"', lambda m: f'path.expand("~/perseus_me{m.group(1)}")', t)
    assert n >= 1 and HOME not in t, (rel, n)
    hl = [f"lineage: file as published in PR 2 or 3, original md5 {om}", f"{HOW}: {n} literal path(s) now resolve through the home directory (~/perseus_me); logic otherwise unchanged; see reproduce/lineage/withheld_rewrite.tsv"]
    t = with_header(t, hl, "#"); put(rel, t.encode()); rows.append((rel, rel, om, md5(t.encode()), "published_homepath"))
(RP / "reproduce/lineage/withheld_rewrite.tsv").write_text("source\trepo_path\toriginal_md5\trewritten_md5\tgroup\n" + "\n".join("\t".join(r) for r in rows) + "\n")
print("\n".join("\t".join(r) for r in rows)); print(json.dumps(counts, indent=1))
