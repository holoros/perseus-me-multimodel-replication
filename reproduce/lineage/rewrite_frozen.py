#!/usr/bin/env python3
"""Scripted, reviewed staging of the frozen v2.3 scoring and engine stack (reproduce/frozen_stack.tsv) into frozen/ of this repository.
Production code is never retyped: every output is a byte copy of the original with scripted substitutions; files with nothing to replace are copied
unchanged (staged md5 equals original md5). Each rewritten file starts with a lineage header holding the original md5 (JSON cannot carry a comment, so
its lineage is the TSV only). Replaced: server and cluster home or scratch paths (-> PME_* variables or placeholders), the scheduler account line and
log directives of sbatch files, scheduler job ids. Logic is not touched.
The strings to replace are the original server and cluster names; they are read from the environment so that this script itself carries none of them:
  OLD_SERVER_HOME (home path of the source server), OLD_ACCOUNT (cluster user directory name), OLD_ALLOC (cluster allocation code).
usage: OLD_SERVER_HOME=... OLD_ACCOUNT=... OLD_ALLOC=... rewrite_frozen.py SRC_ROOT REPO_DIR
  SRC_ROOT holds the original trees as SRC_ROOT/acd142/... and SRC_ROOT/G/... (the paths of frozen_stack.tsv); REPO_DIR is the repository root.
Writes REPO_DIR/frozen/<tree>/<path> and REPO_DIR/reproduce/lineage/frozen_rewrite.tsv; refuses to overwrite an existing frozen/ tree."""
import hashlib, os, re, sys
from pathlib import Path
HOME, ACCT, ALLOC = os.environ["OLD_SERVER_HOME"], os.environ["OLD_ACCOUNT"], os.environ["OLD_ALLOC"]
SRC, REPO = Path(sys.argv[1]), Path(sys.argv[2]); OUT = REPO / "frozen"
md5 = lambda b: hashlib.md5(b).hexdigest()
CARD = f"/fs/scratch/{ALLOC}/{ACCT}"; MM = CARD + "/mmframe"; UH = f"/users/{ALLOC}/{ACCT}"
E = lambda n: "${PME_%s:?set PME_%s, see config/paths.example.yaml}" % (n, n)          # strict shell form
HOW = "path roots, site names and scheduler ids replaced by PME_* variables or placeholders"
JOBID = re.compile(r"(?<![0-9.])1[0-9]{7}(?![0-9.])")
def pyexp(rest):  # python expression for a literal path below the working tree root
    base = '__import__("os").environ.get("PME_HOME", __import__("os").path.expanduser("~/perseus_me"))'
    return base if not rest else f'({base} + "{rest}")'
SH_RULES = [  # (literal, replacement) in order; shell code lines
    (MM + "/perseus_me_runs/me_state", E("A3_ME_STATE")), (MM + "/core_runs/venv", E("VENV")), (MM + "/", E("CLUSTER_ROOT") + "/"),
    (UH + "/fia_data", E("FIA_ROOT")), (UH + "/cbm_maine/envs/libcbm", E("CBM_VENV")), (UH + "/fia_cem_projections/config", E("CEM_CONFIG")),
    (CARD + "/home_relocated/fia_cem_projections_data", E("CEM_DATA")), (CARD + "/ncasi_gates_20261015/s41/cem/work", E("CEM_WORK")),
    (CARD + "/", E("CLUSTER_SCRATCH") + "/"), (UH + "/", E("CLUSTER_HOME") + "/"),
    (HOME + "/perseus_me", E("HOME")), (HOME + "/jobs", E("JOBS_DIR")), (HOME + "/R/x86_64-pc-linux-gnu-library/4.5", E("R_LIBS_USER"))]
YAML_RULES = [(MM + "/", "$PME_CLUSTER_ROOT/")]   # no braces: the values sit in flow mappings ({path: ..., md5: ...})
PROSE_RULES = [(MM + "/", "<REMOTE_ROOT>/"), (CARD + "/", "<REMOTE_SCRATCH>/"), (UH + "/", "<REMOTE_HOME>/"), (HOME + "/perseus_me", "$PME_HOME")]
def apply(line, rules, cnt):
    for old, new in rules:
        n = line.count(old)
        if n:
            line = line.replace(old, new); k = (re.search(r"PME_([A-Z0-9_]+)", new) or re.search(r"<([A-Z_]+)>", new)).group(1); cnt[k] = cnt.get(k, 0) + n
    return line
def rewrite(rel, raw):
    ext = rel.rsplit(".", 1)[-1]; t = raw.decode("utf-8"); cnt = {}; out = []
    if ext == "json":
        t, n = re.subn(r'("id":\s*)1[0-9]{7}\b', r'\1"<jobid>"', t); return t, {"jobid": n}
    for ln in t.split("\n"):
        o = ln
        if ext == "sbatch" and ln.startswith("#SBATCH --account=" + ALLOC):
            o = '#SBATCH --account=<account>'; cnt["account"] = cnt.get("account", 0) + 1
        elif ext == "sbatch" and ln.startswith("#SBATCH --output=") and (CARD in ln):
            o = "#SBATCH --output=logs/" + ln.rsplit("/", 1)[1]; cnt["output"] = cnt.get("output", 0) + 1
        elif ext in ("sh", "sbatch"):
            if ln.lstrip().startswith("#"): o = apply(ln, PROSE_RULES, cnt)
            elif rel.endswith("r1_bakuzis.sh") and ('"' + HOME + "/perseus_me") in ln:   # python heredoc inside the shell file: no shell expansion there
                o = re.sub(r'"' + re.escape(HOME) + r'/perseus_me([^"]*)"', lambda m: (cnt.__setitem__("pyliteral", cnt.get("pyliteral", 0) + 1) or pyexp(m.group(1))), ln)
            else: o = apply(ln, SH_RULES, cnt)
        elif ext in ("yaml", "yml"):
            o = apply(ln, YAML_RULES, cnt)
        elif ext == "py":
            o = re.sub(r'"' + re.escape(HOME) + r'/perseus_me([^"]*)"', lambda m: (cnt.__setitem__("pyliteral", cnt.get("pyliteral", 0) + 1) or pyexp(m.group(1))), ln)
            o = apply(o, PROSE_RULES, cnt)
        else:   # R, md and anything else: comment or prose
            o = apply(ln, PROSE_RULES, cnt)
        out.append(o)
    t = "\n".join(out); t, n = JOBID.subn("<jobid>", t)
    if n: cnt["jobid"] = n
    return t, cnt
def header(rel, om, ext, extra):
    hl = [f"lineage: source {rel}, original md5 {om}", f"{HOW} by reproduce/lineage/rewrite_frozen.py; logic otherwise unchanged; see reproduce/lineage/frozen_rewrite.tsv"] + extra
    return hl
rows = []; OUT.mkdir(parents=True, exist_ok=False)
for ln in (REPO / "reproduce/frozen_stack.tsv").read_text().split("\n"):
    if not ln or ln.startswith("#") or ln.startswith("tree\t"): continue
    tree, rel, om, _ = ln.split("\t"); raw = (SRC / tree / rel).read_bytes(); assert md5(raw) == om, (tree, rel, "source md5 differs from frozen_stack.tsv")
    ext = rel.rsplit(".", 1)[-1]; t, cnt = rewrite(rel, raw); new = t.encode("utf-8")
    if new == raw: staged, status, summary = raw, "unchanged", ""
    else:
        if ext == "json": data = new
        else:
            extra = ["submit with sbatch --account=\"$PME_SBATCH_ACCOUNT\" (the account line is a placeholder); logs go to ./logs/"] if ext == "sbatch" else []
            hl = header(rel, om, ext, extra)
            if ext == "md": data = (f"<!-- {hl[0]}; {hl[1]} -->\n").encode() + new
            else:
                tt = new.decode("utf-8"); block = "\n".join("# " + x for x in hl) + "\n"
                if tt.startswith("#!"): a, b = tt.split("\n", 1); tt = a + "\n" + block + b
                else: tt = block + tt
                data = tt.encode("utf-8")
        staged, status, summary = data, "rewritten", ", ".join(f"{k}:{v}" for k, v in sorted(cnt.items()))
    p = OUT / tree / rel; p.parent.mkdir(parents=True, exist_ok=True); p.write_bytes(staged)
    rows.append((tree, rel, om, md5(staged), status, summary))
    if status == "rewritten": print(f"REWRITTEN {tree}/{rel}  {summary}")
(REPO / "reproduce/lineage/frozen_rewrite.tsv").write_text("tree\tpath\toriginal_md5\tstaged_md5\tstatus\tsubstitutions\n" + "\n".join("\t".join(r) for r in rows) + "\n")
print(f"files {len(rows)}  rewritten {sum(r[4]=='rewritten' for r in rows)}  unchanged {sum(r[4]=='unchanged' for r in rows)}")
