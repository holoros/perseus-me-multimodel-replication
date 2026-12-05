#!/usr/bin/env python3
"""Stage the four md5 pinned frozen_repo files (holoros/multimodel-carbon at b92c437, a private repository) into frozen/t5_rerun/ of this repository.
Same substitution code as rewrite_frozen.py (it is loaded from that file, not retyped), same lineage table. Original md5 values are read from
reproduce/data_contract.yaml (root frozen_repo) and checked against SRC_ROOT before anything is written. A file with nothing to replace is copied unchanged
(staged md5 equals original md5, no header, so the md5 pinned in the data contract stays valid); a file that needed a substitution would get the lineage header.
Appends one row per file (tree t5_rerun) to reproduce/lineage/frozen_rewrite.tsv. Note: rewrite_frozen.py rewrites that whole table from frozen_stack.tsv; run this script after it.
usage: OLD_SERVER_HOME=... OLD_ACCOUNT=... OLD_ALLOC=... stage_t5.py SRC_ROOT REPO_DIR
  SRC_ROOT holds engines/treelist/..., engines/acd141/..., config/scenarios/... of the private repository at b92c437."""
import hashlib, sys, yaml
from pathlib import Path
src = Path(__file__).with_name("rewrite_frozen.py").read_text()
ns = {"__name__": "rewrite_defs"}; exec(compile(src.split("rows = []; OUT.mkdir")[0], "rewrite_frozen.py", "exec"), ns)   # definitions only, no staging loop
rewrite, header, md5, SRC, REPO = ns["rewrite"], ns["header"], ns["md5"], ns["SRC"], ns["REPO"]
OUT = REPO / "frozen" / "t5_rerun"; TSV = REPO / "reproduce/lineage/frozen_rewrite.tsv"
items = [(i["path"], i["md5"]) for i in yaml.safe_load((REPO / "reproduce/data_contract.yaml").read_text())["inputs"] if i.get("root") == "frozen_repo"]
assert len(items) == 4 and not OUT.exists() and "t5_rerun" not in TSV.read_text()
rows = []
for rel, om in items:
    raw = (SRC / rel).read_bytes(); assert md5(raw) == om, (rel, "source md5 differs from data_contract.yaml")
    ext = rel.rsplit(".", 1)[-1]; t, cnt = rewrite(rel, raw); new = t.encode("utf-8")
    if new == raw: staged, status, summary = raw, "unchanged", ""
    else:
        hl = header(rel, om, ext, []); tt = new.decode("utf-8"); tt = "\n".join("# " + x for x in hl) + "\n" + tt
        staged, status, summary = tt.encode("utf-8"), "rewritten", ", ".join(f"{k}:{v}" for k, v in sorted(cnt.items()))
    p = OUT / rel; p.parent.mkdir(parents=True, exist_ok=True); p.write_bytes(staged); rows.append(("t5_rerun", rel, om, md5(staged), status, summary))
with open(TSV, "a") as f: f.write("\n".join("\t".join(r) for r in rows) + "\n")
print("t5_rerun files", len(rows), "unchanged", sum(r[4] == "unchanged" for r in rows), "rewritten", sum(r[4] == "rewritten" for r in rows))
