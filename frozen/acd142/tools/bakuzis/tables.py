#!/usr/bin/env python3
"""Markdown tables for docs/PERSEUS_ME_BAKUZIS_RESULTS.md from the release files (no number is typed by hand)."""
import sys
from pathlib import Path
import pandas as pd

D = Path(sys.argv[1])
S = pd.read_csv(D / "engine_summary.csv"); C = pd.read_csv(D / "bakuzis_scores.csv"); G = pd.read_csv(D / "bakuzis_groups.csv")


def md(df):
    cols = list(df.columns)
    return "\n".join(["| " + " | ".join(cols) + " |", "|" + ":-|" * len(cols)] +
                     ["| " + " | ".join("" if pd.isna(v) else str(v) for v in r) + " |" for r in df.itertuples(index=False)])


print("## Engine summary\n"); print(md(S.drop(columns="driver_note")))
print("\n## Relation by engine (evaluated / not evaluated / flagged)\n")
C["cell"] = C.groups_evaluated.astype(str) + " / " + C.groups_not_evaluated.astype(str) + " / " + C.groups_flagged.astype(str)
C["ea"] = C.engine + " " + C.arm
print(md(C.pivot(index="relation", columns="ea", values="cell").reset_index()))
print("\n## Key metrics\n"); print(md(C[["engine", "arm", "relation", "pass_share_of_evaluated", "key_metric"]]))
print("\n## Flags by relation and forest type (tree list engines and cem)\n")
F = G[G.st == "FLAG"].copy(); F["type"] = F.group.str.split("|").str[0]
print(md(F.groupby(["engine", "arm", "relation", "type"]).size().rename("flagged").reset_index()))
if (D / "checker_vs_scorer.csv").exists():
    K = pd.read_csv(D / "checker_vs_scorer.csv")
    print("\n## Checker against scorer (groups the scorer evaluated)\n")
    print(md(K.groupby(["engine", "arm", "id"]).agree.agg(["sum", "size"]).reset_index().rename(columns={"sum": "agree", "size": "compared"})))
    print("\n### Disagreements\n"); print(md(K[~K.agree.astype(bool)]))
