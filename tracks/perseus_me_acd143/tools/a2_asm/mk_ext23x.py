#!/usr/bin/env python3
"""A3/A2 assembly shim, step 1: build ext23x.py from the frozen tools/mpi23/ext23.py (acd142 tree, md5 0cc8e479a288c902ec684910064d3098) by exact
string replacement, adding the acd143 arm A0 as a v2.3 style VARIANT row (engine acd143, arm acd_v143_A0) next to cemv3 / fvsd_est / fvsa_est.
Sources come from cfg["a143"]: stand_results (C1 gate stand results of the statewide run), pairs + pairs_arm (C2 hold pair rows), chain (C3 H1
chain parquet), bfm (C4bfm plot values of the calibrated bau_fia_matched run). Frozen files are never edited. usage: mk_ext23x.py src dst"""
import hashlib, sys
src, dst = sys.argv[1], sys.argv[2]
t = open(src).read()


def rep(old, new):
    global t
    assert t.count(old) == 1, f"expected one occurrence: {old[:80]!r} found {t.count(old)}"
    t = t.replace(old, new)


rep('''"fvsa_est": ("fvs", "acd_default_estab")}   # v2.3 variant rows''',
    '''"fvsa_est": ("fvs", "acd_default_estab"),
       "a143": ("acd143", "acd_v143_A0")}   # v2.3 variant rows; a143 added by the A2/A3 assembly shim''')
rep('''              "cemv3": S.cem_c1(V3["cemv3_plot_gate"])}''',
    '''              "cemv3": S.cem_c1(V3["cemv3_plot_gate"]),
              "a143": S.treelist_c1(Path(cfg["a143"]["stand_results"]), bd1, L["cur"]["ag"])}''')
rep('''fvsa_est=rd(V3["estab_pairs_acd"], "acd_default_estab"))''',
    '''fvsa_est=rd(V3["estab_pairs_acd"], "acd_default_estab"),
                a143=rd(cfg["a143"]["pairs"], cfg["a143"]["pairs_arm"]))''')
rep('''fvsa_est=("fvsdir", (Path(V3["estab_h1_dir"]), "acd_default_estab")))''',
    '''fvsa_est=("fvsdir", (Path(V3["estab_h1_dir"]), "acd_default_estab")), a143=("tl", Path(cfg["a143"]["chain"])))''')
rep('''for k in ("osm_mc", "acd_mc", "fvs_gc", "cemv3", "fvsd_est", "fvsa_est"):   # v2.3: recalibrated members''',
    '''for k in ("osm_mc", "acd_mc", "fvs_gc", "cemv3", "fvsd_est", "fvsa_est", "a143"):   # v2.3: recalibrated members''')
rep('''fvsa_est=Path(V3["estab_bfm"]["acd_default_estab"]))   # v2.3''',
    '''fvsa_est=Path(V3["estab_bfm"]["acd_default_estab"]), a143=Path(cfg["a143"]["bfm"]))   # v2.3''')
rep('''        if k in ("fia", "fvsd_est", "fvsa_est"):   # v2.3 new P5 rows''', '''        if k in ("fia", "fvsd_est", "fvsa_est", "a143"):   # v2.3 new P5 rows''')
rep('''              "acd_site": S.treelist_c1(Path(xc["f3_stand_results"]), bd1, L["cur"]["ag"])}
    for k, s_ in newsrc.items():''',
    '''              "acd_site": S.treelist_c1(Path(xc["f3_stand_results"]), bd1, L["cur"]["ag"]),
              "a143": S.treelist_c1(Path(cfg["a143"]["stand_results"]), bd1, L["cur"]["ag"])}
    for k, s_ in newsrc.items():''')
open(dst, "w").write(t)
print("wrote", dst, hashlib.md5(open(src, "rb").read()).hexdigest(), "->", hashlib.md5(open(dst, "rb").read()).hexdigest())
