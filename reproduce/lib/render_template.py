#!/usr/bin/env python3
"""Render ${PME_*} placeholders of a template from the environment; fails on any unset variable. usage: render_template.py IN OUT"""
import os, re, sys
t = open(sys.argv[1]).read(); miss = set()
def sub(m):
    v = os.environ.get(m.group(1))
    if v is None: miss.add(m.group(1)); return m.group(0)
    return os.path.expanduser(v)
o = re.sub(r"\$\{(PME_[A-Z0-9_]+)\}", sub, t)
if miss: sys.exit("unset variables: " + ", ".join(sorted(miss)))
open(sys.argv[2], "w").write(o); print("rendered", sys.argv[2])
