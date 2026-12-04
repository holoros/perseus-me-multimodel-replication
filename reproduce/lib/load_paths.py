#!/usr/bin/env python3
"""Read config/paths.yaml (flat key: value, no YAML library needed) and print shell export lines. An already set PME_<KEY> wins.
usage: eval "$(python3 reproduce/lib/load_paths.py config/paths.yaml)" """
import os, re, sys
vals, order = {}, []
for ln in open(sys.argv[1]):
    ln = ln.split(" #")[0].rstrip() if not ln.lstrip().startswith("#") else ""
    m = re.match(r"^([A-Za-z_][A-Za-z0-9_]*):\s*(.*)$", ln)
    if m:
        v = m.group(2).strip().strip('"').strip("'"); vals[m.group(1)] = v; order.append(m.group(1))
def expand(v, depth=0):
    v = re.sub(r"\$\{([a-z0-9_]+)\}", lambda m: expand(vals[m.group(1)], depth + 1) if m.group(1) in vals else m.group(0), v) if depth < 8 else v
    return v
for k in order:
    env = k.upper() if k.startswith("pme_") else "PME_" + k.upper()
    if os.environ.get(env):
        continue
    v = expand(vals[k])
    v = re.sub(r"^~(?=/|$)", "$HOME", v)
    print(f'export {env}="{v}"')
