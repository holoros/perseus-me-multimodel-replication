#!/usr/bin/env python3
"""acd142 R4 recruitment scorer (PREREG_R2R5 R4, deviation R4-D1). Usage: r4_score.py arm [arm ...]
Recruits per ha per yr, stems and BA, at or above the stand scoring floor: predicted = engine ingrowth records at t2;
observed = t2 tags absent at t1 (CTRN, BAXTER frames; QC via pass28qc field tags). Cells: block x softwood share of t1 BA
(<25, 25-75, >75%). Secondary for untagged sets: net t2 stems >= floor. Release: pooled cell metrics only."""
import sys, glob, os, numpy as np, pandas as pd
RG = os.path.expanduser('~/perseus_me/me_state/acd142/restricted/regional'); FR = RG + '/frames'
SW = {"WP","RP","PP","JP","RN","RS","BF","BS","WS","NS","EH","WC","TA","HM","CE","SPR","OS","SW"}
BLOCK = {'ctrn_c':'ME','baxter_c':'ME','pef_c':'ME','mnap_c':'ME','silc_l_c':'ME','qc_c':'QC','nb_c':'NB','nspool_c':'NS'}
TAGGED = {'ctrn_c','baxter_c','qc_c'}
def ba(d, e): return np.pi/40000*d**2*e
def frames(s):
    if s == 'qc_c':
        p = os.path.expanduser('~/jobs/v142p14/in/pass28qc/'); return pd.read_csv(p+'bench_gyr_qc_c_tree_init.csv'), pd.read_csv(p+'bench_gyr_qc_c_tree_t2.csv')
    return pd.read_csv(f'{FR}/bench_gyr_{s}_tree_init.csv'), pd.read_csv(f'{FR}/bench_gyr_{s}_tree_t2.csv')
rows = []
for arm in sys.argv[1:]:
    for s in BLOCK:
        fs = [f for f in glob.glob(f'{RG}/out/{arm}/{s}/*_results.csv') if os.path.getsize(f) > 10]
        if not fs: continue
        R = pd.concat([pd.read_csv(f) for f in fs]); R = R[R.RUN_OK == 1][['STAND','SCORE_MINDBH','interval_years']]
        Q = pd.concat([pd.read_csv(f.replace('_results.csv','_pred_t2_tree.csv')) for f in fs])
        a, b = frames(s); a = a[a.STAND.isin(R.STAND)]; b = b[b.STAND.isin(R.STAND)]
        a['sw'] = a.SP.str.upper().isin(SW); a['ba'] = ba(a.DBH, a.EXPF)
        a['basw'] = a.ba*a.sw; t = a.groupby('STAND')[['basw','ba']].sum(); swf = (t.basw/t.ba.clip(lower=1e-9)).rename('swf')
        R = R.merge(swf, on='STAND'); fl = R.set_index('STAND').SCORE_MINDBH; iv = R.set_index('STAND').interval_years
        Q['fl'] = Q.STAND.map(fl); q = Q[Q.dbh >= Q.fl]
        qi = q[q.ing == 1].assign(Ip=lambda x: x.expf, IBAp=lambda x: ba(x.dbh, x.expf)); ip = qi.groupby('STAND')[['Ip','IBAp']].sum()
        np2 = q.groupby('STAND').expf.sum().rename('N2p')
        b['fl'] = b.STAND.map(fl); bb = b[b.DBH >= b.fl]; no2 = bb.groupby('STAND').EXPF.sum().rename('N2o')
        D = R.set_index('STAND').join(ip).join(np2).join(no2).fillna({'Ip': 0, 'IBAp': 0})
        if s in TAGGED:
            k1 = set(zip(a.STAND, a.PLOT, a.TREE)); new = bb[[ (st, pl, t) not in k1 for st, pl, t in zip(bb.STAND, bb.PLOT, bb.TREE)]]
            io = new.assign(Io=lambda x: x.EXPF, IBAo=lambda x: ba(x.DBH, x.EXPF)).groupby('STAND')[['Io','IBAo']].sum()
            D = D.join(io).fillna({'Io': 0, 'IBAo': 0})
        D['arm'] = arm; D['set'] = s; D['block'] = BLOCK[s]; D.index.name = 'STAND'; rows.append(D.reset_index())
X = pd.concat(rows); X['cls'] = pd.cut(X.swf, [-1, .25, .75, 2], labels=['sw<25', 'sw25-75', 'sw>75'])
for c in ['Ip','IBAp','Io','IBAo']: X[c+'_y'] = X[c] / X.interval_years
rng = np.random.default_rng(20261107)
def cell(g, tagged):
    o = {'stands': len(g)}
    if tagged:
        o['I_ratio'] = g.Ip_y.sum()/g.Io_y.sum(); o['IBA_ratio'] = g.IBAp_y.sum()/g.IBAo_y.sum()
        o['Io_stems_ha_yr'] = g.Io_y.mean(); o['Ip_stems_ha_yr'] = g.Ip_y.mean()
        bs = [ (lambda i: g.IBAp_y.values[i].sum()/g.IBAo_y.values[i].sum())(rng.integers(0, len(g), len(g))) for _ in range(2000)]
        o['IBA_lo'], o['IBA_hi'] = np.percentile(bs, [2.5, 97.5])
    o['N2_ratio'] = g.N2p.sum()/g.N2o.sum(); return pd.Series(o)
out = []
for (arm, blk, cls), g in X.groupby(['arm','block','cls'], observed=True):
    tg = g[g.set.isin(TAGGED)]; r = cell(tg, True) if len(tg) else cell(g, False)
    r['arm'], r['block'], r['cls'], r['tagged_only'] = arm, blk, cls, bool(len(tg)); out.append(r)
for (arm, blk), g in X.groupby(['arm','block']):
    tg = g[g.set.isin(TAGGED)]; r = cell(tg, True) if len(tg) else cell(g, False)
    r['arm'], r['block'], r['cls'], r['tagged_only'] = arm, blk, 'ALL', bool(len(tg)); out.append(r)
O = pd.DataFrame(out).round(4); pd.set_option('display.width', 250); print(O.to_string(index=False))
O.to_csv(os.path.expanduser(f'~/perseus_me/me_state/acd142/release/r4_cells_{"_".join(sys.argv[1:])}.csv'), index=False)
