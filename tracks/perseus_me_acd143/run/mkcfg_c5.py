# lineage: file as published in PR 2 or 3, original md5 a90c2c85aeaaea4692f0438c567f8ac2
# path roots replaced by PME_* environment variables or expanduser forms: 4 literal path(s) now resolve through the home directory (~/perseus_me); logic otherwise unchanged; see reproduce/lineage/withheld_rewrite.tsv
import json
c=json.load(open(__import__("os").path.expanduser("~/perseus_me/me_state/v23_D/work/c5_cfg.json")))
c['out']=__import__("os").path.expanduser("~/perseus_me/me_state/acd143/release/c5_frozen")
keep=[r for r in c['runs'] if r['engine']=='acd141' and r['arm']=='acd_v141']
R=__import__("os").path.expanduser("~/perseus_me/me_state/acd143/restricted/runs")
for a,n in (('A0','acd_v143'),('S1','acd_v143_S1'),('S2','acd_v143_S2'),('S3','acd_v143_S3')):
    keep.append(dict(engine='acd143',arm=n,rows=f'{R}/{a}_treated/pair_rows.csv',rows_arm=n,untreated_rows=f'{R}/{a}_c2hold/pair_rows.csv',untreated_arm=n,in_sample='unknown'))
c['runs']=keep
json.dump(c,open(__import__("os").path.expanduser("~/perseus_me/me_state/acd143/work/c5_cfg.json"),'w'),indent=1)
