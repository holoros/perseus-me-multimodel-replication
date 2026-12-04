source ~/perseus_me/tracks/acd143/run/common.sh
export ACD143_MORT=1 ACD143_CUT=1 ACD143_DG=1 ACD143_DHT=1 ACD143_LREF=0
arm_run c2hold acd_v143_smoke smoke_c2 --head 20 > $R/logs/smoke_c2.log 2>&1; echo "c2 rc $?"
arm_run treated acd_v143_smoke smoke_tr --managed --head 20 > $R/logs/smoke_tr.log 2>&1; echo "tr rc $?"
