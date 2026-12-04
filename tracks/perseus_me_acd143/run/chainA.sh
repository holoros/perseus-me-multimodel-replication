source ~/perseus_me/tracks/acd143/run/common.sh
export ACD143_MORT=1 ACD143_CUT=1 ACD143_DG=1 ACD143_DHT=1 ACD143_LREF=0
arm_run c2hold acd_v143 A0_c2hold > $R/logs/A0_c2hold.log 2>&1; echo "$(date -Is) A0 c2 rc $?"
arm_run treated acd_v143 A0_treated --managed > $R/logs/A0_treated.log 2>&1; echo "$(date -Is) A0 tr rc $?"
