source ~/perseus_me/tracks/acd143/run/common.sh
export ACD143_LREF=0
( export ACD143_MORT=1 ACD143_CUT=1 ACD143_DG=0 ACD143_DHT=0
  arm_run treated acd_v143_S1 S1_treated --managed > $R/logs/S1_treated.log 2>&1; echo "$(date -Is) S1 tr rc $?"
  arm_run c2hold acd_v143_S1 S1_c2hold > $R/logs/S1_c2hold.log 2>&1; echo "$(date -Is) S1 c2 rc $?" )
( export ACD143_MORT=0 ACD143_CUT=0 ACD143_DG=1 ACD143_DHT=1
  arm_run treated acd_v143_S2 S2_treated --managed > $R/logs/S2_treated.log 2>&1; echo "$(date -Is) S2 tr rc $?"
  arm_run c2hold acd_v143_S2 S2_c2hold > $R/logs/S2_c2hold.log 2>&1; echo "$(date -Is) S2 c2 rc $?" )
( export ACD143_MORT=1 ACD143_CUT=1 ACD143_DG=1 ACD143_DHT=1 ACD143_LREF=1.6094379
  arm_run treated acd_v143_S3 S3_treated --managed > $R/logs/S3_treated.log 2>&1; echo "$(date -Is) S3 tr rc $?"
  arm_run c2hold acd_v143_S3 S3_c2hold > $R/logs/S3_c2hold.log 2>&1; echo "$(date -Is) S3 c2 rc $?" )
