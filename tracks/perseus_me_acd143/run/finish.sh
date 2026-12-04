source ~/perseus_me/tracks/acd143/run/common.sh
for i in $(seq 1 1000); do n=$(ls $R/restricted/runs/*/run_meta.json 2>/dev/null | grep -v smoke | wc -l); [ $n -ge 8 ] && break; sleep 60; done
echo "$(date -Is) runs done: $n"
cd $T; mkdir -p $R/release/score $R/release/score_shuffle7
python tools/a143_score.py $R/release/score > $R/logs/score.log 2>&1; echo "score rc $?"
python tools/a143_score.py $R/release/score_shuffle7 --shuffle-seed 7 > $R/logs/score_shuffle7.log 2>&1; echo "shuffle rc $?"
Rscript tools/a143_second.R $R/release/score $R/release/a143_second_path.csv > $R/logs/second.log 2>&1; echo "second rc $?"
python run/mkcfg_c5.py; mkdir -p $R/release/c5_frozen
python ~/perseus_me/tracks/acd142/tools/v23_D/score_c5.py $R/work/c5_cfg.json acd143 > $R/logs/c5_frozen.log 2>&1; echo "c5 frozen rc $?"
python ~/perseus_me/tracks/acd142/tools/v23_D/score_c5.py $R/work/c5_cfg.json acd143_shuf7 --shuffle-seed 7 > $R/logs/c5_frozen_shuf.log 2>&1; echo "c5 shuf rc $?"
