#!/usr/bin/env bash
# Run a list of method-test configs one after another, each to its own log.
# Configs are read from config/vitis40, or the folder in SDM_GAP_CONFIG_DIR.
#
#   tests/method_tests/run_queue.sh <log dir> published cell features ...
#
# Run from a checkout of the repo whose code will not change while the queue
# runs (a git worktree at a commit), with SDM_GAP_DATA_ROOT set to the data
# root as an absolute path. A run that fails, or passes the time limit
# (SDM_GAP_RUN_LIMIT, default 16h), does not stop the queue; a run already
# complete is skipped by the pipeline itself.
set -u
logs=$1; shift
mkdir -p "$logs"
for name in "$@"; do
  echo "$(date '+%F %T') start $name" >> "$logs/queue.log"
  timeout "${SDM_GAP_RUN_LIMIT:-16h}" Rscript -e 'for (f in list.files("R", full.names = TRUE)) source(f)' \
          -e "run_pipeline('${SDM_GAP_CONFIG_DIR:-config/vitis40}/$name.yml')" > "$logs/$name.log" 2>&1
  status=$?
  echo "$(date '+%F %T') end $name (exit $status)" >> "$logs/queue.log"
  # a run stopped at the time limit can leave its workers behind
  if [ "$status" -eq 124 ]; then pkill -f 'crew::crew_worker'; sleep 5; fi
done
echo "$(date '+%F %T') queue finished" >> "$logs/queue.log"
