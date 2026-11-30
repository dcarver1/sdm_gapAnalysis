#!/usr/bin/env bash
# Screen every taxon of the screening set, SCREEN_AT_ONCE (default 3) at a
# time, each with SCREEN_WORKERS (default 8) cores. A taxon starts when
# screen_prepare.R has finished writing its model data (its log says so);
# one whose preparation failed is skipped. Run from the repo root; do not
# change R/ while it runs. Logs: runs/vitis16_screen/ in the data root.
set -u
root="${SDM_GAP_DATA_ROOT:-data}/runs/vitis16_screen"
export SCREEN_WORKERS="${SCREEN_WORKERS:-8}"
one() {
  id=$1; root=$2
  while ! grep -qs "draws of" "$root/prepare_$id.log"; do
    if grep -qs "Execution halted" "$root/prepare_$id.log"; then
      echo "$(date '+%F %T') skipped $id: preparation failed" >> "$root/queue.log"; return
    fi
    sleep 60
  done
  echo "$(date '+%F %T') start $id" >> "$root/queue.log"
  Rscript tests/method_tests/screen.R "$id" > "$root/screen_$id.log" 2>&1
  echo "$(date '+%F %T') end $id (exit $?)" >> "$root/queue.log"
}
export -f one
# smallest first, the order they are prepared in
Rscript -e 'for (f in list.files("R", full.names = TRUE)) source(f)' \
        -e 'source("tests/method_tests/screen_common.R"); n <- taxon_sizes(screen_cfg())' \
        -e 'cat(names(sort(n[unlist(screen_cfg()$taxonomy$only)])), sep = "\n")' |
  xargs -P "${SCREEN_AT_ONCE:-3}" -I{} bash -c 'one "$@"' _ {} "$root"
echo "$(date '+%F %T') queue finished" >> "$root/queue.log"
