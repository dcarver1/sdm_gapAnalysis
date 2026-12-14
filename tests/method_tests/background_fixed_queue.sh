#!/usr/bin/env bash
# Runs for the fixed-background test (docs/method_tests.md, finding 7), on the
# old pipeline. Each taxon is run with and without the ocean rule, which
# removes points that never reach the model (V. shuttleworthii 6, V. labrusca
# 2): with the published code that alone moved the background and the scores.
#
#   run12022026_exp_bgSeed       background from the seed, ocean rule off
#   run12022026_exp_bgSeedOcean  the same, ocean rule on
#   run12022026_exp_bgKeep       background from the seed, random stream put
#   run12022026_exp_bgKeepOcean  back afterwards (V. shuttleworthii only)
#
# From the cwr_wildgrapes root, one run at a time:
#   bash ~/work/sdm_gapAnalysis/tests/method_tests/background_fixed_queue.sh
# The runs are experiments: they are not registered in taxonomyUpdateStatus.
# The rule is switched off by name in the runs without it: the driver's default
# became oceanRuleKm = 1 on 4 Dec 2026 (it was NULL when these runs were made).
set -u
export BACKGROUND_FIXED_DIR="$(cd "$(dirname "$0")" && pwd)"
input="data/processed_occurrence/model_data20261113.csv"
logDir="data/Vitis/runLogs_20261202_backgroundFixed"
mkdir -p "$logDir"

runTaxon () {  # taxon, runVersion, background mode, extra R statements
  local taxon="$1" run="$2" mode="$3" extra="$4"
  local log="$logDir/${run}_${taxon// /_}.log"
  echo "$(date '+%F %T') start $taxon ($run)" >> "$logDir/queue.log"
  Rscript -e "runVersion <- \"$run\"; speciesToRun <- \"$taxon\"; overwrite <- TRUE; checkTaxonomy <- FALSE; allDataPath <- \"$input\"; backgroundMode <- \"$mode\"; $extra source(file.path(Sys.getenv(\"BACKGROUND_FIXED_DIR\"), \"background_fixed_driver.R\"))" > "$log" 2>&1
  local status=$?
  echo "$(date '+%F %T') end   $taxon ($run) exit $status" >> "$logDir/queue.log"
}

runTaxon "Vitis shuttleworthii" run12022026_exp_bgSeed      seeded           "oceanRuleKm <- NULL;"
runTaxon "Vitis shuttleworthii" run12022026_exp_bgSeedOcean seeded           "oceanRuleKm <- 1;"
runTaxon "Vitis shuttleworthii" run12022026_exp_bgKeep      seededKeepStream "oceanRuleKm <- NULL;"
runTaxon "Vitis shuttleworthii" run12022026_exp_bgKeepOcean seededKeepStream "oceanRuleKm <- 1;"
runTaxon "Vitis labrusca"       run12022026_exp_bgSeed      seeded           "oceanRuleKm <- NULL;"
runTaxon "Vitis labrusca"       run12022026_exp_bgSeedOcean seeded           "oceanRuleKm <- 1;"
echo "$(date '+%F %T') queue finished" >> "$logDir/queue.log"
