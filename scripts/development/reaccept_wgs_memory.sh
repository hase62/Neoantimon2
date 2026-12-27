#!/bin/sh
# SHIROKANE operator wrapper for a fixed published Core checkout.
# Request the selected memory tier and one CPU slot using the site's
# scheduler, then call this script inside that allocation. See
# docs/user/standard-workflow.md#wgs-memory-and-storage.
#
# Use a fresh NEO_CORE and NEO_WORKFLOW_R_LIB for the full NEO_FIXED_HEAD.
# Bootstrap in the existing approved R 4.5.3 environment and retain a
# SHA-specific NEO_RECEIPT. The underlying reacceptance script rechecks
# checkout, package marker, executable and installed hashes on every call.
#
# Initial order: JFGY0003 and JFGY0400 (higher load); JFGY0001
# (scientific control); JFGY0002/JFGY0008 and other cases for load range.
# Keep all seven 63fb051 results and the PR #31 runs and accounting. A
# 63fb051 fallback is a separately labelled comparison. The observed
# JFGY0003 termination does not by itself identify a cause.
#
# The original case YAML and complete original input checksum ledger
# bind existing patient inputs, reference cache/indexes, and the licensed
# predictor/model. Use a separate parent for all new outputs. The
# underlying runner applies PASS-only, Class I 8–12 aa, both SV callers,
# the identical declared artificial HLAs, and tsv-gzip.
#
#   NEO_MEMORY_GIB=16 ./reaccept_wgs_memory.sh receipt
#   NEO_MEMORY_GIB=16 ./reaccept_wgs_memory.sh run ORIGINAL_YAML NEW_PARENT INPUT_FILE_LIST
#   NEO_MEMORY_GIB=16 ./reaccept_wgs_memory.sh compare NEW_RUN_ROOT OLD_WORK_DIR
# Set NEO_BASELINE_INPUT_SHA256 and the scheduler job/task identifiers
# before comparison. Keep both progress streams, GNU time, checkpoint
# and report comparisons, job accounting, and cgroup peak/events where
# available. Set NEO_JOB_MEMORY_CGROUP to the absolute job cgroup path
# to capture anonymous memory, file cache and swap at stage boundaries.
# The scheduler enforces memory; the R hint sizes record batches.
set -eu
case "${NEO_MEMORY_GIB:-}" in
  16) default_mib=12288 ;;
  32) default_mib=24576 ;;
  64) default_mib=49152 ;;
  *) printf '%s\n' 'Set NEO_MEMORY_GIB to 16, 32 or 64' >&2; exit 64 ;;
esac
: "${NEO_CORE:?}" "${NEO_FIXED_HEAD:?}"
export NEO_MEMORY_GIB
NEO_WGS_MEMORY_MIB=${NEO_WGS_MEMORY_MIB:-$default_mib}
NEO_ACCEPT_BASELINE_SHA=${NEO_ACCEPT_BASELINE_SHA:-8b7e6a77ba5a9eddcb22c450229369329ae0478d}
case "$NEO_ACCEPT_BASELINE_SHA" in
  8b7e6a77ba5a9eddcb22c450229369329ae0478d|63fb0519ea88ea95d874f1afff4b6e8f8479e0a0) ;;
  *) printf '%s\n' 'Baseline must be the PR #31 merge or 63fb051' >&2; exit 64 ;;
esac
export NEO_WGS_MEMORY_MIB NEO_ACCEPT_BASELINE_SHA
exec sh "$NEO_CORE/scripts/development/reaccept_wgs_performance.sh" "$@"
