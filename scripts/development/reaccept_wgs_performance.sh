#!/bin/sh
# WGS performance reacceptance. Requires GNU/Linux, GNU time, git, Python 3,
# and a preinstalled SHA-specific Core library with a clean bootstrap marker.
# Use an approved environment and one CPU slot with a 64 GB scheduler request.
# This tool never submits or alters a job. Provide one case per invocation.
#
# Set absolute NEO_CORE, NEO_WORKFLOW_R_LIB, NEO_R, NEO_RSCRIPT, NEO_RECEIPT
# and the full NEO_FIXED_HEAD SHA. NEO_ENV_SH may activate an approved environment.
#   reaccept_wgs_performance.sh receipt
#   reaccept_wgs_performance.sh run CONFIG OUTPUT_PARENT INPUT_FILE_LIST
#   reaccept_wgs_performance.sh compare NEW_RUN_ROOT OLD_WORK_DIR
# Run prints the new root. Config is the original workflow YAML; the analyzer
# works in a new child and uses its own copy of the YAML with rebased paths.
# Input list is one absolute source, reference, index or model file per line.
# Set NEO_BASELINE_INPUT_SHA256 to the old run's original SHA-256 ledger if
# available. A ledger created after submission cannot attest to old inputs.
# Set NEO_BASELINE_JOB and NEO_NEW_JOB to collect available qacct accounting.
# Run returns the workflow exit (including 4) and comparison exits 2 while
# baseline or input provenance is pending. Comparison runs outside timing.
# Compare the interoperability export parent stage before its children.
# In the run progress ledger, annotations_json serialization, file hashing
# and staging verification have separate export_* records.
set -eu
umask 077

base_sha=${NEO_ACCEPT_BASELINE_SHA:-63fb0519ea88ea95d874f1afff4b6e8f8479e0a0}
fixed_sha=${NEO_FIXED_HEAD:-}
fail() { printf '%s\n' "$*" >&2; exit 64; }
absolute() { case "$1" in /*) ;; *) fail "Expected an absolute path: $1";; esac; }

[ "$#" -ge 1 ] || fail "Use receipt, run, or compare"
action=$1
shift
case "$action:$#" in receipt:0|run:3|compare:2) ;; *) fail "Invalid operation or argument count";; esac
: "${NEO_CORE:?}" "${NEO_WORKFLOW_R_LIB:?}" "${NEO_R:?}" "${NEO_RSCRIPT:?}" "${NEO_RECEIPT:?}"
for path in "$NEO_CORE" "$NEO_WORKFLOW_R_LIB" "$NEO_R" "$NEO_RSCRIPT" "$NEO_RECEIPT"; do
    absolute "$path"
done
test "${#fixed_sha}" = 40 || fail "Set the 40-character reviewed commit in NEO_FIXED_HEAD"
case "$fixed_sha" in *[!0-9a-f]*) fail "Invalid reviewed SHA";; esac
test "${#base_sha}" = 40 || fail "Invalid baseline SHA length"
case "$base_sha" in *[!0-9a-f]*) fail "Invalid baseline SHA";; esac
if [ -n "${NEO_ENV_SH:-}" ]; then
    absolute "$NEO_ENV_SH"
    . "$NEO_ENV_SH"
fi
test "$(git -C "$NEO_CORE" rev-parse HEAD)" = "$fixed_sha" || fail "Core SHA differs"
test -z "$(git -C "$NEO_CORE" status --porcelain=v1)" || fail "Core checkout is dirty"
test "$(command -v R)" = "$NEO_R" || fail "R executable differs"
test "$(command -v Rscript)" = "$NEO_RSCRIPT" || fail "Rscript executable differs"
export NEO_WORKFLOW_R_LIB
r_version=${NEO_ACCEPT_R_VERSION:-4.5.3}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1

identity() {
    "$NEO_RSCRIPT" --vanilla - "$fixed_sha" "$r_version" <<'RS'
args <- commandArgs(TRUE)
lib <- normalizePath(Sys.getenv("NEO_WORKFLOW_R_LIB"), mustWork = TRUE)
expected <- file.path(lib, "Neoantimon2")
.libPaths(c(lib, .libPaths()))
marker <- file.path(expected, "setup", "workflow-source.txt")
stopifnot(as.character(getRversion()) == args[[2L]],
  identical(readLines(marker, warn = FALSE), args[[1L]]))
ns <- loadNamespace("Neoantimon2")
stopifnot(identical(normalizePath(find.package("Neoantimon2")), expected),
  identical(normalizePath(getNamespaceInfo(ns, "path")), expected))
meta <- packageDescription("Neoantimon2", lib.loc = lib)
stopifnot(startsWith(meta$Built, paste0("R ", args[[2L]], ";")))
cat(R.version.string, R.home(), expected, args[[1L]], meta$Version, meta$Built, sep = "\n")
files <- unlist(lapply(c("R", "libs", "setup"), function(dir)
  list.files(file.path(expected, dir), recursive = TRUE, full.names = TRUE,
    all.files = TRUE, no.. = TRUE)), use.names = FALSE)
for (f in sort(files, method = "radix"))
  cat(substring(f, nchar(expected) + 2L), digest::digest(file = f, algo = "sha256",
    serialize = FALSE), "\n")
RS
}
if [ "$action" = receipt ]; then
    # Publish only a complete receipt and refuse to replace an existing one.
    receipt_tmp=$(mktemp "$NEO_RECEIPT.XXXXXX")
    trap 'rm -f "$receipt_tmp"' EXIT
    identity >"$receipt_tmp"
    ln -- "$receipt_tmp" "$NEO_RECEIPT" || fail "Could not publish install receipt"
    exit 0
fi
test -s "$NEO_RECEIPT" || fail "Install receipt missing"
identity_tmp=$(mktemp)
trap 'rm -f "$identity_tmp"' EXIT
identity >"$identity_tmp"
cmp -s "$NEO_RECEIPT" "$identity_tmp" || fail "Installed code differs from the receipt"

account() {
    job=$1
    file=$2
    case "$job" in ''|*[!0-9]*) printf '%s\n' PENDING_JOB_ID >"$file.status"; return;; esac
    task=$3
    set -- -j "$job"
    case "$task" in ''|*[!0-9]*) ;; *) set -- "$@" -t "$task";; esac
    if command -v qacct >/dev/null && qacct "$@" >"$file" 2>"$file.err"; then
        printf '%s\n' AVAILABLE >"$file.status"
    else
        printf '%s\n' PENDING_ACCOUNTING >"$file.status"
    fi
}

if [ "$action" = compare ]; then
    absolute "$1"
    absolute "$2"
    root=$(realpath -e -- "$1")
    old=$(realpath -m -- "$2")
    work=$root/work
    test "$(cat "$root/head.sha")" = "$fixed_sha" || fail "Use the candidate run from the fixed SHA"
    test "$root" != "$old" && test "$work" != "$old" || fail "Use two independent runs"
    comparison=$(mktemp -d "$root/comparison.XXXXXX")
    printf '%s\n' "$comparison"
    account "${NEO_BASELINE_JOB:-}" "$comparison/baseline.qacct" "${NEO_BASELINE_TASK:-}"
    account "${NEO_NEW_JOB:-}" "$comparison/candidate.qacct" "${NEO_NEW_TASK:-}"
    if [ ! -f "$old/status-run.json" ] || [ ! -f "$old/status-reopen.json" ]; then
        printf '%s\n' PENDING_BASELINE_RUN_OR_REOPEN >"$comparison/science.status"
        exit 2
    fi
    readiness=0
    "$NEO_RSCRIPT" --vanilla - "$old" "$work" "$base_sha" "$fixed_sha" >"$comparison/readiness.log" 2>&1 <<'RS' || readiness=$?
args <- commandArgs(TRUE)
.libPaths(c(Sys.getenv("NEO_WORKFLOW_R_LIB"), .libPaths()))
for (i in 1:2) {
  run <- jsonlite::read_json(file.path(args[[i]], "status-run.json"))
  reopen <- jsonlite::read_json(file.path(args[[i]], "status-reopen.json"))
  if (run$status != "SUCCESS" || reopen$status != "SUCCESS") {
    cat("Comparison requires completed runs and reopens on both sides\n")
    quit(status = 2L)
  }
  stopifnot(identical(run$environment$package_source, list(args[[i + 2L]])),
    identical(reopen$environment$package_source, run$environment$package_source),
    identical(run$prediction, reopen$prediction))
}
RS
    case "$readiness" in
        0) ;;
        2) printf '%s\n' PENDING_COMPLETE_RUNS >"$comparison/science.status"; exit 2 ;;
        *) printf '%s\n' INVALID_RUN_IDENTITY >"$comparison/science.status"; exit 1 ;;
    esac
    if [ "$(cat "$root/input-recheck.status")" != VERIFIED ]; then
        printf '%s\n' INPUT_ARTIFACT_CHANGED >"$comparison/science.status"
        exit 1
    fi
    code=0
    python3 "$NEO_CORE/scripts/development/compare_wgs_reports.py" \
        --baseline-report "$old/report" --baseline-project "$old/project" \
        --report "$work/report" --project "$work/project" --scratch "$comparison" \
        >"$comparison/report-science.json" || code=$?
    if [ "$code" -ne 0 ]; then
        printf '%s\n' "REPORT_COMPARISON_EXIT_$code" >"$comparison/science.status"
        exit "$code"
    fi
    if "$NEO_RSCRIPT" --vanilla "$NEO_CORE/scripts/development/compare_wgs_checkpoints.R" \
        "$old/project" "$work/project" >"$comparison/checkpoint-science.json" 2>"$comparison/checkpoint-science.err"; then
        printf '%s\n' MATCH >"$comparison/science.status"
    else
        printf '%s\n' CHECKPOINT_MISMATCH_OR_INVALID >"$comparison/science.status"
        exit 1
    fi
    provenance=$(cat "$root/baseline-input-provenance")
    printf '%s\n' "$provenance" >"$comparison/input-provenance.status"
    test "$provenance" = VERIFIED_BASELINE_INPUTS || exit 2
    exit 0
fi

for path in "$@"; do absolute "$path"; done
original=$(realpath -e -- "$1")
parent=$(realpath -e -- "$2")
ledger=$(realpath -e -- "$3")
test -s "$ledger" || fail "Input artifact list is empty"
test "${NSLOTS:-1}" = 1 || fail "Use one scheduling slot"
case "$(/usr/bin/time --version)" in *GNU*) ;; *) fail "GNU time required";; esac
root=$(mktemp -d "$parent/neo-wgs-performance.XXXXXX")
work=$root/work
config=$root/workflow.yaml
printf '%s\n' "$root"
printf '%s\n' "$fixed_sha" >"$root/head.sha"
printf '%s\n' "$base_sha" >"$root/baseline.sha"
cp -- "$NEO_RECEIPT" "$root/installed-identity.txt"
{
    date -u '+%Y-%m-%dT%H:%M:%SZ'
    printf 'job_id=%s\nslots=%s\n' "${JOB_ID:-interactive}" "${NSLOTS:-1}"
    uname -mrs
    printf 'requested_tier_gib=%s\nplanning_mib=%s\n' "${NEO_MEMORY_GIB:-}" "${NEO_WGS_MEMORY_MIB:-}"
    df -Pk "$parent" "${TMPDIR:-/tmp}" /tmp
} >"$root/environment.log"
sha256sum -- "$original" >"$root/original-config.sha256"

"$NEO_RSCRIPT" --vanilla - "$original" "$config" "$work" "$r_version" <<'RS'
args <- commandArgs(TRUE)
.libPaths(c(Sys.getenv("NEO_WORKFLOW_R_LIB"), .libPaths()))
ns <- asNamespace("Neoantimon2")
x <- yaml::read_yaml(args[[1L]], eval.expr = FALSE)
ns$reject_duplicate_keys(x)
stopifnot(identical(x$mode, "predict"), identical(names(x$predictors), "netmhcpan"))
if (!isTRUE(x$synthetic)) {
  stopifnot(args[[4L]] == "4.5.3", length(x$hla) == 1L,
    setequal(unlist(x$hla[[1L]]), c("HLA-A*02:01", "HLA-B*07:02", "HLA-C*07:02")))
  sv <- Filter(function(y) identical(y$input_role, "somatic_sv_vcf"), x$inputs)
  versions <- vapply(sv, `[[`, "", "version")
  stopifnot(length(sv) == 2L, setequal(versions, c("1.3.5", "1.5")))
}
base <- dirname(args[[1L]])
old_work <- ns$resolve_path(x$work_dir, base)
if (ns$within_path(args[[3L]], old_work) || ns$within_path(old_work, args[[3L]]) ||
    ns$inside_git_worktree(args[[3L]]))
  stop("New output overlaps the original work directory or checkout")
rebase <- function(item, fields) {
  for (name in intersect(names(item), fields)) item[[name]] <- ns$resolve_path(item[[name]], base)
  item
}
x$inputs <- lapply(x$inputs, rebase, fields = "path")
if (length(x$core$resources))
  x$core$resources <- lapply(x$core$resources, rebase, fields = "path")
if (length(x$core$somatic_evidence$sources))
  x$core$somatic_evidence$sources <- lapply(x$core$somatic_evidence$sources, rebase, fields = "path")
if (!is.null(x$reference)) {
  x$reference <- rebase(x$reference, c("cache", "genome_fasta", "genome_fai"))
  if (is.null(x$reference$cache)) x$reference$cache <- file.path(old_work, "references")
  if (!is.null(x$reference$genome_fasta) && is.null(x$reference$genome_fai)) {
    adjacent <- paste0(x$reference$genome_fasta, ".fai")
    if (file.exists(adjacent)) x$reference$genome_fai <- adjacent else {
      saved <- ns$read_manifest(file.path(old_work, "project"))
      indexes <- Filter(function(r) identical(r$logical_name, "reference.genome_fai"),
        saved$resource_records)
      stopifnot(length(indexes) == 1L, file.exists(indexes[[1L]]$resolved_path))
      x$reference$genome_fai <- indexes[[1L]]$resolved_path
    }
  }
}
p <- x$predictors$netmhcpan
stopifnot(is.null(p$version) || p$version == "4.2f")
p <- rebase(p, c("archive", "models_archive", "executable", "model_path"))
x$predictors$netmhcpan <- p
x$core$somatic_vcf_filter <- list(mode = "pass_only")
x$core$peptides$classes <- list("I")
x$core$peptides$class_i_lengths <- as.list(8:12)
x$report <- list(format = "tsv-gzip")
x$work_dir <- args[[3L]]
yaml::write_yaml(x, args[[2L]], fileEncoding = "UTF-8")
RS
while IFS= read -r path || [ -n "$path" ]; do
    absolute "$path"
    test -f "$path" && test -r "$path" || fail "Unavailable input artifact: $path"
    sha256sum -- "$path"
done <"$ledger" >"$root/inputs.sha256"
test -s "$root/inputs.sha256"
if [ -n "${NEO_BASELINE_INPUT_SHA256:-}" ]; then
    absolute "$NEO_BASELINE_INPUT_SHA256"
    if LC_ALL=C sort "$NEO_BASELINE_INPUT_SHA256" >"$root/baseline-inputs.sorted" &&
       LC_ALL=C sort "$root/inputs.sha256" >"$root/candidate-inputs.sorted" &&
       cmp -s "$root/candidate-inputs.sorted" "$root/baseline-inputs.sorted"; then
        printf '%s\n' VERIFIED_BASELINE_INPUTS >"$root/baseline-input-provenance"
    else
        printf '%s\n' BASELINE_LEDGER_DIFFERS >"$root/baseline-input-provenance"
    fi
else
    printf '%s\n' PENDING_BASELINE_INPUT_PROVENANCE >"$root/baseline-input-provenance"
fi

code=0
sh "$NEO_CORE/scripts/development/run_wgs_acceptance.sh" "$config" "$root/stages" || code=$?
printf '%s\n' "$code" >"$root/workflow.exit"
df -Pk "$parent" "${TMPDIR:-/tmp}" /tmp >"$root/disk-after.txt"
if [ -d "$work/report" ]; then du -sk "$work/report" >"$root/report-allocated-kib.txt"; fi
if [ -n "${NEO_JOB_MEMORY_CGROUP:-}" ]; then
    absolute "$NEO_JOB_MEMORY_CGROUP"
    for file in memory.peak memory.events; do
        if [ -r "$NEO_JOB_MEMORY_CGROUP/$file" ]; then
            cat "$NEO_JOB_MEMORY_CGROUP/$file" >"$root/$file"
        fi
    done
fi
if sha256sum --quiet -c "$root/inputs.sha256" >"$root/input-recheck.log" 2>&1; then
    printf '%s\n' VERIFIED >"$root/input-recheck.status"
else
    printf '%s\n' INPUT_CHANGED >"$root/input-recheck.status"
    if [ "$code" = 0 ] || [ "$code" = 4 ]; then code=3; fi
fi
printf '%s\n' "$code" >"$root/job.exit"
exit "$code"
