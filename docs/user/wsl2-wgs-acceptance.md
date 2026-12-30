# WSL2 acceptance for a 32 GiB synthetic WGS run

Use a clean Core checkout at a full reviewed commit SHA. The workload is
synthetic. It includes SNV/INDEL, phase and germline context, repeated
peptide sequences at distinct loci, and SAVANA and Severus structural
records. It uses the deterministic mock predictor from Core. The licensed
NetMHCpan score and split-batch tests are separate evidence.

## Host and storage

Use a WSL2 Linux distribution with Docker Engine inside the distribution,
a cgroup v2 kernel exposing memory peak, swap, OOM and I/O counters,
Python 3.9 or newer, and a local Linux filesystem. In an approved WSL2 VM
with enough Windows host RAM, set the VM RAM high enough that Linux has at
least 32 GiB available after starting Docker. For example, a 48 GiB guest
on a Windows machine with 64 GiB of physical RAM leaves room for the host.
Set VM swap to zero for this trial. WSL reads the global VM settings from
Windows' `%UserProfile%\.wslconfig`. Apply any configuration change in
the approved WSL maintenance window. A restart affects running WSL
distributions. [Microsoft WSL configuration](https://learn.microsoft.com/en-us/windows/wsl/wsl-config/)

An example configuration for a host with sufficient RAM is:

```ini
[wsl2]
memory=48GB
swap=0
```

Use the Docker command-line client against the local Linux Engine. Confirm the
server operating system, memory and cgroup version before building. The
runner refuses Docker Desktop and verifies the actual cgroup from Linux.
[Docker Engine on Ubuntu](https://docs.docker.com/engine/install/ubuntu/) · [Resource limits](https://docs.docker.com/engine/containers/resource_constraints/)

Use the Linux filesystem in the WSL virtual disk for the checkout and
output. Provision several hundred GiB of free space for the full trial.
Keep separate capacity for baseline results and temporary comparison data.
This is a planning allowance, since the full project's peak space has
yet to be measured. Confirm free space both inside Linux and on the Windows
volume that holds the WSL virtual disk. Keep every trial in a new directory.
The runner records filesystem usage before and after the CLI stages,
and samples allocated output and scratch bytes during the run.

## Build and execute

Set these variables to absolute paths on the WSL Linux filesystem. Supply
the reviewed full SHA from the PR. The Dockerfile installs R, its Core
dependencies, Python, Git, tcsh and GNU time into a disposable image.
Use the same image ID for both sides of a comparison. For a reproducible
image rebuild, pass the chosen immutable Debian base digest as `BASE` and
retain the built image ID and dependency inventory.

```sh
export NEO_FIXED_HEAD='<reviewed full SHA>'
export NEO_WSL_DOCKER_CONTEXT=default
CHECKOUT="$HOME/neo-wgs-fixed"
OUTPUT="$HOME/neo-acceptance/trial-32g"
mkdir -p "$(dirname "$OUTPUT")"

git clone https://github.com/hase62/Neoantimon2.git "$CHECKOUT"
git -C "$CHECKOUT" checkout --detach "$NEO_FIXED_HEAD"

docker --context "$NEO_WSL_DOCKER_CONTEXT" info --format '{{.OperatingSystem}} {{.CgroupVersion}} {{.MemTotal}}'
docker --context "$NEO_WSL_DOCKER_CONTEXT" build \
  -t neo-wgs-acceptance - < "$CHECKOUT/scripts/development/wgs-acceptance.Dockerfile"
export NEO_ACCEPT_IMAGE="$(docker --context "$NEO_WSL_DOCKER_CONTEXT" image inspect --format '{{.Id}}' neo-wgs-acceptance)"
docker --context "$NEO_WSL_DOCKER_CONTEXT" run --rm --network none \
  "$NEO_ACCEPT_IMAGE" dpkg-query -W > "$(dirname "$OUTPUT")/dependency-versions.tsv"

sh "$CHECKOUT/scripts/development/wsl2_wgs_acceptance.sh" "$OUTPUT"
```

The analysis container runs offline with a 1 CPU quota, 32 GiB RAM,
zero swap, and the host cgroup namespace so the verifier can inspect
the ancestor limits. The checkout mount is read-only. The runner builds
the package into a SHA-specific library inside the new output. It records
the locally built image ID and Docker's final exit and OOM states.

## Verify the outcome

A successful trial has `full-32g/acceptance.json`. The host writes it
atomically after the container exits. The checks require successful
prepare, preflight, run and separate reopen, verified results and report,
at least 710,000 materialized Events, at least 110,000 unique queries in a
logical Class I allele batch, at least 17,750,000 Evidence metrics, and
evaluated WT pairs. Output inventory checks cover the standard report and
interoperability payload. Unreadable counters, a lower ancestor limit,
an OOM counter increase, a container OOM, or a failed stage prevent receipt
publication. An absent receipt leaves the trial unaccepted. Inspect
`container.exit`, `container-state.json`, `container.log`, the per-stage
files in `full-32g/steps` and the time series under `full-32g/memory`.
Retain the input SHA-256 inventory, Core SHA, module logs and generated
project with the receipt.

## Compare scientific results

Use the same generated fixture inputs and options for both versions.
The generator emits configurations with separate `baseline` and
`candidate` work directories. Preserve their shared input and reference
paths and hashes. Install the baseline into its own library. Run the
four CLI stages using the immutable image from the trial. If the old
product exhausts the 32 GiB cgroup, keep its failure evidence and use a
larger independent memory limit for the baseline, or compare the
verified completed checkpoints and report the comparison as partial.
Run all comparators outside the timed CLI trial. To reproduce the baseline
against the same fixture, set the approved baseline memory value after
checking Linux's available RAM. The example below takes the baseline from
the public commit used for this PR. The original fixture and prediction
settings are reused.

```sh
BASE_SHA=c3d9a8b05b9da459cca41a5539a03c8b7261b104
BASE_CHECKOUT="$HOME/neo-wgs-baseline"
BASE_MEM=32g
git clone https://github.com/hase62/Neoantimon2.git "$BASE_CHECKOUT"
git -C "$BASE_CHECKOUT" checkout --detach "$BASE_SHA"

docker --context "$NEO_WSL_DOCKER_CONTEXT" run --network none \
  --cpus 1 --memory "$BASE_MEM" --memory-swap "$BASE_MEM" --cgroupns host \
  --user "$(id -u):$(id -g)" --env "BASE_SHA=$BASE_SHA" \
  --mount "type=bind,source=$BASE_CHECKOUT,target=/baseline,readonly" \
  --mount "type=bind,source=$CHECKOUT,target=/core,readonly" \
  --mount "type=bind,source=$OUTPUT,target=/results" "$NEO_ACCEPT_IMAGE" sh -ec '
    test "$(git -C /baseline rev-parse HEAD)" = "$BASE_SHA"
    mkdir /results/baseline-source /results/baseline-tmp
    git -C /baseline archive "$BASE_SHA" | tar -xf - -C /results/baseline-source
    export TMPDIR=/results/baseline-tmp
    export NEO_WORKFLOW_R_LIB=/results/baseline-library
    /results/baseline-source/scripts/neoantimon2 bootstrap
    printf "%s\n" "$BASE_SHA" > "$NEO_WORKFLOW_R_LIB/Neoantimon2/setup/workflow-source.txt"
    config=/results/full-32g/fixture/baseline.json
    sh /core/scripts/development/run_wgs_acceptance.sh "$config" /results/baseline-steps
  '
```

Keep the original receipt and results. The comparison uses the mounted
paths that the manifests record. Select a new comparison directory for each
attempt.

```sh
docker --context "$NEO_WSL_DOCKER_CONTEXT" run --network none \
  --user "$(id -u):$(id -g)" --env "NEO_FIXED_HEAD=$NEO_FIXED_HEAD" \
  --mount "type=bind,source=$CHECKOUT,target=/core,readonly" \
  --mount "type=bind,source=$OUTPUT,target=/results" "$NEO_ACCEPT_IMAGE" sh -ec '
    fixture=/results/full-32g/fixture
    compare=/results/comparison
    mkdir "$compare"
    export TMPDIR="$compare"
    export NEO_WORKFLOW_R_LIB="/results/full-32g/library-$NEO_FIXED_HEAD"
    Rscript /core/scripts/development/compare_wgs_checkpoints.R \
      "$fixture/baseline/project" "$fixture/candidate/project" > "$compare/checkpoints.json"
    python3 /core/scripts/development/compare_wgs_report_records.py \
      "$fixture/baseline/report" "$fixture/baseline/project" \
      "$fixture/candidate/report" "$fixture/candidate/project" --scratch "$compare" \
      > "$compare/report-records.json"
  '
```

The typed checkpoint comparator verifies the registered Event import
artifact in its actual JSON or RDS representation. It spills legacy RDS
checkpoint slices one side at a time, then compares their ordered typed
records. With partitioned input Evidence, it verifies the registered parts
and compares event records, all metric rows and candidate links without
assembling the full Evidence objects. A legacy monolithic Evidence file
requires capacity to open the original objects. The all-record report
comparator verifies both inventories and uses SQLite to compare every table.
Different physical NetMHCpan batches
can change the raw file and row references in otherwise equal records.
The strict comparator reports those differences. For a strict comparison
with a legacy unpartitioned baseline, use a separate candidate output with
`NEO_PREDICTION_BATCH_QUERIES=0` and keep that run distinct from the measured
32 GiB run. The generation and acceptance conditions for the 32 GiB trial
stay fixed. Retain failures, differing paths and raw hashes in the audit.
Use the [standard workflow](standard-workflow.md#wgs-prediction-memory) for
the native predictor equivalence scope and site acceptance prerequisites.
