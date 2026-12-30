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
  -t neo-wgs-acceptance -f "$CHECKOUT/scripts/development/wgs-acceptance.Dockerfile" "$CHECKOUT"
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
Run all comparators outside the timed CLI trial.

```sh
FIXTURE="$OUTPUT/full-32g/fixture"
COMPARE="$OUTPUT/comparison"
mkdir "$COMPARE"
# Run these in Linux with the verified packages and both completed outputs.
export NEO_WORKFLOW_R_LIB="$OUTPUT/full-32g/library-$NEO_FIXED_HEAD"
Rscript "$CHECKOUT/scripts/development/compare_wgs_checkpoints.R" \
  "$FIXTURE/baseline/project" "$FIXTURE/candidate/project" > "$COMPARE/checkpoints.json"
python3 "$CHECKOUT/scripts/development/compare_wgs_report_records.py" \
  "$FIXTURE/baseline/report" "$FIXTURE/baseline/project" \
  "$FIXTURE/candidate/report" "$FIXTURE/candidate/project" --scratch "$COMPARE" \
  > "$COMPARE/report-records.json"
```

Run the comparisons inside a container with the same fixture mount layout
when manifest paths refer to the internal container paths. The typed
checkpoint comparator verifies hashes and compares ordered records and RDS
fields. The all-record report comparator verifies both inventories and
uses SQLite to compare every table. Different physical NetMHCpan batches
can change the raw file and row references in otherwise equal records.
The strict comparator reports those differences. For a strict comparison
with a legacy unpartitioned baseline, use a separate candidate output with
`NEO_PREDICTION_BATCH_QUERIES=0` and keep that run distinct from the measured
32 GiB run. The generation and acceptance conditions for the 32 GiB trial
stay fixed. Retain failures, differing paths and raw hashes in the audit.
Use the [standard workflow](standard-workflow.md#wgs-prediction-memory) for
the native predictor equivalence scope and site acceptance prerequisites.
