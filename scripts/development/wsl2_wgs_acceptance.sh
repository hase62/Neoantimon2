#!/bin/sh
# Host-side launcher. The only bind mounts are the clean public checkout
# and the new output parent. Verify Docker's final state before publishing.
set -eu
umask 077
[ "$#" -eq 1 ] || { printf '%s\n' 'Usage: wsl2_wgs_acceptance.sh NEW_OUTPUT_PARENT' >&2; exit 64; }
: "${NEO_FIXED_HEAD:?Set the reviewed full SHA}" "${NEO_ACCEPT_IMAGE:?Set the local Linux image ID}"
root=$(CDPATH= cd -- "$(dirname -- "$0")/../.." && pwd)
[ "$(git -C "$root" rev-parse HEAD)" = "$NEO_FIXED_HEAD" ] || exit 64
[ -z "$(git -C "$root" status --porcelain)" ] || exit 64
grep -qi 'microsoft' /proc/sys/kernel/osrelease || { printf '%s\n' 'Expected WSL2' >&2; exit 64; }
context=${NEO_WSL_DOCKER_CONTEXT:-default}
engine() { docker --context "$context" "$@"; }
server=$(engine info --format '{{.OperatingSystem}} {{.Name}} {{.CgroupVersion}}')
if printf '%s\n' "$server" | grep -Eiq 'docker desktop|docker-desktop'; then
    printf '%s\n' 'Use Docker Engine in WSL2' >&2
    exit 64
fi
[ "${server##* }" = 2 ] || { printf '%s\n' 'Expected cgroup v2' >&2; exit 64; }
image=$(engine image inspect --format '{{.Id}}' "$NEO_ACCEPT_IMAGE")
case "$1" in /*) ;; *) exit 64 ;; esac
parent=$(CDPATH= cd -- "$(dirname -- "$1")" && pwd -P)
target=$parent/$(basename -- "$1")
case "$target/" in "$root/"*|/mnt/[a-z]/*) exit 64 ;; esac
mkdir "$target"
printf '%s\n' "$server" > "$target/engine.txt"
printf '%s\n' "$image" > "$target/image.txt"
engine image inspect "$image" > "$target/image.json"
container=neo-wgs32-$(date -u '+%Y%m%d%H%M%S')-$$
echo "$container" > "$target/container.name"
code=0
engine run --pull=never --name "$container" --network none --cpus 1 --memory 32g --memory-swap 32g \
    --cgroupns host --user "$(id -u):$(id -g)" \
    --mount "type=bind,source=$root,target=/core,readonly" \
    --mount "type=bind,source=$target,target=/results" \
    --env "NEO_FIXED_HEAD=$NEO_FIXED_HEAD" "$image" \
    sh /core/scripts/development/run_global_memory_acceptance.sh full /results/full-32g \
    > "$target/container.log" 2>&1 || code=$?
printf '%s\n' "$code" > "$target/container.exit"
engine inspect --format '{{json .State}}' "$container" > "$target/container-state.json"
[ "$code" -eq 0 ] || exit "$code"
python3 "$root/scripts/development/verify_global_memory_acceptance.py" full "$target/full-32g" \
    --container-state "$target/container-state.json" --publish
