#!/usr/bin/env bash
# Trusted G1 replay. Run from the project root with a new output directory.
set -euo pipefail
if [[ $# != 2 ]]; then
  echo 'Usage: bash g1/run_checks.sh NEW_OUTPUT PRIVATE_ROW_STORE' >&2
  exit 2
fi
out=$1
rows=$2
umask 077
mkdir -p -- "$(dirname -- "$out")"
mkdir -- "$out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export LC_ALL=C.UTF-8
exec 3>"$out/commands.log"
BASH_XTRACEFD=3
set -x
{
  date --iso-8601=seconds
  pwd -P
  uname -srmo
  cat /etc/os-release
  nproc
  awk '/^MemTotal:/{print}' /proc/meminfo
  .venv/bin/python --version
  .venv/bin/python -m pip freeze
  strace --version | head -n 1
  git rev-parse HEAD
} > "$out/environment.txt"
sha256sum g1/*.py g1/*.sh g1/requirements.txt > "$out/source.sha256"

trace_step() {
  local name=$1
  shift
  strace -f -qq -yy -s 1 -e trace=openat,pread64,connect -o "$out/$name.strace" \
    .venv/bin/python -B "$@" > "$out/$name.stdout" 2> "$out/$name.stderr"
  gzip -n "$out/$name.strace"
}
trace_step verify -m g1.acquire --offline
trace_step ingest -m g1.ingest --target "$rows"
trace_step access -m g1.check_access "$out" --data "$rows"
trace_step geometry -m g1.calibrate "$out" --data "$rows"
# Fresh processes, serial execution, no tracing overhead on timing runs.
for trial in 1 2 3; do
  for n in 128 256 512; do
    .venv/bin/python -B -m g1.calibrate "$out" --data "$rows" --benchmark "$n" >> "$out/grid.jsonl"
  done
done
.venv/bin/python -B -m g1.audit "$out" "$rows" > "$out/audit.json"
date --iso-8601=seconds >> "$out/environment.txt"
