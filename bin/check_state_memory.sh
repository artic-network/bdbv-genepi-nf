#!/usr/bin/env bash
# Stop a raccoon / adar_mask task at once, with a clear message, when the memory Docker (or the machine) has is
# below what the ancestral-state file needs. Otherwise the container is killed (exit 137) after minutes of work.
#
# Usage: check_state_memory.sh <statefile> [factor]
#   factor: needed memory as a multiple of the file size (default 6, just above the largest measured use of 5.4).
# Exit status 99 means "not enough memory"; nextflow.config does not retry that. MEMINFO_FILE is for testing.
# /proc/meminfo inside a Docker container shows the total memory of the Docker VM, so this sees Docker Desktop's limit.
set -euo pipefail

statefile="$1"
factor="${2:-6}"
meminfo="${MEMINFO_FILE:-/proc/meminfo}"

state_mb=$(( $(wc -c < "$statefile") / 1048576 ))
need_mb=$(( state_mb * factor ))
avail_mb=$(awk '/^MemTotal:/ {print int($2 / 1024)}' "$meminfo")

if [ "$avail_mb" -lt "$need_mb" ]; then
  recommended_gb=$(( (state_mb * 8 + 1023) / 1024 ))
  echo "ERROR: this step needs about ${need_mb} MB of memory for the ${state_mb} MB ancestral-state file, but Docker (or this machine) has only ${avail_mb} MB." >&2
  echo "Increase the memory available to Docker (Docker Desktop: Settings > Resources > Memory) to at least ${recommended_gb} GB, then run again with resume." >&2
  exit 99
fi
