#!/bin/bash
# Collect the logs needed to diagnose a failed BDBV (bdbv-genepi-nf) run in GLACIER into ONE text file.
# Read-only: it only reads files and writes the report. It does not include sequence data.
# The report contains sample IDs and local paths: check it before sharing.
#
# Usage:
#   bash collect_glacier_logs.sh                      # uses the most recently changed GLACIER instance
#   bash collect_glacier_logs.sh <instance-folder>    # a specific instance folder
#   bash collect_glacier_logs.sh <instance-folder> <report-file>
#
# Works with the macOS default bash (3.2).

GLACIER_ROOT="${GLACIER_ROOT:-$HOME/Documents/GLACIER}"

inst="${1:-}"
if [ -z "$inst" ]; then
  # most recently changed instance folder: instances/<org>/<workflow@version>/<name>
  inst=$(ls -dt "$GLACIER_ROOT"/instances/*/*/*/ 2>/dev/null | head -1)
  inst="${inst%/}"
fi
if [ -z "$inst" ] || [ ! -d "$inst" ]; then
  echo "No instance folder found. Give it as the first argument, for example:" >&2
  echo "  bash $0 \"$GLACIER_ROOT/instances/artic-network/bdbv-genepi-nf@v1.0.10/<name>\"" >&2
  exit 1
fi
inst="${inst%/}"
name=$(basename "$inst")
report="${2:-$PWD/glacier_debug_${name}_$(date +%Y%m%d_%H%M%S).txt}"

# the matching output folder: .../instances/... -> .../output/...
outdir=$(printf '%s' "$inst" | sed 's#/instances/#/output/#')

section() { printf '\n\n==================== %s ====================\n' "$1"; }
show_file() {  # show_file <path> [max lines, default all]
  if [ -f "$1" ]; then
    printf '\n----- %s -----\n' "$1"
    if [ -n "${2:-}" ]; then tail -n "$2" "$1"; else cat "$1"; fi
  else
    printf '\n----- %s: NOT FOUND -----\n' "$1"
  fi
}

{
  echo "BDBV / GLACIER debug report"
  echo "Collected: $(date)"
  echo "Instance folder: $inst"
  echo "Output folder:   $outdir"

  section "1. MACHINE, DOCKER AND GLACIER VERSION"
  sw_vers 2>/dev/null
  uname -m
  echo "RAM (bytes): $(sysctl -n hw.memsize 2>/dev/null)"
  echo "CPUs: $(sysctl -n hw.ncpu 2>/dev/null)"
  echo
  echo "GLACIER app version:"
  /usr/libexec/PlistBuddy -c "Print CFBundleShortVersionString" /Applications/GLACIER.app/Contents/Info.plist 2>/dev/null || echo "not found in /Applications"
  echo
  echo "Docker:"
  docker info --format 'CPUs={{.NCPU}} MemoryBytes={{.MemTotal}} OS={{.OperatingSystem}} Arch={{.Architecture}}' 2>&1
  echo
  echo "Is the GLACIER folder inside a cloud-sync folder? (OneDrive, iCloud, Dropbox, Google Drive)"
  ( cd "$inst" 2>/dev/null && pwd -P )
  echo
  echo "Standalone nextflow on PATH (not necessarily the one GLACIER uses):"
  nextflow -version 2>&1 | head -5

  section "2. HOW GLACIER LAUNCHED THE RUN"
  show_file "$inst/glacier-params.json"
  show_file "$inst/glacier-profile.json"
  show_file "$inst/nextflow.config"
  show_file "$inst/user.config"
  echo
  echo "Files in the instance folder:"
  ls -la "$inst"

  section "3. RUN LOG (written by the pipeline)"
  found=0
  for f in "$outdir"/*.run_log.txt; do
    if [ -f "$f" ]; then found=1; show_file "$f"; fi
  done
  [ "$found" = 0 ] && echo "No *.run_log.txt in $outdir"

  section "4. NEXTFLOW LOG (first 40 lines: Nextflow version, config files, profile)"
  if [ -f "$inst/nextflow.log" ]; then
    head -40 "$inst/nextflow.log"
  else
    echo "$inst/nextflow.log NOT FOUND"
  fi

  section "5. NEXTFLOW LOG (errors and work dirs)"
  if [ -f "$inst/nextflow.log" ]; then
    grep -n -E "Work dir:|terminated with an error|Command exit status|exit status|OutOfMemory|killed|137|Caused by|ERROR|WARN.*memory" "$inst/nextflow.log" | tail -80
  fi

  section "5b. OLDER NEXTFLOW LOGS (nextflow.log.1, .2, ...): the real run is often in one of these"
  # a later -resume attempt rotates the earlier logs to nextflow.log.N, so the run that failed may not be nextflow.log
  for old in "$inst"/nextflow.log.[0-9]*; do
    [ -f "$old" ] || continue
    printf '\n----- %s (modified %s) -----\n' "$old" "$(stat -f '%Sm' "$old" 2>/dev/null)"
    head -n 3 "$old" | cut -c1-400
    grep -n -E "Work dir:|terminated with an error|Command exit status|exit status|OutOfMemory|Killed|Cannot connect to the Docker|Caused by|ERROR|Retrying|retry" "$old" | cut -c1-400 | tail -40
  done

  section "6. NEXTFLOW LOG (last 150 lines)"
  show_file "$inst/nextflow.log" 150

  section "7. EVERY RACCOON TASK (all attempts): command, exit code, memory flag, state file size"
  rc=0
  for cs in "$inst"/work/*/*/.command.sh; do
    [ -f "$cs" ] || continue
    grep -q "raccoon tree-qc" "$cs" 2>/dev/null || continue
    rc=1
    d=$(dirname "$cs")
    printf '\n##### %s #####\n' "$d"
    echo "exit code: $(cat "$d/.exitcode" 2>/dev/null || echo 'no .exitcode file')"
    echo "-- docker run line / memory flag from .command.run:"
    grep -E "docker run|--memory|--platform" "$d/.command.run" 2>/dev/null | head -5
    echo "-- command:"
    cat "$cs"
    echo "-- folder listing (sizes; the .state file is the one that matters):"
    ls -lL "$d"
    echo "-- .command.err (last 40 lines):"
    tail -n 40 "$d/.command.err" 2>/dev/null
    echo "-- .command.log (last 20 lines):"
    tail -n 20 "$d/.command.log" 2>/dev/null
  done
  [ "$rc" = 0 ] && echo "No raccoon task folder found under $inst/work"

  section "8. ALL OTHER FAILED TASKS (exit code not 0)"
  for ec in "$inst"/work/*/*/.exitcode; do
    [ -f "$ec" ] || continue
    code=$(cat "$ec" 2>/dev/null)
    [ "$code" = "0" ] && continue
    d=$(dirname "$ec")
    grep -q "raccoon tree-qc" "$d/.command.sh" 2>/dev/null && continue
    printf '\n##### %s  (exit %s) #####\n' "$d" "$code"
    echo "-- first lines of the command:"
    head -n 5 "$d/.command.sh" 2>/dev/null
    echo "-- .command.err (last 15 lines):"
    tail -n 15 "$d/.command.err" 2>/dev/null
  done

  section "9. TRACE FILE (requested vs peak memory per task)"
  show_file "$outdir/execution/trace.txt"

  section "END"
} > "$report" 2>&1

echo "Wrote: $report"
echo "Size:  $(wc -c < "$report") bytes"
echo "Please check it for anything you do not want to share (sample IDs, folder names) before sending."
