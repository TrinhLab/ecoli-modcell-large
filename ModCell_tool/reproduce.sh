#!/bin/bash
# Master script to rebuild ModCell and re-run the ecoli_gem_148 (micro-glc) pipeline.
# See README.md. Run ONE step at a time:
#
#   export BUILD_ROOT=/path/for/compiled/code      # outside ModCell_tool, never the original study folders
#   export CASE_DIR=/path/for/new/case_folder      # must be outside this repository
#   export GLPK_DIR=/path/to/glpk-4.65             # built GLPK 4.65
#   bash reproduce.sh build                        # 1. compile modcell (C) and modcell3 (C++)
#   bash reproduce.sh evolve <alpha> <beta>        # 2. MOEA run (needs Slurm allocation, MPI)
#   bash reproduce.sh modmin <merged.csv|pop...>   # 3. module minimization + coalesce + shift
#   bash reproduce.sh delmin                       # 4. deletion minimization
#
# Nothing is written inside ModCell_tool. Existing result folders are never touched:
# the script aborts if CASE_DIR/BUILD_ROOT point into the original study tree.

set -euo pipefail

TOOL_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ORIGINAL_CASE_DIR="$(dirname "$TOOL_DIR")"

# ---- Settings (override via environment) -------------------------------------------------
GLPK_DIR="${GLPK_DIR:-}"                                       # GLPK 4.65 source tree, already built (src/.libs/libglpk.a)
HPC3_VARIANT="${HPC3_VARIANT:-may2026}"                        # may2026 (076fac3) | main (2bdf46d)
NTASKS="${NTASKS:-48}"                                         # MPI ranks for evolve (original: 48)
PROBLEM_NAME="micro-glc"                                       # fixed: module_min_uni.sh hard-codes Problems/micro-glc
# -------------------------------------------------------------------------------------------

# Make user-supplied directories absolute (the scripts change directory)
for dir_var in BUILD_ROOT CASE_DIR GLPK_DIR; do
  if [ -n "${!dir_var:-}" ]; then printf -v "$dir_var" '%s' "$(realpath -m "${!dir_var}")"; fi
done

die() { echo "ERROR: $*" >&2; exit 1; }

require_safe_dir() {  # $1 = variable name, $2 = value
  [ -n "$2" ] || die "$1 is not set"
  local resolved; resolved="$(realpath -m "$2")"
  case "$resolved/" in
    "$ORIGINAL_CASE_DIR"/*|"$TOOL_DIR"/*) die "$1=$resolved is inside the original study folder or ModCell_tool. Choose another location." ;;
  esac
}

hpc3_source_dir() {
  case "$HPC3_VARIANT" in
    may2026) echo "$TOOL_DIR/modcell-hpc3_076fac3_may2026" ;;
    main)    echo "$TOOL_DIR/modcell-hpc3_main_2bdf46d" ;;
    *) die "HPC3_VARIANT must be may2026 or main" ;;
  esac
}

build() {
  require_safe_dir BUILD_ROOT "${BUILD_ROOT:-}"
  command -v mpicc >/dev/null && command -v mpic++ >/dev/null || die "mpicc/mpic++ not found: run 'module load openmpi'"
  [ -n "$GLPK_DIR" ] || die "GLPK_DIR is not set"
  [ -f "$GLPK_DIR/src/.libs/libglpk.a" ] || die "GLPK static lib not found: $GLPK_DIR/src/.libs/libglpk.a (build GLPK 4.65 first)"

  mkdir -p "$BUILD_ROOT"
  # Makefiles call 'git rev-parse HEAD' for the version string; outside git it is empty and
  # compilation breaks, so we pass the commit hash explicitly (same quoting as the Makefile).
  local hpc_commit hpc3_commit
  hpc_commit="$(cat "$TOOL_DIR/modcell-hpc/HEAD_commit.txt")"
  case "$HPC3_VARIANT" in may2026) hpc3_commit=076fac3 ;; main) hpc3_commit=2bdf46d ;; esac

  # modcell (C, MPI, GLPK): evolution + module minimization
  rm -rf "$BUILD_ROOT/modcell-hpc"; cp -r "$TOOL_DIR/modcell-hpc" "$BUILD_ROOT/modcell-hpc"
  mkdir -p "$BUILD_ROOT/modcell-hpc/src/obj"
  make -C "$BUILD_ROOT/modcell-hpc/src" \
       GLPK_INC="$GLPK_DIR/src" GLPK_DIR="$GLPK_DIR" \
       MODCELL_V_STRING="'\"$hpc_commit\"'"

  # modcell3 (C++, MPI, GLPK + commercial solvers auto-detected): deletion minimization
  rm -rf "$BUILD_ROOT/modcell-hpc3"; cp -r "$(hpc3_source_dir)" "$BUILD_ROOT/modcell-hpc3"
  mkdir -p "$BUILD_ROOT/modcell-hpc3/src/obj"
  make -C "$BUILD_ROOT/modcell-hpc3/src" GLPK_DIR="$GLPK_DIR" \
       MODCELL_V_STRING="'\"$hpc3_commit\"'"

  # libdom (python helper used by csv2pop/pop2csv); requires gcc
  make -C "$BUILD_ROOT/modcell-hpc/io/libdom"

  # Follow-up runs call $MODCELLHPC3_PATH/{io,tools}; reuse the modcell-hpc copies
  local entry
  for entry in "$BUILD_ROOT/modcell-hpc/io/"*; do
    [ -e "$BUILD_ROOT/modcell-hpc3/io/$(basename "$entry")" ] || cp -r "$entry" "$BUILD_ROOT/modcell-hpc3/io/"
  done
  cp -r "$BUILD_ROOT/modcell-hpc/tools" "$BUILD_ROOT/modcell-hpc3/tools"
  echo "Built: $BUILD_ROOT/modcell-hpc/src/modcell and $BUILD_ROOT/modcell-hpc3/src/modcell3"
}

setup_env() {
  require_safe_dir BUILD_ROOT "${BUILD_ROOT:-}"
  require_safe_dir CASE_DIR "${CASE_DIR:-}"
  export MODCELLHPC_PATH="$BUILD_ROOT/modcell-hpc"
  export PYTHONPATH="$MODCELLHPC_PATH/io/libdom${PYTHONPATH:+:$PYTHONPATH}"
  [ -x "$MODCELLHPC_PATH/src/modcell" ] || die "Run 'build' first"
  [ -f "$CASE_DIR/Problems/$PROBLEM_NAME/modelidmap.csv" ] || die "Missing problem folder: $CASE_DIR/Problems/$PROBLEM_NAME (copy the MPS problem inputs there, read-only copy; see README)"
  command -v python >/dev/null || die "Activate the python env first (see README)"
  mkdir -p "$CASE_DIR/work"; cd "$CASE_DIR/work"   # scripts write temp files in the cwd; give modmin absolute paths
}

evolve() {  # $1 alpha, $2 beta
  [ $# -eq 2 ] || die "usage: reproduce.sh evolve <alpha> <beta>"
  setup_env
  command -v srun >/dev/null || die "srun not found: run inside a Slurm allocation (salloc/sbatch)"
  local run_file="$CASE_DIR/work/run_file_a$1_b$2.csv"
  sed -e "s#@CASE_DIR@#$CASE_DIR#g" -e "s#,6,2,200,#,$1,$2,200,#" \
      "$TOOL_DIR/scripts/run_file_template.csv" > "$run_file"
  NTASKS="$NTASKS" bash "$TOOL_DIR/scripts/ecoli_gem_pipeline_gem150.sh" "$run_file" "$CASE_DIR/work/time_log_a$1_b$2.log"
}

modmin() {  # args: one or more .csv files named like wGCP-6-2_200_100000000-nd.csv or a6_b2.csv
  [ $# -ge 1 ] || die "usage: reproduce.sh modmin <input.csv> [...]"
  setup_env
  bash "$TOOL_DIR/scripts/module_min_uni.sh" "$CASE_DIR" "$@"
}

delmin() {
  setup_env
  export RESULTS_DIR="$CASE_DIR/Analysis/universal/results/"
  export PROBLEM_DIR="$CASE_DIR/Problems/$PROBLEM_NAME/"
  export MODCELL_BIN="$BUILD_ROOT/modcell-hpc3/src/modcell3"
  [ -x "$MODCELL_BIN" ] || die "Run 'build' first"
  bash "$TOOL_DIR/scripts/del_min_uni.sh"
}

step="${1:-}"; shift || true
case "$step" in
  build)  build ;;
  evolve) evolve "$@" ;;
  modmin) modmin "$@" ;;
  delmin) delmin ;;
  *) sed -n 2,14p "${BASH_SOURCE[0]}"; exit 1 ;;
esac
