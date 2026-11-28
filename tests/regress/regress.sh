#!/usr/bin/env bash
# Bitwise regression check of the working tree against a reference tree. Normally run through
# `make regress`, which passes the Makefile's compiler and flags.
#
# Both trees are built into tests/out/build/ with this directory's regress_hook.hh force-included
# into the drivers, so each run replaces solve() by the same phase sequence and writes a
# full-precision dump of the final state. The reference runs each case once, at the first count
# in THREADS; the working tree runs it at every count in THREADS, and a working-tree build with
# -DLBRMT_EXTRAP_NODES_PER_THREAD=1 (the extrap() thread cap removed, so small cases use the
# row-band build too) runs it at every count in FORCED_THREADS. Every run is compared with the
# reference run by compare_dump, one line per case and thread count. The hook, the comparison
# and the case cfgs always come from the working tree, so REF may predate the harness.
#
# Environment (default in brackets):
#   REGRESS_CXX     compiler command with its OpenMP flag [g++ -fopenmp]
#   REGRESS_CFLAGS  compiler flags [-Wall -ansi -pedantic -O3]
#   REGRESS_LD      command that links the drivers [REGRESS_CXX]
#   REGRESS_LDFLAGS libraries added to the drivers' link [none]
#   REF             git ref, or a directory holding src/, to compare against [HEAD]
#   THREADS         thread counts for the working tree [1 6]
#   FORCED_THREADS  thread counts for the forced-band build; empty to skip [6]
#   CASES           cases from tests/regress/cfg [ldc settle settlec mix rotate crowd4]
#   REGRESS_KEEP_ORDER  1 to dump ref_maps in list order instead of sorted by id
#   COMPARE_OPTS    options for compare_dump, e.g. "--max-layer 5 --ignore-layer-detF" []
#   RESTART         1 to also resume each case from a checkpoint at half its steps []
#
# Exit status 0 when every run is bitwise identical to the reference, 1 otherwise.
set -uo pipefail

here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
out=$root/tests/out
cxx=${REGRESS_CXX:-g++ -fopenmp}
flags=${REGRESS_CFLAGS:--Wall -ansi -pedantic -O3}
ld=${REGRESS_LD:-$cxx}
ldflags=${REGRESS_LDFLAGS:-}
ref=${REF:-HEAD}
threads=${THREADS:-1 6}
forced_threads=${FORCED_THREADS-6}
cases=${CASES:-ldc settle settlec mix rotate crowd4}
compare_opts=${COMPARE_OPTS:-}
restart=${RESTART:-}

die() { echo "regress: $*" >&2; exit 1; }

# The driver and the step count (empty: the cfg's niters) of a case
case_info() {
    case $1 in
        ldc|settle|settlec|crowd4) exe=sim_fsi; steps=;;
        mix) exe=sim_mix; steps=;;
        mix169) exe=sim_mix; steps=;;
        rotate) exe=sim_rotate; steps=300;;
        *) die "unknown case '$1' (known: ldc settle settlec crowd4 mix mix169 rotate)";;
    esac
}

for nt in $threads $forced_threads; do
    case $nt in ''|*[!0-9]*|0) die "thread count '$nt' is not a positive integer";; esac
done
[ -n "$threads" ] || die "THREADS is empty"
for c in $cases; do case_info "$c"; done
set -- $threads
ref_threads=$1

# Locate the reference sources
mkdir -p "$out" || die "cannot create $out"
if [ -d "$ref/src" ]; then
    ref_root=$(cd "$ref" && pwd)
    ref_desc="directory $ref_root"
else
    commit=$(git -C "$root" rev-parse --verify --quiet "$ref^{commit}") || die "'$ref' is not a git ref or a directory holding src/"
    ref_root=$out/src/ref
    rm -rf "$ref_root" && mkdir -p "$ref_root" || die "cannot create $ref_root"
    git -C "$root" archive "$commit" src | tar -x -C "$ref_root" || die "cannot extract src/ of $ref"
    ref_desc="$ref ($(git -C "$root" rev-parse --short "$commit"))"
fi

# Build the library and the three drivers of a tree with the hook force-included.
# Arguments: label, tree root, extra flags. Writes tests/out/build/<label>/ and its build.log.
build() {
    local label=$1 src=$2/src extra=$3 dir=$out/build/$1 objs= s
    rm -rf "$dir" && mkdir -p "$dir" || return 1
    {
        echo "$cxx $flags $extra"
        for s in "$src"/*.cc; do
            case $(basename "$s") in sim_*) continue;; esac
            $cxx $flags $extra -c -o "$dir/$(basename "$s" .cc).o" "$s" || return 1
            objs="$objs $dir/$(basename "$s" .cc).o"
        done
        for s in sim_fsi sim_mix sim_rotate; do
            $cxx $flags $extra -I"$src" -include "$here/regress_hook.hh" -c -o "$dir/$s.o" "$src/$s.cc" || return 1
            $ld $flags $extra -o "$dir/$s" "$dir/$s.o" $objs $ldflags || return 1
        done
    } > "$dir/build.log" 2>&1
}

# Report a build's warnings, or its log and a failure
check_build() {
    local label=$1 status=$2 log=$out/build/$1/build.log
    if [ "$status" -ne 0 ]; then
        cat "$log" >&2
        die "the $label build failed"
    fi
    if grep -q 'warning:' "$log"; then
        echo "regress: the $label build has warnings:"
        grep 'warning:' "$log" | sort -u
    fi
}

echo "regress: working tree $root vs $ref_desc"
echo "regress: $cxx $flags; cases: $cases"
mkdir -p "$out/bin" || die "cannot create $out/bin"
$cxx $flags -o "$out/bin/compare_dump" "$here/compare_dump.cc" || die "cannot build compare_dump"

# Build the trees concurrently
build ref "$ref_root" "" & ref_pid=$!
build work "$root" "" & work_pid=$!
if [ -n "$forced_threads" ]; then
    build forced "$root" "-DLBRMT_EXTRAP_NODES_PER_THREAD=1" & forced_pid=$!
fi
wait $ref_pid; ref_status=$?
wait $work_pid; work_status=$?
check_build ref $ref_status
check_build work $work_status
if [ -n "$forced_threads" ]; then
    wait $forced_pid; check_build forced $?
fi

# Run one case with one build. Arguments: label, case, thread count. The cfg is copied into the
# run directory, so the driver's output lands in tests/out/run/ too.
run() {
    local label=$1 c=$2 nt=$3 dir=$out/run/$1/$2.t$3
    case_info "$c"
    rm -rf "$dir" && mkdir -p "$dir" || return 1
    cp "$here/cfg/$c.cfg" "$dir/$c.cfg" || return 1
    env OMP_NUM_THREADS="$nt" REGRESS_DUMP="$dir/$c.bin" ${steps:+REGRESS_STEPS=$steps} \
        "$out/build/$label/$exe" -m "$dir/$c.cfg" > "$dir/$c.log" 2>&1
}

# The ms/step of a run, from its log
ms_per_step() {
    sed -n 's/^REGRESS steps .* ms\/step \([0-9.]*\).*/\1/p' "$1"
}

total=0
failed=0
for c in $cases; do
    ref_dir=$out/run/ref/$c.t$ref_threads
    if ! run ref "$c" "$ref_threads"; then
        total=$((total+1))
        printf '%-8s %-6s %3s threads  RUN-FAILED, see %s\n' "$c" ref "$ref_threads" "$ref_dir/$c.log"
        tail -3 "$ref_dir/$c.log"
        failed=$((failed+1))
        continue
    fi
    for label in work forced; do
        if [ $label = work ]; then list=$threads; else list=$forced_threads; fi
        for nt in $list; do
            dir=$out/run/$label/$c.t$nt
            total=$((total+1))
            if ! run $label "$c" "$nt"; then
                printf '%-8s %-6s %3s threads  RUN-FAILED, see %s\n' "$c" $label "$nt" "$dir/$c.log"
                tail -3 "$dir/$c.log"
                failed=$((failed+1))
                continue
            fi
            "$out/bin/compare_dump" $compare_opts "$ref_dir/$c.bin" "$dir/$c.bin" > "$dir/compare.txt"
            status=$?
            result=$(sed -n 's/^RESULT //p' "$dir/compare.txt")
            printf '%-8s %-6s %3s threads  %-20s %9s ms/step (ref %s at %s threads)\n' "$c" $label "$nt" \
                "${result:-COMPARE-FAILED}" "$(ms_per_step "$dir/$c.log")" "$(ms_per_step "$ref_dir/$c.log")" "$ref_threads"
            if [ $status -ne 0 ]; then
                sed -e '/^RESULT /d' -e 's/^/    /' "$dir/compare.txt"
                failed=$((failed+1))
            fi
        done
    done
done

# Restart check: a checkpoint at half the steps, resumed at the last thread count, against the full run
if [ -n "$restart" ]; then
    for nt in $threads; do last_threads=$nt; done
    for c in $cases; do
        case_info "$c"
        n=${steps:-$(sed -n 's/^niters[[:space:]]*\([0-9]*\).*/\1/p' "$here/cfg/$c.cfg")}
        half=$((n/2))
        dir=$out/run/restart/$c
        rm -rf "$dir" && mkdir -p "$dir" || die "cannot create $dir"
        cp "$here/cfg/$c.cfg" "$dir/$c.cfg" || die "cannot copy the cfg of $c"
        total=$((total+1))
        if ! env OMP_NUM_THREADS="$ref_threads" REGRESS_STEPS=$half REGRESS_CKPT_WRITE="$dir/ck.bin:$half" \
                "$out/build/work/$exe" -m "$dir/$c.cfg" > "$dir/write.log" 2>&1 \
           || ! env OMP_NUM_THREADS="$last_threads" ${steps:+REGRESS_STEPS=$steps} REGRESS_CKPT_READ="$dir/ck.bin" \
                REGRESS_DUMP="$dir/$c.bin" "$out/build/work/$exe" -m "$dir/$c.cfg" > "$dir/$c.log" 2>&1; then
            printf '%-8s %-6s %3s threads  RUN-FAILED, see %s\n' "$c" restart "$last_threads" "$dir"
            tail -3 "$dir/write.log" "$dir/$c.log"
            failed=$((failed+1))
            continue
        fi
        "$out/bin/compare_dump" $compare_opts "$out/run/work/$c.t$last_threads/$c.bin" "$dir/$c.bin" > "$dir/compare.txt"
        status=$?
        result=$(sed -n 's/^RESULT //p' "$dir/compare.txt")
        printf '%-8s %-6s %3s threads  %-20s (checkpoint at step %s of %s, written at %s threads)\n' "$c" restart \
            "$last_threads" "${result:-COMPARE-FAILED}" "$half" "$n" "$ref_threads"
        if [ $status -ne 0 ]; then
            sed -e '/^RESULT /d' -e 's/^/    /' "$dir/compare.txt"
            failed=$((failed+1))
        fi
    done
fi

if [ $failed -ne 0 ]; then
    echo "regress: $failed of $total runs differ from $ref_desc or failed"
    exit 1
fi
echo "regress: all $total runs bitwise identical to $ref_desc"
