#!/usr/bin/env bash
# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# Local quality gate (ADR-0021, ADR-0022). Runs what CI will run.
#
#   tools/check.sh            quick: the gate preset (GCC -O2 -g1 with assertions,
#                             the unit tests), format, tidy on the units whose
#                             inputs changed, layering, docs, licence notices,
#                             model schema
#   tools/check.sh full       the gate's presets (gate release asan tsan cuda
#                             onboard-aarch64, all optimised; the regression tests,
#                             tagged [regression], in release only), built side by
#                             side with clang-tidy's units from one pool of LUNORBIT_JOBS
#                             (24) within LUNORBIT_BUILD_MEMORY_GB (52, tools/mem_launcher.py),
#                             the tests and the Python module in unity batches; tidy on
#                             the units changed since their last clean check
#                             (LUNORBIT_TIDY_ALL=1: every unit), longest first; then every
#                             preset's tests in one pool of LUNORBIT_TEST_JOBS (24); format,
#                             layering, docs, licence notices, model schema; each part's
#                             time printed
#   tools/check.sh ci         the quick gate without clang-tidy: what the continuous
#                             integration runs on a small machine (LUNORBIT_JOBS and
#                             LUNORBIT_BUILD_MEMORY_GB say how small)
#   tools/check.sh <preset>   one preset only (configure, build, test)
#   tools/check.sh format     clang-format applied to every source the gate checks
set -euo pipefail
cd "$(dirname "$0")/.."

# A setting under the engine's former name would be ignored in silence (ADR-0034).
if former=$(compgen -e | grep '^NGFD_'); then
    echo "settings are LUNORBIT_* since 0.66.0 (they were NGFD_*): ${former//$'\n'/, }" >&2
    exit 1
fi

mode="${1:-quick}"
# The full gate's presets (the roadmap, "the full gate in 20 to 30 minutes"): every one optimised, so that the unit
# tests take seconds in each (9 s in `gate`, where the unoptimised gcc and clang presets took 6 minutes and the
# unoptimised sanitizers 15 to 17). The Debug presets gcc and clang are the developer's, for a debugger: assertions
# are on in `gate`, the hardened standard library too, and Clang compiles everything in `asan`.
all_presets=(gate release asan tsan cuda onboard-aarch64)
failed=()

# Each part's time, printed with the summary (the roadmap's full gate in 20 to 30 minutes: kept measured).
timed_names=()
timed_seconds=()
timed() { # timed <name> <command...>: runs the command, records its seconds, returns its status
    local name="$1" start=$SECONDS status=0
    shift
    "$@" || status=$?
    timed_names+=("$name")
    timed_seconds+=($((SECONDS - start)))
    return $status
}

step() { printf '\n\033[1m== %s\033[0m\n' "$*"; }

# Tracked and untracked (not ignored) C++/CUDA sources under src/, bench/, examples/ and python/.
source_files() {
    git ls-files --cached --others --exclude-standard -- \
        'src/*.hpp' 'src/*.cpp' 'src/*.cu' 'src/*.cuh' 'bench/*.hpp' 'bench/*.cpp' 'examples/*.cpp' 'python/*.cpp'
}

# One preset built and tested (the quick gate, `release`). The build at LUNORBIT_JOBS commands at once (16) within
# LUNORBIT_BUILD_MEMORY_GB (52 of the 64 GB scope; tools/mem_launcher.py reserves each command's last peak and starts
# the longest first, ninja's LUNORBIT_LOOKAHEAD (8) further jobs waiting in it to be chosen): without a limit ninja ran
# 34 on this machine, and on a full rebuild 12 (as 34) were OOM-killed at the 64 GB scope (2026-12-11, when the
# Python module's units took 4 to 12 GB each; 8 jobs peaked at 36 GB). Since ADR-0033 a compile takes 3.3 GB on
# average.
run_preset() {
    local p="$1" jobs="${LUNORBIT_JOBS:-16}"
    step "preset $p"
    if timed "$p: build" eval "cmake --preset '$p' >/dev/null && LUNORBIT_BUILD_MEMORY_GB='${LUNORBIT_BUILD_MEMORY_GB:-52}' LUNORBIT_BUILD_RUNNING='$jobs' cmake --build --preset '$p' -j '$((jobs + ${LUNORBIT_LOOKAHEAD:-8}))'" \
        && timed "$p: tests" ctest --preset "$p"; then
        :
    else
        failed+=("preset:$p")
    fi
}

# clang-tidy reads the clang preset's compile database: the preset configured, and of its targets only CALCEPH, whose
# header is there once it is built (a unit that includes it is checked; seconds, and nothing the next time).
configure_tidy() {
    cmake --preset clang && cmake --build --preset clang --target calceph_external
}

# The full gate's builds side by side (the roadmap's worst case: built in turn, each preset's last heavy units left
# the other cores idle, about ten of its 31 minutes), with clang-tidy's units beside them (ADR-0033's gate work: tidy
# needs no build, tools/tidy_changed.py scans each unit's includes): every preset from one pool of LUNORBIT_JOBS jobs (24),
# GNU make's jobserver, which ninja (1.13) joins when no -j is given, and every compile and tidy unit within
# LUNORBIT_BUILD_MEMORY_GB (52 of the 64 GB scope; tools/mem_launcher.py reserves each command's last peak, so that the
# heavy units do not meet: 18 unbounded jobs were OOM-killed on 2026-12-05). Each build's output in
# build/<preset>.build.log, each tidy unit's in build/tidy/.
build_all() {
    local p mk=build/presets.mk
    mkdir -p build
    for p in "${all_presets[@]}"; do
        rm -f "build/$p.built"
        cmake --preset "$p" >"build/$p.configure.log" 2>&1 || { cat "build/$p.configure.log"; failed+=("configure:$p"); }
    done
    # clang-tidy's compile database: the clang preset configured, not built.
    configure_tidy >build/clang.configure.log 2>&1 || { cat build/clang.configure.log; failed+=("configure:clang"); }
    {
        printf '.PHONY: all'
        printf ' %s' "${all_presets[@]}"
        printf '\n'
        for p in "${all_presets[@]}"; do
            printf '%s:\n\t+@env -u CMAKE_BUILD_PARALLEL_LEVEL cmake --build --preset %s >build/%s.build.log 2>&1 && touch build/%s.built\n' \
                "$p" "$p" "$p" "$p"
        done
    } >"$mk"
    step "clang-tidy (beside the builds)"
    python3 tools/tidy_pool.py rules "$mk" "${LUNORBIT_TIDY_CHAINS:-6}" # at most 6 slots for clang-tidy's units
    {
        printf 'all:'
        printf ' %s' "${all_presets[@]}"
        printf ' $(TIDY)\n'
    } >>"$mk"
    # LUNORBIT_JOBS (24) commands at once, the launcher's cap; make's LUNORBIT_LOOKAHEAD (12) further jobs are commands
    # waiting in the launcher, which starts the longest first.
    local jobs="${LUNORBIT_JOBS:-24}"
    LUNORBIT_BUILD_MEMORY_GB="${LUNORBIT_BUILD_MEMORY_GB:-52}" LUNORBIT_BUILD_RUNNING="$jobs" \
        make -k -s -j "$((jobs + ${LUNORBIT_LOOKAHEAD:-12}))" -f "$mk" all || true
    for p in "${all_presets[@]}"; do
        if [[ ! -f "build/$p.built" ]]; then
            echo "build failed: $p (build/$p.build.log)"
            grep -E 'error|FAILED' "build/$p.build.log" | head -20
            failed+=("build:$p")
        fi
    done
}

# Every built preset's tests from one pool of LUNORBIT_TEST_JOBS (24): ctest (4.2) joins GNU make's jobserver and takes a
# token a test, each preset still at most its preset's 12 at a time; the longest presets first. Each preset's output in
# build/<preset>.test.log. Before 2026-12-12 the presets ran in turn, each one's last long tests leaving the pool idle.
test_all() {
    local p mk=build/tests.mk order=(release tsan asan onboard-aarch64 gate cuda) tested=()
    for p in "${order[@]}"; do
        rm -f "build/$p.tested" "build/$p.test.seconds"
        [[ -f "build/$p.built" ]] && tested+=("$p")
    done
    ((${#tested[@]})) || return 0
    {
        printf '.PHONY: all'
        printf ' test-%s' "${tested[@]}"
        printf '\nall:'
        printf ' test-%s' "${tested[@]}"
        printf '\n'
        for p in "${tested[@]}"; do
            printf 'test-%s:\n\t+@/usr/bin/time -f %%e -o build/%s.test.seconds ctest --preset %s >build/%s.test.log 2>&1 && touch build/%s.tested || true\n' \
                "$p" "$p" "$p" "$p" "$p"
        done
    } >"$mk"
    make -k -s -j "${LUNORBIT_TEST_JOBS:-24}" -f "$mk" all || true
    for p in "${tested[@]}"; do
        timed_names+=("$p: tests (in the pool)")
        timed_seconds+=("$(tail -n 1 "build/$p.test.seconds" 2>/dev/null | cut -d. -f1)")
        if [[ ! -f "build/$p.tested" ]]; then
            echo "tests failed: $p (build/$p.test.log)"
            grep -E 'Failed|\*\*\*|tests failed' "build/$p.test.log" | head -20
            failed+=("preset:$p")
        fi
    done
}

run_format() {
    step "clang-format"
    mapfile -t files < <(source_files)
    if ((${#files[@]} == 0)); then
        # The tree always has sources: an empty list means git did not answer (not a checkout, or one it does not
        # trust: git config --global --add safe.directory <the checkout>).
        failed+=("format")
        echo "git lists no sources here: is this a checkout that git trusts?"
    elif ! clang-format-22 --dry-run --Werror "${files[@]}"; then
        failed+=("format")
        echo "fix with: tools/check.sh format"
    fi
}

# The quick gate's clang-tidy: the units whose inputs changed since their last clean check (tools/tidy_changed.py
# scans their includes: no build of the clang preset, only its compile database), each a make target, LUNORBIT_TIDY_JOBS
# (12) at a time, the longest first (tools/tidy_pool.py).
run_tidy() {
    step "clang-tidy (the clang preset's compile database; the device's host units where cuda is configured)"
    configure_tidy >/dev/null
    local mk=build/tidy.mk
    : >"$mk"
    python3 tools/tidy_pool.py rules "$mk"
    printf '.PHONY: all\nall: $(TIDY)\n' >>"$mk"
    make -k -s -j "${LUNORBIT_TIDY_JOBS:-12}" -f "$mk" all || true
    python3 tools/tidy_pool.py finish || failed+=("tidy")
}

run_layering() {
    step "layering"
    python3 tools/check_layering.py || failed+=("layering")
}

run_docs() {
    step "docs (guide quotes the examples)"
    python3 tools/check_docs.py || failed+=("docs")
}

# The documentation site (Read the Docs' build, docs/conf.py) into build/site, every warning an error; with the tools of
# docs/requirements.txt in .venv-docs (uv venv --python 3.12 .venv-docs; uv pip install --python .venv-docs/bin/python
# -r docs/requirements.txt), skipped without them.
run_site() {
    step "the documentation site (Sphinx)"
    if [[ ! -x .venv-docs/bin/sphinx-build ]]; then
        echo "skipped: no .venv-docs"
        return
    fi
    rm -rf build/site
    PYTHONDONTWRITEBYTECODE=1 .venv-docs/bin/sphinx-build -W --keep-going -q -b html docs build/site || failed+=("site")
}

# LICENSE: every source file opens with the MPL-2.0 notice (tools/check_notices.py --fix writes it into a new one).
run_notices() {
    step "licence notices"
    python3 tools/check_notices.py || failed+=("notices")
}

# Spec 0013: the Stormer-Cowell coefficients header is the generator's output.
run_generated() {
    step "generated headers"
    python3 tools/gen_stormer_cowell.py --check src/lunorbit-dynamics/include/lunorbit/dynamics/stormer_cowell_tableau.hpp \
        || failed+=("generated")
}

# Spec 0007 test 11: model files against schema/model.schema.json with Python jsonschema and ruamel.yaml.
run_schema() {
    step "model schema (independent validator)"
    local py=".venv-oracle/bin/python"
    if [[ -x "$py" ]] && "$py" -c 'import jsonschema, ruamel.yaml' 2>/dev/null; then
        "$py" oracle/independent/check_model_schema.py || failed+=("schema")
        "$py" oracle/independent/check_run_schema.py || failed+=("run-schema")
    else
        echo "skipped: needs jsonschema and ruamel.yaml in .venv-oracle (oracle/README.md)"
    fi
}

# The checks of folders that are no part of this tree, where a checkout has them beside it.
run_private() {
    local extra="tools/internal/check_private.sh"
    if [[ -f "$extra" ]]; then
        step "the private folders"
        bash "$extra" || failed+=("private")
    fi
}

case "$mode" in
    quick)  run_preset gate; run_format; timed "clang-tidy" run_tidy; run_layering; run_docs; run_site; run_notices; run_generated; run_schema
            run_private ;;
    full)   step "the presets' builds and clang-tidy, side by side"; timed "builds and clang-tidy" build_all
            python3 tools/tidy_pool.py finish || failed+=("tidy")
            step "the presets' tests, side by side"; timed "tests (every preset)" test_all
            run_format; run_layering; run_docs; run_site; run_notices; run_generated; run_schema; run_private ;;
    ci)     run_preset gate; run_format; run_layering; run_docs; run_site; run_notices; run_generated; run_schema ;;
    format) source_files | xargs -d '\n' clang-format-22 -i; exit ;;
    *)      run_preset "$mode" ;;
esac

step "times"
for i in "${!timed_names[@]}"; do
    printf '%6d s  %s\n' "${timed_seconds[$i]}" "${timed_names[$i]}"
done
printf '%6d s  in all\n' "$SECONDS"
# The memory scope's peak (systemd-run --user --scope -p MemoryMax=64G, a run-*.scope of cgroup v2), against
# LUNORBIT_BUILD_MEMORY_GB's budget.
cgroup="/sys/fs/cgroup$(cut -d: -f3 /proc/self/cgroup 2>/dev/null | head -n 1)"
if [[ "$cgroup" == */run-*.scope && -r "$cgroup/memory.peak" ]]; then
    printf '%6d MB  the memory peak of the scope\n' "$(($(cat "$cgroup/memory.peak") / 1048576))"
fi

step "summary"
if ((${#failed[@]})); then
    printf 'FAILED: %s\n' "${failed[*]}"
    exit 1
fi
echo "all checks passed"
