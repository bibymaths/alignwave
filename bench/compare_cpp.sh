#!/usr/bin/env bash
# Informative comparison of alignwave with the C++ tools it replaces
# (spec §12, ruling R105): score, wall time and peak RSS on tests/data,
# side by side. Never gates a merge; there is no numerical parity
# requirement (CLAUDE.md).
#
# Usage: bench/compare_cpp.sh [options]
#   --aligner-ref REF   SequenceAligner ref to build (default: main)
#   --msa-ref REF       SequenceMSAligner ref to build (default: main)
#   --reps N            runs per case (default: 3); the table gives the
#                       median wall time and the largest peak RSS
#   --timeout S         per-run time limit in seconds (default: 1800); a run
#                       that hits it is recorded as a timeout and not repeated
#   --once-above S      a case whose first run takes longer than S seconds
#                       (default: 300) is not repeated (the runs column
#                       says how many runs a row has)
#   --mem-cap G         address-space limit per run in GiB (ulimit -v;
#                       default: 128), so a run cannot exhaust a shared host;
#                       a run that hits it fails and is recorded as failed
#   --work DIR          scratch directory (default: target/bench-cpp)
#   --quick             only the smallest pairwise and MSA case (to try the
#                       script; implies --no-write)
#   --no-write          print the Markdown section instead of writing it
#                       into docs/benchmarks.md
#
# What it does:
# 1. clones github.com/bibymaths/SequenceAligner and SequenceMSAligner,
#    checks out the refs and records the resolved commits;
# 2. builds them: SequenceAligner with CMake (Release; needs MPI and
#    OpenMP), SequenceMSAligner with CMake (Release), or, if its CMake
#    configure fails (it requires clang-format and clang-tidy), with g++ and
#    the flags its CMakeLists.txt sets for Release; and alignwave
#    (cargo build --release) plus the sp_score example;
# 3. runs every case --reps times under `/usr/bin/time -v` (or, where GNU
#    time is not installed, a Python wrapper that reads the same counter:
#    ru_maxrss from wait4), records exit status, wall time, peak RSS and
#    score, and keeps going when an upstream tool fails;
# 4. writes the results with the command, the commits, the CPU model and
#    core count between the compare_cpp markers of docs/benchmarks.md
#    (the rest of that file is left alone).
#
# Scores: pairwise, each tool's own reported score (upstream
# <mode>_stats.json "score", or LCS_len for LCS; alignwave's summary line),
# both with gaps open -5, extend -1 (both tools' defaults). MSA, the
# sum-of-pairs score of each tool's output alignment, all scored by one
# yardstick: alignwave's sp_score (the structure of upstream's
# calculate_sp_score without its rounding of fractional penalties) under the
# matrix's reference gaps (BLOSUM62 -11/-1, EDNAFULL -10/-0.5). Each tool
# chooses its own gaps by grid search; those are listed too.
set -euo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$root"

aligner_ref=main
msa_ref=main
reps=3
limit=1800
once_above=300
mem_cap=128
work="$root/target/bench-cpp"
write=1
quick=0
cmdline="bench/compare_cpp.sh${*:+ $*}"
while [ $# -gt 0 ]; do
  case "$1" in
    --aligner-ref) aligner_ref="$2"; shift 2 ;;
    --msa-ref) msa_ref="$2"; shift 2 ;;
    --reps) reps="$2"; shift 2 ;;
    --timeout) limit="$2"; shift 2 ;;
    --once-above) once_above="$2"; shift 2 ;;
    --mem-cap) mem_cap="$2"; shift 2 ;;
    --work) work="$(mkdir -p "$2" && cd "$2" && pwd)"; shift 2 ;;
    --no-write) write=0; shift ;;
    --quick) quick=1; write=0; shift ;;
    -h|--help) sed -n '2,45p' "$0"; exit 0 ;;
    *) echo "unknown option: $1" >&2; exit 2 ;;
  esac
done

data="$root/tests/data"
mkdir -p "$work"
log="$work/build.log"
: >"$log"
results="$work/results.tsv"
printf 'group\tcase\ttool\tvariant\trep\tstatus\twall_s\trss_kb\tscore\textra\n' >"$results"
notes="$work/notes.txt"
: >"$notes"
note() { echo "$*" >>"$notes"; echo "note: $*" >&2; }

# ---- environment --------------------------------------------------------
started_utc="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
load_start="$(cut -d' ' -f1-3 /proc/loadavg 2>/dev/null || echo n/a)"
cpu_model="$(LC_ALL=C lscpu | sed -n 's/^Model name:[[:space:]]*//p' | head -1)"
sockets="$(LC_ALL=C lscpu | sed -n 's/^Socket(s):[[:space:]]*//p' | head -1)"
cores_per_socket="$(LC_ALL=C lscpu | sed -n 's/^Core(s) per socket:[[:space:]]*//p' | head -1)"
threads_per_core="$(LC_ALL=C lscpu | sed -n 's/^Thread(s) per core:[[:space:]]*//p' | head -1)"
logical="$(nproc)"
os="$( (. /etc/os-release 2>/dev/null && echo "$PRETTY_NAME") || uname -s), Linux $(uname -r)"
mem_total="$(awk '/^MemTotal/ {printf "%.0f GiB", $2 / 1048576}' /proc/meminfo)"
aw_commit="$(git rev-parse HEAD)"
aw_dirty="clean tree"
git diff --quiet HEAD -- || aw_dirty="uncommitted changes"
rustc_v="$(rustc --version)"
gxx_v="$(g++ --version | head -1)"
cmake_v="$(cmake --version | head -1)"
mpi_v="$( (ompi_info --version 2>/dev/null || mpichversion 2>/dev/null || true) | head -1)"

if [ -x /usr/bin/time ] && /usr/bin/time -v true 2>&1 | grep -q 'Maximum resident'; then
  timer="GNU time (/usr/bin/time -v)"
  measure() { # out_file cmd...
    local out="$1"; shift
    local t0 t1 st=0
    t0=$(date +%s.%N)
    timeout "$limit" /usr/bin/time -v -o "$out.time" bash -c 'ulimit -v "$0" && exec "$@"' "$((mem_cap * 1048576))" "$@" \
      >"$out.stdout" 2>"$out.stderr" || st=$?
    t1=$(date +%s.%N)
    local rss wall
    rss=$(sed -n 's/^[[:space:]]*Maximum resident set size (kbytes): //p' "$out.time" 2>/dev/null || true)
    wall=$(awk -v a="$t0" -v b="$t1" 'BEGIN { printf "%.3f", b - a }')
    echo "$st $wall ${rss:-0}" >"$out.meas"
  }
else
  timer="Python os.wait4 wrapper (ru_maxrss of the child, the counter /usr/bin/time -v reports; GNU time is not installed here)"
  measure() {
    local out="$1"; shift
    python3 - "$limit" "$out" "$((mem_cap * 1048576))" "$@" <<'PY'
import os, resource, subprocess, sys, time
limit, out, cap_kb, cmd = float(sys.argv[1]), sys.argv[2], int(sys.argv[3]), sys.argv[4:]
def cap():
    resource.setrlimit(resource.RLIMIT_AS, (cap_kb * 1024, cap_kb * 1024))
with open(out + ".stdout", "wb") as so, open(out + ".stderr", "wb") as se:
    t0 = time.monotonic()
    p = subprocess.Popen(cmd, stdout=so, stderr=se, preexec_fn=cap)
    st, rss = None, 0
    while st is None:
        pid, status, ru = os.wait4(p.pid, os.WNOHANG)
        if pid:
            st, rss = os.waitstatus_to_exitcode(status), ru.ru_maxrss
        elif time.monotonic() - t0 > limit:
            p.kill()
            _, status, ru = os.wait4(p.pid, 0)
            st, rss = 124, ru.ru_maxrss
        else:
            time.sleep(0.005)
    wall = time.monotonic() - t0
with open(out + ".meas", "w") as f:
    f.write(f"{st} {wall:.3f} {rss}\n")
PY
  }
fi

# ---- build --------------------------------------------------------------
clone() { # name ref -> prints resolved commit
  local name="$1" ref="$2" dir="$work/$1"
  if [ ! -d "$dir/.git" ]; then
    git clone -q "https://github.com/bibymaths/$name.git" "$dir" >>"$log" 2>&1
  fi
  git -C "$dir" fetch -q origin >>"$log" 2>&1
  git -C "$dir" checkout -q --detach "origin/$ref" >>"$log" 2>&1 \
    || git -C "$dir" checkout -q --detach "$ref" >>"$log" 2>&1
  git -C "$dir" rev-parse HEAD
}

sa_dir="$work/SequenceAligner"
msa_dir="$work/SequenceMSAligner"
sa_commit="$(clone SequenceAligner "$aligner_ref")"
msa_commit="$(clone SequenceMSAligner "$msa_ref")"
echo "SequenceAligner $aligner_ref = $sa_commit; SequenceMSAligner $msa_ref = $msa_commit" >&2

sa_bin=""
sa_build="CMake Release (cmake -S . -B build -DCMAKE_BUILD_TYPE=Release; cmake --build build)"
rm -rf "$sa_dir/build"
if cmake -S "$sa_dir" -B "$sa_dir/build" -DCMAKE_BUILD_TYPE=Release >>"$log" 2>&1 \
  && cmake --build "$sa_dir/build" -j "$logical" >>"$log" 2>&1 && [ -x "$sa_dir/aligner" ]; then
  sa_bin="$sa_dir/aligner"
else
  sa_build="build failed (see $log)"
  note "SequenceAligner did not build at $sa_commit; its rows are missing"
fi

msa_bin=""
rm -rf "$msa_dir/build"
if cmake -S "$msa_dir" -B "$msa_dir/build" -DCMAKE_BUILD_TYPE=Release >>"$log" 2>&1 \
  && cmake --build "$msa_dir/build" -j "$logical" >>"$log" 2>&1 && [ -x "$msa_dir/build/msalign" ]; then
  msa_bin="$msa_dir/build/msalign"
  msa_build="CMake Release (cmake -S . -B build -DCMAKE_BUILD_TYPE=Release; cmake --build build)"
else
  # The line naming the missing program (e.g. clang-format), else the first CMake error.
  why="$(grep -m1 'Could not find' "$log" | sed 's/^[[:space:]]*//' || true)"
  [ -n "$why" ] || why="$(grep -m1 'CMake Error' "$log" | sed 's/^[[:space:]]*//' || true)"
  mkdir -p "$msa_dir/build"
  flags="-std=c++17 -O3 -funroll-loops -mavx2 -mfma -march=native -mtune=native -fopenmp"
  if g++ $flags "$msa_dir/src/main.cpp" -o "$msa_dir/build/msalign" >>"$log" 2>&1; then
    msa_bin="$msa_dir/build/msalign"
    msa_build="CMake configure failed (${why:-see build log}); built with \`g++ $flags src/main.cpp\`, the compile flags its CMakeLists.txt sets for Release on x86_64 (it links OpenMP only)"
  else
    msa_build="build failed (see $log)"
    note "SequenceMSAligner did not build at $msa_commit; its rows are missing"
  fi
fi

cargo build --release --locked -p alignwave-cli >>"$log" 2>&1
cargo build --release --locked -p alignwave-core --example sp_score >>"$log" 2>&1
aw="$root/target/release/alignwave"
sp="$root/target/release/examples/sp_score"

# ---- runs ---------------------------------------------------------------
runs="$work/runs"
rm -rf "$runs"
mkdir -p "$runs"

# A (case, tool, variant) that timed out, or whose run took longer than
# --once-above seconds, is not run again.
declare -A timed_out=()
skip() { [ -n "${timed_out["$1"]:-}" ]; }

record() { # group case tool variant rep meas score extra stderr
  local st wall rss extra="$8"
  read -r st wall rss <"$6"
  if [ "$st" = 124 ] || awk -v w="$wall" -v l="$once_above" 'BEGIN { exit !(w > l) }'; then
    timed_out["$2|$3|$4"]=1
  fi
  local status=ok
  [ "$st" = 0 ] || status="exit $st"
  [ "$st" = 124 ] && status="timeout"
  # A run that gives no score is not a result, whatever its exit status
  # (SequenceAligner prints "Error: std::bad_alloc" and exits 0).
  if [ "$status" = ok ] && [ -z "$7" ]; then
    status="no result"
  fi
  if [ "$status" != ok ]; then
    local err
    err=$(grep -i -m1 'error' "$9" 2>/dev/null | cut -c1-100 || true)
    [ -n "$err" ] && extra="${extra:+$extra; }stderr: $err"
  fi
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$1" "$2" "$3" "$4" "$5" "$status" "$wall" "$rss" "$7" "$extra" >>"$results"
}

# Pairwise: query target alphabet
pairs=(
  "prot1 prot2 protein"
  "P00533 P08581 protein"
  "dna1 dna2 dna"
  "dna3 dna4 dna"
)
modes=("1 global" "2 local" "3 lcs")
[ "$quick" = 1 ] && pairs=("${pairs[0]}")

for p in "${pairs[@]}"; do
  read -r qa ta alpha <<<"$p"
  q="$data/$qa.fasta"; t="$data/$ta.fasta"
  for m in "${modes[@]}"; do
    read -r choice mode <<<"$m"
    case_id="$qa × $ta, $mode"
    for rep in $(seq "$reps"); do
      if [ -n "$sa_bin" ] && ! skip "$case_id|SequenceAligner|aligner --choice $choice"; then
        o="$runs/sa-$qa-$ta-$mode-$rep"
        mkdir -p "$o.d"
        # One MPI rank (singleton, no mpirun) with its OpenMP threads.
        # DISPLAY unset: Open MPI's hwloc otherwise probes X11.
        measure "$o" env -u DISPLAY "$sa_bin" --query "$q" --target "$t" --choice "$choice" \
          --mode "$alpha" --outdir "$o.d"
        if [ "$mode" = lcs ]; then
          score=$(sed -n 's/.*LCS_len=\([0-9]*\).*/\1/p' "$o.d/lcs.fasta" 2>/dev/null | head -1 || true)
        else
          score=$(sed -n 's/.*"score":[[:space:]]*\(-\{0,1\}[0-9.]*\).*/\1/p' "$o.d/${mode}_stats.json" 2>/dev/null | head -1 || true)
        fi
        record pairwise "$case_id" SequenceAligner "aligner --choice $choice" "$rep" "$o.meas" "${score:-}" "" "$o.stderr"
        rm -rf "$o.d"
      fi
      variants=("default|" "--no-playback|--no-playback")
      if [ "$qa" = dna3 ] && [ "$mode" != local ]; then
        variants+=("--no-playback --anchor off|--no-playback --anchor off")
      fi
      for v in "${variants[@]}"; do
        label="${v%%|*}"; flags="${v#*|}"
        skip "$case_id|alignwave|align $mode${flags:+ $flags}" && continue
        o="$runs/aw-$qa-$ta-$mode-$(echo "$label" | tr -c 'a-z0-9' '_')-$rep"
        # shellcheck disable=SC2086
        measure "$o" "$aw" align "$mode" "$q" "$t" -q $flags --bundle "$o.awb"
        score=$(sed -n 's/.* score \(-\{0,1\}[0-9.]*\) .*/\1/p' "$o.stdout" | head -1 || true)
        record pairwise "$case_id" alignwave "align $mode${flags:+ $flags}" "$rep" "$o.meas" "${score:-}" "" "$o.stderr"
        rm -f "$o.awb"
      done
    done
  done
done

# DNA MSA input: the first 5000 bases of dna1-dna4 (dna2 has 719), header
# kept, written to the work directory. The whole files are too large for a
# routine run: dna3 and dna4 are 51 and 66 kb (docs/benchmarks.md).
prefix() { # src dst n
  python3 - "$1" "$2" "$3" <<'PY'
import sys
src, dst, n = sys.argv[1], sys.argv[2], int(sys.argv[3])
lines = open(src).read().splitlines()
seq = "".join(l.strip() for l in lines[1:] if not l.startswith(">"))[:n]
with open(dst, "w") as f:
    f.write(lines[0] + "\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n")
PY
}
mkdir -p "$work/inputs"
for k in 1 2 3 4; do prefix "$data/dna$k.fasta" "$work/inputs/dna${k}_5000.fasta" 5000; done

# MSA: name, alphabet, matrix, reference gaps, files (under tests/data, or
# inputs/ of the work directory)
msas=(
  "prot1-4|protein|BLOSUM62|-11 -1|prot1 prot2 prot3 prot4"
  "prot1-4 + P00533 + P08581|protein|BLOSUM62|-11 -1|prot1 prot2 prot3 prot4 P00533 P08581"
  "dna1-4, first 5000 bases each|dna|EDNAFULL|-10 -0.5|inputs/dna1_5000 inputs/dna2_5000 inputs/dna3_5000 inputs/dna4_5000"
)
[ "$quick" = 1 ] && msas=("${msas[0]}")
for s in "${msas[@]}"; do
  IFS='|' read -r name alpha matrix refgaps files <<<"$s"
  read -r ro re <<<"$refgaps"
  paths=()
  for f in $files; do
    case "$f" in inputs/*) paths+=("$work/$f.fasta") ;; *) paths+=("$data/$f.fasta") ;; esac
  done
  for rep in $(seq "$reps"); do
    if [ -n "$msa_bin" ] && ! skip "$name|SequenceMSAligner|msalign --mode $alpha"; then
      o="$runs/msa-$(echo "$name" | tr -c 'a-zA-Z0-9' '_')-$rep"
      mkdir -p "$o.d"
      measure "$o" "$msa_bin" --mode "$alpha" "$o.d" "${paths[@]}"
      score=""; extra=""
      fa=$(ls "$o.d"/*.fa 2>/dev/null | head -1 || true)
      if [ -n "$fa" ]; then
        score=$("$sp" "$fa" "$matrix" "$ro" "$re" 2>>"$log" || true)
        extra=$(sed -n 's/.*GAP_OPEN=\([-0-9.]*\), GAP_EXTEND=\([-0-9.]*\).*/own gaps \1 \/ \2/p' "$o.stdout" | head -1 || true)
      fi
      record msa "$name" SequenceMSAligner "msalign --mode $alpha" "$rep" "$o.meas" "$score" "$extra" "$o.stderr"
      rm -rf "$o.d"
    fi
    for v in "default|" "--no-playback|--no-playback"; do
      label="${v%%|*}"; flags="${v#*|}"
      skip "$name|alignwave|msa${flags:+ $flags}" && continue
      o="$runs/awmsa-$(echo "$name$label" | tr -c 'a-zA-Z0-9' '_')-$rep"
      # shellcheck disable=SC2086
      measure "$o" "$aw" msa "${paths[@]}" -q $flags --bundle "$o.awb"
      score=""; extra=""
      if [ -f "$o.awb" ]; then
        python3 -c 'import sys, zipfile; sys.stdout.buffer.write(zipfile.ZipFile(sys.argv[1]).read("alignment/msa.fasta"))' \
          "$o.awb" >"$o.fasta"
        score=$("$sp" "$o.fasta" "$matrix" "$ro" "$re" 2>>"$log" || true)
        extra=$(sed -n 's/.*gaps open \([-0-9.]*\) extend \([-0-9.]*\).*/own gaps \1 \/ \2/p' "$o.stdout" | head -1 || true)
      fi
      record msa "$name" alignwave "msa${flags:+ $flags}" "$rep" "$o.meas" "$score" "$extra" "$o.stderr"
      rm -f "$o.awb" "$o.fasta"
    done
  done
done

load_end="$(cut -d' ' -f1-3 /proc/loadavg 2>/dev/null || echo n/a)"
finished_utc="$(date -u +%Y-%m-%dT%H:%M:%SZ)"

# ---- report -------------------------------------------------------------
section="$work/section.md"
export cmdline aw_commit aw_dirty aligner_ref sa_commit sa_build msa_ref msa_commit msa_build \
  started_utc finished_utc cpu_model sockets cores_per_socket threads_per_core logical mem_total \
  os rustc_v gxx_v cmake_v mpi_v timer reps once_above limit mem_cap load_start load_end
python3 - "$results" "$section" "$notes" <<'PY'
import os
E = os.environ
import csv, statistics, sys
from collections import OrderedDict
rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
notes = [l.strip() for l in open(sys.argv[3]) if l.strip()]
out = []
w = out.append
w("<!-- compare_cpp: begin (written by bench/compare_cpp.sh; edit the script, not this section) -->")
w("")
w("## Comparison with the C++ tools")
w("")
w("Informative only (spec §12): alignwave has no numerical parity requirement")
w("with SequenceAligner or SequenceMSAligner, and this comparison never gates a")
w("merge. It shows score, wall time and peak memory of the same inputs on one")
w("machine; the numbers do not carry over to other hardware.")
w("")
w("Run:")
w("")
w(f"- Command: `{E['cmdline']}` (from the repository root)")
w(f"- alignwave commit: `{E['aw_commit']}` ({E['aw_dirty']}), `alignwave` built with `cargo build --release`")
w(f"- SequenceAligner: ref `{E['aligner_ref']}` = `{E['sa_commit']}`; {E['sa_build']}")
w(f"- SequenceMSAligner: ref `{E['msa_ref']}` = `{E['msa_commit']}`; {E['msa_build']}")
w(f"- Date: {E['started_utc']} to {E['finished_utc']}")
w(f"- CPU: {E['cpu_model']}; {E['sockets']} socket(s) × {E['cores_per_socket']} cores × {E['threads_per_core']} threads = {E['logical']} logical CPUs ({E['mem_total']} RAM)")
w(f"- OS: {E['os']}")
w(f"- Compilers: {E['rustc_v']}; {E['gxx_v']}; {E['cmake_v']}; {E['mpi_v'] or 'MPI version unknown'}")
w(f"- Timing: {E['timer']}; wall time and peak RSS of the whole process; up to {E['reps']} runs per row (a row whose first run took over {E['once_above']} s, or timed out after {E['limit']} s, has one): median wall time, largest peak RSS")
w(f"- Memory cap: {E['mem_cap']} GiB of address space per run (`ulimit -v`)")
w(f"- Threads: every tool at its default, all {E['logical']} logical CPUs (OpenMP in the C++ tools, rayon in alignwave); SequenceAligner as one MPI rank")
w(f"- Load: shared machine; 1/5/15-minute load average {E['load_start']} at the start, {E['load_end']} at the end")
w("")
def fmt_rss(kb):
    kb = int(kb or 0)
    return f"{kb / 1024:,.1f} MiB" if kb < 1048576 else f"{kb / 1048576:,.2f} GiB"
for group, title, scorecol in [("pairwise", "### Pairwise", "score"), ("msa", "### MSA", "SP score (common yardstick)")]:
    sel = [r for r in rows if r["group"] == group]
    if not sel:
        continue
    w(title)
    w("")
    if group == "pairwise":
        w("Gaps open −5, extend −1 and the alphabet's default matrix (BLOSUM62, EDNAFULL) in both tools; each tool's own score.")
    else:
        w("Each tool picks its gaps by its own grid search (listed). Every output alignment is then scored by one yardstick, alignwave's `sp_score` example under the matrix's reference gaps (BLOSUM62 −11/−1, EDNAFULL −10/−0.5), so the SP column compares the alignments, not the tools' internal objectives. Higher is better.")
    w("")
    w(f"| case | tool | command | runs | status | wall time (s) | peak RSS | {scorecol} | notes |")
    w("|---|---|---|---|---|---|---|---|---|")
    groups = OrderedDict()
    for r in sel:
        groups.setdefault((r["case"], r["tool"], r["variant"]), []).append(r)
    for (case, tool, variant), rs in groups.items():
        ok = [r for r in rs if r["status"] == "ok"]
        statuses = sorted({r["status"] for r in rs})
        status = "ok" if len(ok) == len(rs) else ", ".join(f"{s} ({sum(r['status'] == s for r in rs)}/{len(rs)})" for s in statuses)
        # Times and peaks of the successful runs; of the failed ones (until
        # they failed) when none succeeded, in italics.
        base = ok or rs
        wall = f"{statistics.median(float(r['wall_s']) for r in base):.3f}"
        rss = fmt_rss(max(int(r["rss_kb"] or 0) for r in base))
        if not ok:
            wall, rss = f"*{wall}*", f"*{rss}*"
        scores = sorted({r["score"] for r in ok if r["score"]})
        score = " / ".join(scores) if scores else "–"
        extra = "; ".join(sorted({r["extra"] for r in rs if r["extra"]})).replace("|", "\\|")
        w(f"| {case} | {tool} | `{variant}` | {len(rs)} | {status} | {wall} | {rss} | {score} | {extra} |")
    w("")
w("A status other than ok gives the time and peak memory of the failed runs, in italics, up to the point where they stopped.")
w("")
if notes:
    w("Notes from the run:")
    w("")
    for n in notes:
        w(f"- {n}")
    w("")
w("<!-- compare_cpp: end -->")
open(sys.argv[2], "w").write("\n".join(out) + "\n")
PY

if [ "$write" = 1 ]; then
  python3 - "$root/docs/benchmarks.md" "$section" <<'PY'
import re, sys
doc, sec = open(sys.argv[1]).read(), open(sys.argv[2]).read()
pat = re.compile(r"<!-- compare_cpp: begin.*?<!-- compare_cpp: end -->\n?", re.S)
doc = pat.sub(lambda _: sec, doc) if pat.search(doc) else doc.rstrip("\n") + "\n\n" + sec
open(sys.argv[1], "w").write(doc)
PY
  echo "wrote the comparison into docs/benchmarks.md (raw results: $results)" >&2
else
  cat "$section"
fi
