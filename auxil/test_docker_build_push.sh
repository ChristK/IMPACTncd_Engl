#!/usr/bin/env bash
# =============================================================================
# Offline regression suite for docker_setup/docker_build_push.{sh,ps1}.
# BUILDS NOTHING and contacts no registry: a fake `docker` on PATH records every
# call and, for `docker build`, fingerprints the Dockerfile and build context AT
# CALL TIME (the script deletes its temporary context on exit).
#
# What it checks (both variants):
#   * the image is built from ONE named commit (--commit/-Commit, default HEAD):
#     the Dockerfile handed to `docker build -f` and the whole build context are
#     byte-identical to `git archive <commit>` (repo root for the data/model
#     images, its docker_setup/ for the prerequisite), never the working tree
#     (uncommitted edits and untracked files are planted to prove it);
#   * --label org.opencontainers.image.revision=<full 40-hex sha> (+ .source);
#   * a mistyped option, a missing option value, a second Dockerfile, a commit
#     that does not resolve, a Dockerfile absent at the commit or outside
#     docker_setup/ are ERRORS that reach Docker not at all;
#   * image-name derivation, tag case, the push flow (login/tag/push, against a
#     fake namespace), cleanup of the temporary context, running from another
#     directory, and the "not on a remote branch" warning.
#
# Isolation: everything happens in a throwaway `git clone --no-hardlinks` of this
# repository under a temp dir; the script under test is copied into the clone.
# The checkout itself is never modified. A probe proves the fake docker is the
# one a child shell resolves BEFORE any case runs (a fake that silently fails to
# shadow docker would run real builds and pushes); assertions treat an empty
# record as a failure, never as a vacuous pass.
#
# Usage:
#   auxil/test_docker_build_push.sh [--variant sh|ps1] [--script <path>] [--keep]
#     --variant  sh (default) tests the bash script; ps1 the PowerShell one
#                (needs pwsh: $PWSH, else ~/.local/bin/pwsh, else pwsh on PATH)
#     --script   the script under test (default: this checkout's
#                docker_setup/docker_build_push.<variant>). Point it at an OLD
#                copy for a negative control: the suite must then FAIL.
#     --keep     keep the temp dir (prints its path)
# Exit status: 0 if every check passes, 1 otherwise, 2 on a harness error.
# =============================================================================
set -uo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
VARIANT=sh
SCRIPT_UNDER_TEST=""
KEEP=false
while [[ $# -gt 0 ]]; do
  case "$1" in
    --variant) VARIANT="${2:?--variant needs sh or ps1}"; shift 2 ;;
    --script)  SCRIPT_UNDER_TEST="${2:?--script needs a path}"; shift 2 ;;
    --keep)    KEEP=true; shift ;;
    *) echo "harness: unknown argument '$1'" >&2; exit 2 ;;
  esac
done
[[ "$VARIANT" == sh || "$VARIANT" == ps1 ]] || { echo "harness: --variant must be sh or ps1" >&2; exit 2; }
SCRIPT_UNDER_TEST="${SCRIPT_UNDER_TEST:-$REPO/docker_setup/docker_build_push.$VARIANT}"
[[ -f "$SCRIPT_UNDER_TEST" ]] || { echo "harness: no script at $SCRIPT_UNDER_TEST" >&2; exit 2; }
SCRIPT_UNDER_TEST="$(cd "$(dirname "$SCRIPT_UNDER_TEST")" && pwd)/$(basename "$SCRIPT_UNDER_TEST")"

if [[ "$VARIANT" == ps1 ]]; then
  PWSH="${PWSH:-}"
  [[ -z "$PWSH" && -x "$HOME/.local/bin/pwsh" ]] && PWSH="$HOME/.local/bin/pwsh"
  [[ -z "$PWSH" ]] && PWSH="$(command -v pwsh || true)"
  [[ -n "$PWSH" ]] || { echo "harness: pwsh not found" >&2; exit 2; }
fi

# No inherited configuration may steer the script under test.
unset DOCKERHUB_USERNAME DOCKERHUB_TOKEN PREREQ_IMAGE DATA_IMAGE ZENODO_CONCEPT_DOI DOWNLOAD_DATA \
      DOCKER_BUILD_NETWORK IMAGE_NAME IMAGE_SOURCE_URL
CHECKOUT_STATUS_BEFORE="$(git -C "$REPO" status --porcelain)"

T="$(mktemp -d)"
cleanup() { if $KEEP; then echo "kept: $T"; else rm -rf "$T"; fi; }
trap cleanup EXIT
echo "variant: $VARIANT | script under test: $SCRIPT_UNDER_TEST"
echo "sha1 of script under test: $(sha1sum < "$SCRIPT_UNDER_TEST" | cut -d' ' -f1)"

# ---- fake docker --------------------------------------------------------------
mkdir -p "$T/bin"
cat > "$T/bin/docker" <<'FAKE'
#!/usr/bin/env bash
# Fake docker for test_docker_build_push.sh: records, never builds or pushes.
if [ "${1:-}" = "__harness_probe__" ]; then echo SHIM_ACTIVE; exit 0; fi
LOG="${FAKE_DOCKER_LOG:?FAKE_DOCKER_LOG unset}"
{ printf 'CALL'; for a in "$@"; do printf ' [%s]' "$a"; done; printf '\n'; } >> "$LOG"
case "${1:-}" in
  build)
    args=("$@"); ctx="${args[$((${#args[@]} - 1))]}"; df=""; tag=""
    for ((i = 0; i < ${#args[@]}; i++)); do
      case "${args[i]}" in
        -f) df="${args[i+1]}" ;;
        -t) tag="${args[i+1]}" ;;
        --label) echo "BUILD_LABEL ${args[i+1]}" >> "$LOG" ;;
      esac
    done
    {
      echo "BUILD_TAG $tag"
      echo "BUILD_DOCKERFILE $df"
      echo "BUILD_DOCKERFILE_SHA1 $(sha1sum < "$df" | cut -d' ' -f1)"
      echo "BUILD_DOCKERFILE_MARKERS $(grep -o 'HARNESS-MARKER-[A-Z]*' "$df" | tr '\n' ' ')"
      case "$(cd "$(dirname "$df")" && pwd)/" in "$(cd "$ctx" && pwd)"/*) echo "BUILD_DOCKERFILE_IN_CONTEXT yes" ;; *) echo "BUILD_DOCKERFILE_IN_CONTEXT no" ;; esac
      echo "BUILD_CONTEXT $ctx"
      echo "BUILD_CONTEXT_CONTENT_SHA1 $(cd "$ctx" && find . -type f -print0 | LC_ALL=C sort -z | xargs -0 sha1sum | sha1sum | cut -d' ' -f1)"
      for f in harness_untracked.txt harness_A.txt harness_B.txt apt-packages.txt; do
        [ -e "$ctx/$f" ] && echo "BUILD_CONTEXT_HAS $f"
      done
    } >> "$LOG"
    ;;
  login) cat > /dev/null ;;
esac
exit 0
FAKE
chmod +x "$T/bin/docker"
export PATH="$T/bin:$PATH"

# MANDATORY probe: the fake must be what a CHILD process resolves, for this variant.
if [[ "$VARIANT" == sh ]]; then
  probe="$(bash -c 'docker __harness_probe__' 2>&1)"
else
  probe="$("$PWSH" -NoProfile -NonInteractive -Command 'docker __harness_probe__' 2>&1)"
fi
if [[ "$probe" != "SHIM_ACTIVE" ]]; then
  echo "FATAL: the fake docker is not active in a child process (got: '$probe'); refusing to run." >&2
  exit 2
fi
echo "probe: fake docker active ($VARIANT child process)"

# ---- throwaway clone with marked commits --------------------------------------
git clone --quiet --no-hardlinks "$REPO" "$T/repo" || { echo "harness: clone failed" >&2; exit 2; }
R="$T/repo"
git -C "$R" config user.name "harness" && git -C "$R" config user.email "harness@example.invalid"
[[ -e "$R/docker_setup/.env" ]] && { echo "harness: a .env exists in the clone; refusing" >&2; exit 2; }
ORIGIN_MAIN="$(git -C "$R" rev-parse origin/main)"
ROOT_COMMIT="$(git -C "$R" rev-list --max-parents=0 HEAD | tail -1)"
DF_MODEL=docker_setup/Dockerfile.IMPACTncdENGL
DF_PRE=docker_setup/Dockerfile.prerequisite.IMPACTncdENGL

cp "$SCRIPT_UNDER_TEST" "$R/docker_setup/docker_build_push.$VARIANT"
echo "# HARNESS-MARKER-A" >> "$R/$DF_MODEL"; echo "# HARNESS-MARKER-A" >> "$R/$DF_PRE"
echo "only in commit A" > "$R/harness_A.txt"
git -C "$R" add -A && git -C "$R" commit --quiet -m "harness commit A" || exit 2
SHA_A="$(git -C "$R" rev-parse HEAD)"
sed -i 's/HARNESS-MARKER-A/HARNESS-MARKER-B/' "$R/$DF_MODEL" "$R/$DF_PRE"
git -C "$R" rm --quiet harness_A.txt && echo "only in commit B" > "$R/harness_B.txt"
git -C "$R" add -A && git -C "$R" commit --quiet -m "harness commit B" || exit 2
SHA_B="$(git -C "$R" rev-parse HEAD)"
# Dirty working tree: an uncommitted Dockerfile edit and untracked files, which must never reach a build.
echo "# HARNESS-MARKER-DIRTY" >> "$R/$DF_MODEL"; echo "# HARNESS-MARKER-DIRTY" >> "$R/$DF_PRE"
echo "untracked" > "$R/harness_untracked.txt"; echo "untracked" > "$R/docker_setup/harness_untracked.txt"
echo "commits: A=$SHA_A B(HEAD)=$SHA_B origin/main=$ORIGIN_MAIN root=$ROOT_COMMIT"

# Expected context fingerprints, from git archive (same find|sort|sha1sum recipe as the fake).
ctx_sha1() {   # <commit> <subdir or .>
  local d; d="$(mktemp -d -p "$T")"
  git -C "$R" archive "$1" | tar -x -C "$d"
  (cd "$d/$2" && find . -type f -print0 | LC_ALL=C sort -z | xargs -0 sha1sum | sha1sum | cut -d' ' -f1)
  rm -rf "$d"
}
df_sha1() { git -C "$R" show "$1:$2" | sha1sum | cut -d' ' -f1; }
EXP_CTX_B="$(ctx_sha1 "$SHA_B" .)"; EXP_CTX_A="$(ctx_sha1 "$SHA_A" .)"
EXP_CTX_MAIN="$(ctx_sha1 "$ORIGIN_MAIN" .)"; EXP_CTX_PRE_B="$(ctx_sha1 "$SHA_B" docker_setup)"

# ---- runner + assertions ---------------------------------------------------------
PASS=0; FAIL=0
LOG="$T/docker.log"; OUT="$T/out.txt"; RC=0
ok()   { PASS=$((PASS + 1)); echo "  ok   $1"; }
bad()  { FAIL=$((FAIL + 1)); echo "  FAIL $1"; }
# o <sh-name> <ps1-name>: the option spelling for this variant
o() { if [[ "$VARIANT" == sh ]]; then echo "--$1"; else echo "-$2"; fi; }
run() {   # run [--cwd <dir>] <args...>; sets RC, fills $LOG and $OUT
  local cwd="$R/docker_setup"
  if [[ "${1:-}" == --cwd ]]; then cwd="$2"; shift 2; fi
  : > "$LOG"
  local script="$R/docker_setup/docker_build_push.$VARIANT"
  if [[ "$VARIANT" == sh ]]; then
    (cd "$cwd" && FAKE_DOCKER_LOG="$LOG" bash "$script" "$@") > "$OUT" 2>&1 < /dev/null
  else
    (cd "$cwd" && FAKE_DOCKER_LOG="$LOG" "$PWSH" -NoProfile -NonInteractive -File "$script" "$@") > "$OUT" 2>&1 < /dev/null
  fi
  RC=$?
}
field() { grep -m1 "^$1 " "$LOG" | cut -d' ' -f2-; }   # first value of a recorded field
expect_rc()       { if [[ "$RC" -eq "$1" ]]; then ok "$2 (exit $RC)"; else bad "$2 (expected exit $1, got $RC)"; fi; }
expect_rc_nonzero(){ if [[ "$RC" -ne 0 ]]; then ok "$1 (exit $RC)"; else bad "$1 (expected a non-zero exit, got 0)"; fi; }
expect_no_docker(){ if [[ ! -s "$LOG" ]]; then ok "$1"; else bad "$1 (docker was called: $(head -c 160 "$LOG" | tr '\n' ' '))"; fi; }
expect_eq()       { if [[ -n "$2" && "$2" == "$3" ]]; then ok "$1"; else bad "$1 (got '$2', expected '$3')"; fi; }
expect_same()     { if [[ -s "$LOG" && "$2" == "$3" ]]; then ok "$1"; else bad "$1 (got '$2', expected '$3')"; fi; }  # may be empty, but the record may not
expect_has()      { if [[ -s "$2" ]] && grep -qF -- "$3" "$2"; then ok "$1"; else bad "$1 ('$3' not found)"; fi; }
expect_hasnt()    { if [[ ! -s "$2" ]]; then bad "$1 (empty record: nothing to check)"; elif grep -qF -- "$3" "$2"; then bad "$1 ('$3' found)"; else ok "$1"; fi; }
n_builds()        { grep -c "^CALL \[build\]" "$LOG" 2>/dev/null || true; }

check_build() {   # <label> <expected sha> <expected markers> <expected ctx sha1> <expected Dockerfile sha1>
  expect_eq "$1: exactly one docker build" "$(n_builds)" "1"
  expect_eq "$1: label org.opencontainers.image.revision = full sha" \
    "$(grep '^BUILD_LABEL org.opencontainers.image.revision=' "$LOG" | cut -d= -f2)" "$2"
  expect_has "$1: label org.opencontainers.image.source" "$LOG" "BUILD_LABEL org.opencontainers.image.source="
  expect_eq "$1: Dockerfile is the commit's (sha1)" "$(field BUILD_DOCKERFILE_SHA1)" "$5"
  expect_same "$1: Dockerfile markers" "$(field BUILD_DOCKERFILE_MARKERS | sed 's/ *$//')" "$3"
  expect_eq "$1: Dockerfile lies inside the build context" "$(field BUILD_DOCKERFILE_IN_CONTEXT)" "yes"
  expect_eq "$1: build context == git archive of the commit" "$(field BUILD_CONTEXT_CONTENT_SHA1)" "$4"
  expect_hasnt "$1: no untracked file in the context" "$LOG" "BUILD_CONTEXT_HAS harness_untracked.txt"
}

echo; echo "== C1 default (no commit option) builds HEAD = commit B, not the dirty tree"
run Dockerfile.IMPACTncdENGL
expect_rc 0 "C1 exit"
check_build C1 "$SHA_B" "HARNESS-MARKER-B" "$EXP_CTX_B" "$(df_sha1 "$SHA_B" "$DF_MODEL")"
expect_has "C1: context has harness_B.txt" "$LOG" "BUILD_CONTEXT_HAS harness_B.txt"
expect_hasnt "C1: context lacks harness_A.txt" "$LOG" "BUILD_CONTEXT_HAS harness_A.txt"
expect_eq "C1: image name derived from the Dockerfile" "$(field BUILD_TAG)" "impactncdengl:local"
expect_has "C1: warns that HEAD is on no remote branch" "$OUT" "on no remote-tracking branch"
expect_has "C1: notes the dirty working tree is excluded" "$OUT" "NOT in the image"
CTX_C1="$(field BUILD_CONTEXT)"
if [[ -n "$CTX_C1" && ! -e "$CTX_C1" ]]; then ok "C1: temporary build context removed afterwards"; else bad "C1: temporary build context still present ($CTX_C1)"; fi

echo; echo "== C2 an older commit by short sha: its own Dockerfile and context"
run Dockerfile.IMPACTncdENGL "$(o commit Commit)" "${SHA_A:0:9}"
expect_rc 0 "C2 exit"
check_build C2 "$SHA_A" "HARNESS-MARKER-A" "$EXP_CTX_A" "$(df_sha1 "$SHA_A" "$DF_MODEL")"
expect_has "C2: context has harness_A.txt" "$LOG" "BUILD_CONTEXT_HAS harness_A.txt"

echo; echo "== C3 a branch name (origin/main): resolved to its full sha, no 'not pushed' warning"
run Dockerfile.IMPACTncdENGL "$(o commit Commit)" origin/main
expect_rc 0 "C3 exit"
check_build C3 "$ORIGIN_MAIN" "" "$EXP_CTX_MAIN" "$(df_sha1 "$ORIGIN_MAIN" "$DF_MODEL")"
expect_hasnt "C3: no 'not pushed' warning for a remote commit" "$OUT" "on no remote-tracking branch"

echo; echo "== C4 the prerequisite image: context = the commit's docker_setup/"
run Dockerfile.prerequisite.IMPACTncdENGL
expect_rc 0 "C4 exit"
check_build C4 "$SHA_B" "HARNESS-MARKER-B" "$EXP_CTX_PRE_B" "$(df_sha1 "$SHA_B" "$DF_PRE")"
expect_has "C4: context holds apt-packages.txt at its top" "$LOG" "BUILD_CONTEXT_HAS apt-packages.txt"
expect_eq "C4: image name" "$(field BUILD_TAG)" "prerequisite.impactncdengl:local"

echo; echo "== C5 run from the repository root instead of docker_setup/"
run --cwd "$R" docker_setup/Dockerfile.IMPACTncdENGL "$(o commit Commit)" "$SHA_A"
expect_rc 0 "C5 exit"
check_build C5 "$SHA_A" "HARNESS-MARKER-A" "$EXP_CTX_A" "$(df_sha1 "$SHA_A" "$DF_MODEL")"

echo; echo "== C6 tag case preserved, explicit image name"
run Dockerfile.IMPACTncdENGL "$(o image-tag ImageTag)" MixedCase_Tag "$(o image-name ImageName)" Harness.Name
expect_rc 0 "C6 exit"
expect_eq "C6: name lowercased, tag case kept" "$(field BUILD_TAG)" "harness.name:MixedCase_Tag"

echo; echo "== C7 push flow against a fake namespace (fake docker: nothing leaves the host)"
export DOCKERHUB_USERNAME=harness-ns DOCKERHUB_TOKEN=harness-token
run Dockerfile.IMPACTncdENGL "$(o image-tag ImageTag)" harnesstag "$(o push Push)"
unset DOCKERHUB_USERNAME DOCKERHUB_TOKEN
expect_rc 0 "C7 exit"
expect_has "C7: token login" "$LOG" "CALL [login] [-u] [harness-ns] [--password-stdin]"
expect_has "C7: tag for the hub" "$LOG" "CALL [tag] [impactncdengl:harnesstag] [harness-ns/impactncdengl:harnesstag]"
expect_has "C7: push" "$LOG" "CALL [push] [harness-ns/impactncdengl:harnesstag]"
expect_eq "C7: pushed image carries the revision label" \
  "$(grep '^BUILD_LABEL org.opencontainers.image.revision=' "$LOG" | cut -d= -f2)" "$SHA_B"

echo; echo "== C8-C15 errors: nothing may reach docker"
run Dockerfile.IMPACTncdENGL "$(o commit Commit)" no-such-ref-xyz
expect_rc_nonzero "C8 unknown commit"; expect_no_docker "C8: docker not called"
run Dockerfile.IMPACTncdENGL "$(o comit Comit)" "$SHA_A"
expect_rc_nonzero "C9 mistyped option (comit)"; expect_no_docker "C9: docker not called"
run Dockerfile.IMPACTncdENGL "$(o image_tag Image_Tag)" foo
expect_rc_nonzero "C10 mistyped option (image_tag)"; expect_no_docker "C10: docker not called"
run Dockerfile.IMPACTncdENGL Dockerfile.data.IMPACTncdENGL
expect_rc_nonzero "C11 two Dockerfiles"; expect_no_docker "C11: docker not called"
run Dockerfile.IMPACTncdENGL "$(o commit Commit)"
expect_rc_nonzero "C12 option without its value"; expect_no_docker "C12: docker not called"
run Dockerfile.IMPACTncdENGL "$(o commit Commit)" "$ROOT_COMMIT"
expect_rc_nonzero "C13 Dockerfile absent at the commit"; expect_no_docker "C13: docker not called"
run ../Dockerfile.IMPACTncdENGL
expect_rc_nonzero "C14 Dockerfile outside docker_setup/"; expect_no_docker "C14: docker not called"
run
expect_rc_nonzero "C15 no Dockerfile"; expect_no_docker "C15: docker not called"
if [[ "$VARIANT" == sh ]]; then
  run Dockerfile.IMPACTncdENGL --commit no-such-ref-xyz
  expect_rc 2 "C8b usage errors exit 2 (sh)"
  run Dockerfile.IMPACTncdENGL "--commit=${SHA_A:0:9}"
  expect_rc 0 "C16 --commit=<ref> form"
  check_build C16 "$SHA_A" "HARNESS-MARKER-A" "$EXP_CTX_A" "$(df_sha1 "$SHA_A" "$DF_MODEL")"
else
  run Dockerfile.IMPACTncdENGL -Commit no-such-ref-xyz
  expect_rc 2 "C8b usage errors exit 2 (ps1)"
  run Dockerfile.IMPACTncdENGL "-Commit:${SHA_A:0:9}"
  expect_rc 0 "C16 -Commit:<ref> form"
  check_build C16 "$SHA_A" "HARNESS-MARKER-A" "$EXP_CTX_A" "$(df_sha1 "$SHA_A" "$DF_MODEL")"
fi

# The checkout must be untouched by all of this.
if [[ "$(git -C "$REPO" status --porcelain)" == "$CHECKOUT_STATUS_BEFORE" ]]; then ok "checkout untouched (git status as before)"; else bad "checkout's git status changed during the run"; fi

echo; echo "RESULT ($VARIANT): $PASS passed, $FAIL failed"
[[ "$FAIL" -eq 0 ]]
