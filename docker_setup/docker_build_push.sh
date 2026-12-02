#!/bin/bash

# This script automates building and pushing a Docker image to Docker Hub.
#
# Features:
# - Builds from ONE named git commit (--commit <ref>, default HEAD): both the
#   build context AND the Dockerfile come from `git archive <commit>`, never
#   from the working tree, so uncommitted edits, untracked files and a
#   Dockerfile edited since the commit cannot leak into the image.
# - Labels every image org.opencontainers.image.revision=<full commit sha>
#   (and org.opencontainers.image.source), so `docker inspect` names the exact
#   commit. Without it, the label is INHERITED from the rocker/r-ver base image
#   and names a rocker-versioned2 commit, not one of this repository.
# - Sources config from `.env` next to this script (DOCKERHUB_USERNAME, etc.)
# - Constructs the image name as: <image-name>:<image-tag>.
# - If pushed to Docker Hub, tagged as <DOCKERHUB_USERNAME>/<image-name>:<image-tag>.
# - Image name and tag can be specified via `--image-name` and `--image-tag`.
# - Uses token-based login if available; otherwise prompts for manual login.
# - A mistyped or unknown option, a missing option value, a second Dockerfile
#   argument, a commit that does not resolve, or a Dockerfile absent at that
#   commit is an ERROR (exit 2) -- checked before Docker is contacted.
# - The model DATA is NOT bundled -- it is downloaded from Zenodo in the data
#   image (see Dockerfile.data.IMPACTncdENGL / download_zenodo_data.R).
#
# Build context, per Dockerfile (all extracted from `git archive <commit>`):
#   Dockerfile.IMPACTncdENGL, Dockerfile.data.IMPACTncdENGL -> the repository root
#   any other Dockerfile (e.g. Dockerfile.prerequisite.IMPACTncdENGL)
#                                                          -> its docker_setup/
#
# Building from a commit that is not on GitHub: the script WARNS when the commit
# is on no remote-tracking branch (e.g. a local-only commit on HEAD), because an
# image pushed from it would name a revision nobody else can check out.
#
# Config:
#   Non-secret config is read from `.env` (in this script's folder):
#     DOCKERHUB_USERNAME, ZENODO_CONCEPT_DOI, DOWNLOAD_DATA, DOCKER_BUILD_NETWORK,
#     PREREQ_IMAGE, DATA_IMAGE
#
# Usage:
#   ./docker_build_push.sh <dockerfile> [--commit <ref>] [--image-name <name>]
#                          [--image-tag <tag>] [--push]
#   (--opt=value is accepted for --commit, --image-name and --image-tag)
#   <dockerfile> is a Dockerfile NAME in docker_setup/ (a ./ or docker_setup/
#   prefix is accepted); it is read from the commit, not from disk.
#
# Examples:
#   ./docker_build_push.sh Dockerfile.IMPACTncdENGL                      # build HEAD
#   ./docker_build_push.sh Dockerfile.IMPACTncdENGL --commit origin/main # GitHub's main
#   ./docker_build_push.sh Dockerfile.IMPACTncdENGL --commit 5a3f629 --image-tag test
#   ./docker_build_push.sh Dockerfile.IMPACTncdENGL --push               # build + push
#   ./docker_build_push.sh Dockerfile.prerequisite.IMPACTncdENGL         # prerequisite image

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
IMAGE_SOURCE_URL="${IMAGE_SOURCE_URL:-https://github.com/ChristK/IMPACTncd_Engl}"

usage() {
  cat <<'EOF'
Usage: docker_build_push.sh <dockerfile> [--commit <ref>] [--image-name <name>]
                            [--image-tag <tag>] [--push]
  <dockerfile>         Dockerfile name in docker_setup/ (read from the commit)
  --commit <ref>       commit, branch or tag to build from (default: HEAD)
  --image-name <name>  image name (default: derived from the Dockerfile name)
  --image-tag <tag>    image tag (default: local)
  --push               push to Docker Hub after a successful build
  -h, --help           show this help
EOF
}

die_usage() {
  echo "Error: $1" >&2
  echo >&2
  usage >&2
  exit 2
}

# Parse arguments. Anything that is not a known option is either THE Dockerfile
# (exactly one) or an error: a typo such as --comit or --image_tag must never be
# silently taken for the Dockerfile name or ignored.
IMAGE_TAG="local"
PUSH_IMAGE=false
DOCKERFILE=""
COMMIT_REF="HEAD"
IMAGE_NAME_OPT=false   # --image-name given on the command line (may still be empty: an error)

need_value() {   # <option> <number of remaining args>
  if [[ "$2" -lt 2 ]]; then die_usage "option '$1' needs a value."; fi
}

while [[ "$#" -gt 0 ]]; do
  case "$1" in
    --image-name)   need_value "$1" "$#"; IMAGE_NAME="$2"; IMAGE_NAME_OPT=true; shift 2 ;;
    --image-name=*) IMAGE_NAME="${1#*=}"; IMAGE_NAME_OPT=true; shift ;;
    --image-tag)    need_value "$1" "$#"; IMAGE_TAG="$2"; shift 2 ;;
    --image-tag=*)  IMAGE_TAG="${1#*=}"; shift ;;
    --commit)       need_value "$1" "$#"; COMMIT_REF="$2"; shift 2 ;;
    --commit=*)     COMMIT_REF="${1#*=}"; shift ;;
    --push)         PUSH_IMAGE=true; shift ;;
    -h|--help)      usage; exit 0 ;;
    -*)             die_usage "unknown option '$1'." ;;
    *)
      if [[ -n "$DOCKERFILE" ]]; then
        die_usage "only one Dockerfile may be given (got '$DOCKERFILE' and '$1')."
      fi
      DOCKERFILE="$1"; shift ;;
  esac
done

if [[ -z "$DOCKERFILE" ]]; then
  die_usage "Dockerfile argument is required."
fi
if [[ -z "$COMMIT_REF" ]]; then die_usage "--commit needs a non-empty value."; fi
if [[ "$IMAGE_NAME_OPT" == true && -z "$IMAGE_NAME" ]]; then die_usage "--image-name needs a non-empty value."; fi
if [[ -z "$IMAGE_TAG" ]]; then die_usage "--image-tag needs a non-empty value."; fi

# --- Resolve the commit and the Dockerfile AT that commit -----------------------
REPO_ROOT="$(git -C "$SCRIPT_DIR" rev-parse --show-toplevel 2>/dev/null)" || {
  echo "Error: $SCRIPT_DIR is not inside a git repository." >&2; exit 2; }

COMMIT_SHA="$(git -C "$REPO_ROOT" rev-parse --verify --quiet "${COMMIT_REF}^{commit}")" || {
  echo "Error: --commit '${COMMIT_REF}' does not name a commit in $REPO_ROOT." >&2; exit 2; }

# The Dockerfile is a NAME in docker_setup/; a ./ or docker_setup/ prefix (or the
# absolute path of this folder) is tolerated, anything else is refused rather than
# guessed at.
DOCKERFILE_BASE="$(basename "$DOCKERFILE")"
DOCKERFILE_DIR="$(dirname "$DOCKERFILE")"
if [[ "$DOCKERFILE_DIR" != "." && "$DOCKERFILE_DIR" != "docker_setup" && \
      "$DOCKERFILE_DIR" != "./docker_setup" && "$DOCKERFILE_DIR" != "$SCRIPT_DIR" ]]; then
  die_usage "the Dockerfile must be a file in docker_setup/ (got '$DOCKERFILE')."
fi
DOCKERFILE_REPO_PATH="docker_setup/${DOCKERFILE_BASE}"
if ! git -C "$REPO_ROOT" cat-file -e "${COMMIT_SHA}:${DOCKERFILE_REPO_PATH}" 2>/dev/null; then
  echo "Error: ${DOCKERFILE_REPO_PATH} does not exist at commit ${COMMIT_SHA} ('${COMMIT_REF}')." >&2
  exit 2
fi

# Function for timestamped log messages
log() {
  echo "$(date '+%Y-%m-%d %H:%M:%S') - $1"
}

log "Building from commit ${COMMIT_SHA} ('${COMMIT_REF}': $(git -C "$REPO_ROOT" log -1 --format='%ci %s' "$COMMIT_SHA"))"
# A commit on no remote-tracking branch is probably local-only: an image pushed
# from it would name a revision nobody else can check out. Warn, do not refuse
# (testing a local commit is legitimate).
if [[ -z "$(git -C "$REPO_ROOT" branch -r --contains "$COMMIT_SHA" 2>/dev/null)" ]]; then
  log "WARNING: commit ${COMMIT_SHA} is on no remote-tracking branch (not pushed?)."
fi
if [[ -n "$(git -C "$REPO_ROOT" status --porcelain 2>/dev/null)" ]]; then
  log "NOTE: the working tree has uncommitted or untracked changes; they are NOT in the image."
fi

# --- Docker Permission Check ---
# Check if the user can connect to the Docker daemon
if ! docker info > /dev/null 2>&1; then
  echo "---------------------------------------------------------------------"
  echo "Error: Cannot connect to the Docker daemon."
  echo "Please ensure Docker is running and you have the necessary permissions."
  echo "You might need to:"
  echo "  1. Start the Docker daemon."
  echo "  2. Add your user to the 'docker' group:"
  echo "     sudo usermod -aG docker $USER"
  echo "     (You'll need to log out and back in for this change to take effect)"
  echo "  3. Or run this script using 'sudo':"
  echo "     sudo ./setup_dev_docker_env.sh [options]"
  echo "---------------------------------------------------------------------"
  exit 1
fi
# --- End Docker Permission Check ---

# Source .env file for non-secret config (DOIs, usernames, flags).
# The .env file is gitignored. Permissions should be restricted: chmod 600 .env
# It is read from THIS script's folder (docker_setup/), whatever the current
# directory is.
# CALLER-ENV PRECEDENCE for the base-image overrides: a caller that explicitly
# sets PREREQ_IMAGE/DATA_IMAGE (build_push_data.sh exports the branch-specific
# prerequisite on non-main branches) must not have it silently clobbered by a
# stray line in .env — an explicit environment beats a config-file default.
_CALLER_PREREQ_IMAGE="${PREREQ_IMAGE:-}"
_CALLER_DATA_IMAGE="${DATA_IMAGE:-}"
if [[ -f "$SCRIPT_DIR/.env" ]]; then
  echo "Sourcing config from $SCRIPT_DIR/.env"
  set -a
  source "$SCRIPT_DIR/.env"
  set +a
fi
if [[ -n "$_CALLER_PREREQ_IMAGE" && "$_CALLER_PREREQ_IMAGE" != "${PREREQ_IMAGE:-}" ]]; then
  echo "NOTE: keeping caller-provided PREREQ_IMAGE=${_CALLER_PREREQ_IMAGE} (overrides .env)"
  PREREQ_IMAGE="$_CALLER_PREREQ_IMAGE"
fi
if [[ -n "$_CALLER_DATA_IMAGE" && "$_CALLER_DATA_IMAGE" != "${DATA_IMAGE:-}" ]]; then
  echo "NOTE: keeping caller-provided DATA_IMAGE=${_CALLER_DATA_IMAGE} (overrides .env)"
  DATA_IMAGE="$_CALLER_DATA_IMAGE"
fi


# Respect a user-defined name if provided, otherwise derive from the Dockerfile
if [[ -z "${IMAGE_NAME:-}" ]]; then
  IMAGE_NAME="$(echo "$DOCKERFILE_BASE" | sed 's/^[Dd]ockerfile\.//' | tr '[:upper:]' '[:lower:]')"
fi

# Convert the image NAME to lowercase — Docker requires lowercase repository
# names. The TAG is deliberately case-PRESERVED: Docker tags are case-sensitive
# and may contain uppercase, and callers align tags with git branch names
# (e.g. data.impactncdengl:Report_1, prerequisite.impactncdengl:update_from_JPN
# — the CI workflows push case-preserved branch tags). Lowercasing the tag here
# would push data:report_1 while CI resolves data:Report_1 (silent fallback to
# :latest) and then crash the caller's retag step after the full build.
if [[ "$IMAGE_NAME" != "${IMAGE_NAME,,}" ]]; then
    echo "Image name '$IMAGE_NAME' converted to lowercase."
    IMAGE_NAME="${IMAGE_NAME,,}"
fi

# Construct the image name for building
BUILD_IMAGE_NAME="${IMAGE_NAME}:${IMAGE_TAG}"

# Skip credential checks if push argument is false
if [ "$PUSH_IMAGE" = true ]; then
  if [[ -z "${DOCKERHUB_USERNAME:-}" ]]; then
    read -p "Enter your Docker Hub username: " DOCKERHUB_USERNAME
  fi

  # Construct the full image name for pushing
  FULL_IMAGE_NAME="${DOCKERHUB_USERNAME}/${IMAGE_NAME}:${IMAGE_TAG}"

  log "Logging into Docker Hub..."
  if [[ -z "${DOCKERHUB_USERNAME:-}" || -z "${DOCKERHUB_TOKEN:-}" ]]; then
    log "Environment variables DOCKERHUB_USERNAME and/or DOCKERHUB_TOKEN not set."
    log "Please log in manually:"
    docker login
  else
    if echo "$DOCKERHUB_TOKEN" | docker login -u "$DOCKERHUB_USERNAME" --password-stdin; then
      log "Docker login successful."
    else
      log "Docker login failed."
      exit 1
    fi
  fi
fi

# --- Build context: `git archive` of the commit -------------------------------
# The whole tree of the commit is extracted, so the Dockerfile and every file it
# COPYs come from the same commit. Using only committed files also keeps
# sensitive files (.env, tokens) and other untracked content out of the image.
# The model DATA is NOT bundled — it is downloaded from Zenodo in the data image.
log "Building Docker image..."
BUILD_CONTEXT_DIR=$(mktemp -d)
trap 'rm -rf "$BUILD_CONTEXT_DIR"' EXIT
log "Creating build context from commit ${COMMIT_SHA}..."
git -C "$REPO_ROOT" archive "$COMMIT_SHA" | tar -x -C "$BUILD_CONTEXT_DIR"

if [[ "$DOCKERFILE_BASE" == "Dockerfile.IMPACTncdENGL" || "$DOCKERFILE_BASE" == "Dockerfile.data.IMPACTncdENGL" ]]; then
  BUILD_CONTEXT="$BUILD_CONTEXT_DIR"
else
  # e.g. the prerequisite image, whose COPY lines are relative to docker_setup/
  BUILD_CONTEXT="$BUILD_CONTEXT_DIR/docker_setup"
fi
DOCKERFILE_IN_CONTEXT="$BUILD_CONTEXT_DIR/$DOCKERFILE_REPO_PATH"
log "Build context ready at $BUILD_CONTEXT (Dockerfile: ${DOCKERFILE_REPO_PATH} @ ${COMMIT_SHA:0:12})"

# Pass the Zenodo concept DOI (and download flag) from .env to the build, so the
# image downloads the matching data record. The Dockerfile has sensible
# defaults (the published record, DOWNLOAD_DATA=true) if these are unset.
BUILD_ARGS=()
[[ -n "${ZENODO_CONCEPT_DOI:-}" ]] && BUILD_ARGS+=(--build-arg "ZENODO_CONCEPT_DOI=${ZENODO_CONCEPT_DOI}")
[[ -n "${DOWNLOAD_DATA:-}" ]] && BUILD_ARGS+=(--build-arg "DOWNLOAD_DATA=${DOWNLOAD_DATA}")
# Base-image overrides (the Dockerfiles declare ARG PREREQ_IMAGE / DATA_IMAGE
# with :local defaults). Lets a caller point the build at e.g. a branch-tagged
# base from Docker Hub, as build_push_data.sh does for non-main branches:
#   PREREQ_IMAGE=chriskypri/prerequisite.impactncdengl:<branch>
[[ -n "${PREREQ_IMAGE:-}" ]] && BUILD_ARGS+=(--build-arg "PREREQ_IMAGE=${PREREQ_IMAGE}")
[[ -n "${DATA_IMAGE:-}" ]] && BUILD_ARGS+=(--build-arg "DATA_IMAGE=${DATA_IMAGE}")

# Provenance labels on the FINAL image (they override the values inherited from
# the rocker/r-ver base, whose revision label names a rocker-versioned2 commit).
LABEL_ARGS=(--label "org.opencontainers.image.revision=${COMMIT_SHA}"
            --label "org.opencontainers.image.source=${IMAGE_SOURCE_URL}")

# Optional build network. Some hosts use an internal DNS that the Docker bridge
# network cannot reach, which makes apt (prerequisite image) and the in-build
# Zenodo download (main image) fail to resolve names. Set
# DOCKER_BUILD_NETWORK=host (e.g. in .env) to build with host networking.
# Unset = Docker's default bridge network.
NETWORK_ARG=()
[[ -n "${DOCKER_BUILD_NETWORK:-}" ]] && NETWORK_ARG=(--network "${DOCKER_BUILD_NETWORK}")

if docker build --no-cache ${NETWORK_ARG[@]+"${NETWORK_ARG[@]}"} ${BUILD_ARGS[@]+"${BUILD_ARGS[@]}"} \
     "${LABEL_ARGS[@]}" -f "$DOCKERFILE_IN_CONTEXT" -t "$BUILD_IMAGE_NAME" "$BUILD_CONTEXT"; then
  log "Docker image built successfully."
else
  log "Docker image build failed."
  exit 1
fi

# Push the Docker image to Docker Hub
if [ "$PUSH_IMAGE" = true ]; then
  log "Tagging Docker image for Docker Hub..."
  docker tag "$BUILD_IMAGE_NAME" "$FULL_IMAGE_NAME"

  log "Pushing Docker image to Docker Hub..."
  if docker push "$FULL_IMAGE_NAME"; then
    log "Docker image pushed successfully."
  else
    log "Docker push failed."
    exit 1
  fi
else
  log "Skipping Docker push as --push argument not provided."
fi

# Display the final Docker image name
echo "Final Docker image name: ${IMAGE_NAME}:${IMAGE_TAG} (org.opencontainers.image.revision=${COMMIT_SHA})"
