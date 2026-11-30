#!/usr/bin/env bash
set -euo pipefail

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
version="$(tr -d '[:space:]' < "${repo_root}/Docker/VERSION.txt")"
image_base="${1:-us-central1-docker.pkg.dev/methods-dev-lab/diff-splice-finder/diff-splice-finder}"
image="${image_base}:${version}"
latest="${image_base}:latest"
# Build from the release tag by default, so the image tag and the code inside it match.
dsf_ref="${DSF_REF:-v${version}}"

# Docker/VERSION.txt and DSF.py's VERSION must agree.
py_version="$(sed -n 's/^VERSION = "\(.*\)"$/\1/p' "${repo_root}/DSF.py")"
if [[ "${py_version}" != "${version}" ]]; then
    echo "ERROR: Docker/VERSION.txt (${version}) does not match DSF.py VERSION (${py_version})" >&2
    exit 1
fi

# Resolve the ref to a commit. Passing it as a build arg makes the clone layer's
# cache key commit-specific (a moved branch or re-pointed tag re-clones), and the
# Dockerfile checks the clone against it.
dsf_repo_url="${DSF_REPO_URL:-https://github.com/MethodsDev/Diff-Splice-Finder.git}"
dsf_commit="$(git ls-remote "${dsf_repo_url}" "refs/tags/${dsf_ref}^{}" "refs/tags/${dsf_ref}" "refs/heads/${dsf_ref}" \
    | awk '$2 ~ /\^\{\}$/ {peeled=$1} $2 ~ /^refs\/tags\// && $2 !~ /\^\{\}$/ {tag=$1} $2 ~ /^refs\/heads\// {head=$1}
           END {print (peeled != "" ? peeled : (tag != "" ? tag : head))}')"
if [[ -z "${dsf_commit}" ]]; then
    echo "ERROR: ref ${dsf_ref} not found in ${dsf_repo_url}" >&2
    exit 1
fi

# Layers are cached: system packages, R/Bioconductor and Python dependencies are
# reused across DSF releases and only the clone layer is rebuilt. The base image is
# pinned by digest in the Dockerfile. Set DSF_NO_CACHE=1 for a full rebuild.
cache_args=()
if [[ "${DSF_NO_CACHE:-0}" == "1" ]]; then
    cache_args=(--no-cache --pull)
fi

docker build ${cache_args[@]+"${cache_args[@]}"} \
    --build-arg DSF_REPO_URL="${dsf_repo_url}" \
    --build-arg DSF_REF="${dsf_ref}" \
    --build-arg DSF_COMMIT="${dsf_commit}" \
    --build-arg DSF_VERSION="${version}" \
    -f "${repo_root}/Docker/Dockerfile" -t "${image}" -t "${latest}" "${repo_root}/Docker"

# The code cloned into the image must report the same version.
image_version="$(docker run --rm "${image}" DSF.py --version | awk '{print $NF}')"
if [[ "${image_version}" != "${version}" ]]; then
    echo "ERROR: image ${image} reports DSF version ${image_version}, expected ${version}" >&2
    exit 1
fi
echo "Built ${image} and ${latest} from ${dsf_ref} @ ${dsf_commit} (DSF.py --version: ${image_version})"
