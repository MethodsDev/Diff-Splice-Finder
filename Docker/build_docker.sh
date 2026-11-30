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

docker build --pull --no-cache \
    --build-arg DSF_REF="${dsf_ref}" \
    --build-arg DSF_VERSION="${version}" \
    -f "${repo_root}/Docker/Dockerfile" -t "${image}" -t "${latest}" "${repo_root}/Docker"

# The code cloned into the image must report the same version.
image_version="$(docker run --rm "${image}" DSF.py --version | awk '{print $NF}')"
if [[ "${image_version}" != "${version}" ]]; then
    echo "ERROR: image ${image} reports DSF version ${image_version}, expected ${version}" >&2
    exit 1
fi
echo "Built ${image} and ${latest} from ${dsf_ref} (DSF.py --version: ${image_version})"
