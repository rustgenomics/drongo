#!/usr/bin/env bash
set -euo pipefail

# Build portable macOS release tarballs (aarch64-apple-darwin & x86_64-apple-darwin)
# locally on macOS from an exact git tag and attach them to the GitHub Release,
# preserving Linux checksums in SHA256SUMS.txt.
#
# Usage: ./scripts/publish-macos-release.sh [tag]

BIN_NAME="drongo"
CARGO_ARGS=(--locked --bin drongo)
EXTRA_DOCS=(LICENSE README.md)

if [ "$(uname -s)" != "Darwin" ]; then
  echo "ERROR: this script must be run on macOS" >&2
  exit 1
fi

REPO_ROOT="$(git rev-parse --show-toplevel)"
cd "${REPO_ROOT}"

TAG="${1:-$(git describe --tags --abbrev=0)}"
if ! git rev-parse -q --verify "refs/tags/${TAG}" >/dev/null; then
  echo "ERROR: git tag '${TAG}' not found" >&2
  exit 1
fi

for cmd in cargo rustup gh otool shasum tar; do
  command -v "${cmd}" >/dev/null 2>&1 || { echo "ERROR: missing required command '${cmd}'" >&2; exit 1; }
done

INSTALLED_TARGETS="$(rustup target list --installed)"
for target in aarch64-apple-darwin x86_64-apple-darwin; do
  if ! printf '%s\n' "${INSTALLED_TARGETS}" | grep -qx "${target}"; then
    echo "Installing missing rustup target: ${target}"
    rustup target add "${target}"
  fi
done

TMP_ROOT="$(mktemp -d "${TMPDIR:-/tmp}/macos-release-${BIN_NAME}.XXXXXX")"
WORKTREE="${TMP_ROOT}/src"
STAGE="${TMP_ROOT}/stage"
OUT="${TMP_ROOT}/out"
mkdir -p "${STAGE}" "${OUT}"

cleanup() {
  git -C "${REPO_ROOT}" worktree remove --force "${WORKTREE}" >/dev/null 2>&1 || true
  rm -rf "${TMP_ROOT}"
}
trap cleanup EXIT

git worktree add --detach "${WORKTREE}" "${TAG}" >/dev/null

export CARGO_TARGET_DIR="${REPO_ROOT}/target"
export PKG_CONFIG=/bin/false
export LZMA_API_STATIC=1
export CARGO_PROFILE_RELEASE_STRIP=symbols
export MACOSX_DEPLOYMENT_TARGET=11.0
export COPYFILE_DISABLE=1

HOST_ARCH="$(uname -m)"

for target in aarch64-apple-darwin x86_64-apple-darwin; do
  if [ "${target}" = "aarch64-apple-darwin" ]; then
    export CMAKE_OSX_ARCHITECTURES=arm64
    EXPECTED_ARCH="arm64"
  else
    export CMAKE_OSX_ARCHITECTURES=x86_64
    EXPECTED_ARCH="x86_64"
  fi

  echo "==> Building ${BIN_NAME} ${TAG} (${target})"
  (cd "${WORKTREE}" && cargo build --release --target "${target}" "${CARGO_ARGS[@]}")

  BIN="${CARGO_TARGET_DIR}/${target}/release/${BIN_NAME}"
  FILE_DESC="$(file "${BIN}")"
  echo "    ${FILE_DESC}"
  if ! printf '%s\n' "${FILE_DESC}" | grep -q "${EXPECTED_ARCH}"; then
    echo "ERROR: expected ${EXPECTED_ARCH} Mach-O binary, got: ${FILE_DESC}" >&2
    exit 1
  fi

  if [ "${HOST_ARCH}" = "${EXPECTED_ARCH}" ]; then
    "${BIN}" --version
    "${BIN}" --help >/dev/null
  fi

  OTOOL_OUT="$(otool -L "${BIN}")"
  printf '%s\n' "${OTOOL_OUT}"
  if printf '%s\n' "${OTOOL_OUT}" | grep -E "/opt/homebrew|/usr/local|lib(bz2|lzma)"; then
    echo "ERROR: non-portable Homebrew or libbz2/liblzma dynamic linkage detected" >&2
    exit 1
  fi

  NAME="${BIN_NAME}-${TAG}-${target}"
  mkdir -p "${STAGE}/${NAME}"
  cp "${BIN}" "${STAGE}/${NAME}/${BIN_NAME}"
  for doc in "${EXTRA_DOCS[@]}"; do
    cp "${WORKTREE}/${doc}" "${STAGE}/${NAME}/"
  done

  tar -C "${STAGE}" -czf "${OUT}/${NAME}.tar.gz" "${NAME}"
  (cd "${OUT}" && shasum -a 256 "${NAME}.tar.gz" > "${NAME}.tar.gz.sha256")
done

: > "${OUT}/merged.sha256"
if gh release view "${TAG}" >/dev/null 2>&1; then
  if gh release download "${TAG}" -p SHA256SUMS.txt -O "${OUT}/existing.sha256" 2>/dev/null; then
    grep -v 'apple-darwin\.tar\.gz$' "${OUT}/existing.sha256" >> "${OUT}/merged.sha256" || true
  fi
  cat "${OUT}"/*.tar.gz.sha256 >> "${OUT}/merged.sha256"
  LC_ALL=C sort -u "${OUT}/merged.sha256" > "${OUT}/SHA256SUMS.txt"
  gh release upload "${TAG}" "${OUT}"/*.tar.gz "${OUT}/SHA256SUMS.txt" --clobber
else
  cat "${OUT}"/*.tar.gz.sha256 | LC_ALL=C sort -u > "${OUT}/SHA256SUMS.txt"
  gh release create "${TAG}" --generate-notes "${OUT}"/*.tar.gz "${OUT}/SHA256SUMS.txt"
fi

echo "==> Published macOS assets for ${BIN_NAME} ${TAG}:"
cat "${OUT}/SHA256SUMS.txt"
