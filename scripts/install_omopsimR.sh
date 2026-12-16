#!/usr/bin/env bash
#
# Install the latest omopsimR from upstream main into this project's active
# renv library. Run from any working directory:
#   bash scripts/install_omopsimR.sh
#
# This development version is not the simulator revision pinned by the
# project and may not reproduce the frozen simulation.

set -euo pipefail

readonly omopsim_url="https://github.com/egillax/omopsim.git"

for command_name in git R Rscript cargo rustc; do
  if ! command -v "$command_name" >/dev/null 2>&1; then
    printf 'Required command not found: %s\n' "$command_name" >&2
    if [[ "$command_name" == "cargo" || "$command_name" == "rustc" ]]; then
      printf 'Install Rust 1.85 or later and add it to PATH.\n' >&2
    fi
    exit 1
  fi
done

if ! rustc_version="$(rustc --version)"; then
  printf '\nFound rustc on PATH, but it could not run.\n' >&2
  printf 'If using rustup, run "rustup show" and install or select ' >&2
  printf 'a toolchain with "rustup default stable".\n' >&2
  exit 1
fi

if [[ ! "$rustc_version" =~ ^rustc[[:space:]]+([0-9]+)\.([0-9]+)\.([0-9]+) ]]
then
  printf 'Could not determine the Rust version: %s\n' "$rustc_version" >&2
  exit 1
fi

rust_major=$((10#${BASH_REMATCH[1]}))
rust_minor=$((10#${BASH_REMATCH[2]}))
if (( rust_major < 1 || (rust_major == 1 && rust_minor < 85) )); then
  printf 'Rust 1.85 or later is required; found %s\n' "$rustc_version" >&2
  exit 1
fi

if ! cargo --version >/dev/null; then
  printf '\nFound cargo on PATH, but it could not run.\n' >&2
  printf 'If using rustup, run "rustup show" and install or select ' >&2
  printf 'a toolchain with "rustup default stable".\n' >&2
  exit 1
fi

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
project_root="$(cd -- "$script_dir/.." && pwd -P)"
cd -- "$project_root"

if [[ ! -f renv.lock || ! -f renv/activate.R || ! -f .Rprofile ]]; then
  printf 'Cannot find the renv project at %s\n' "$project_root" >&2
  exit 1
fi

# Fail before downloading if the restored project dependencies are missing.
Rscript -e '
  required <- c("renv", "DBI", "duckdb")
  missing_packages <- character(length = 0L)
  for (package_name in required) {
    if (!requireNamespace(package = package_name, quietly = TRUE)) {
      missing_packages <- c(missing_packages, package_name)
    }
  }
  if (length(x = missing_packages) > 0L) {
    stop(
      "Missing project dependencies: ", toString(x = missing_packages),
      ". Run renv::restore() from the project root first.",
      call. = FALSE
    )
  }
'

temporary_dir="$(mktemp -d "${TMPDIR:-/tmp}/omopsimR-install.XXXXXXXX")"
trap 'rm -rf -- "$temporary_dir"' EXIT

# renv can print startup messages to stdout, so do not capture its output as
# the library path.
OMOPSIM_LIBRARY_FILE="$temporary_dir/project-library" Rscript -e '
  writeLines(
    text = renv::paths$library(),
    con = Sys.getenv(x = "OMOPSIM_LIBRARY_FILE")
  )
'
project_library="$(<"$temporary_dir/project-library")"
if [[ -z "$project_library" || ! -d "$project_library" ]]; then
  printf 'Could not resolve the project renv library: %s\n' \
    "$project_library" >&2
  exit 1
fi

printf 'Cloning the latest omopsim main branch\n'
git clone --quiet --depth 1 --branch main \
  "$omopsim_url" "$temporary_dir/omopsim"

actual_revision="$(git -C "$temporary_dir/omopsim" rev-parse HEAD)"
printf 'Installing upstream revision %s\n' "$actual_revision"
printf '%s\n' \
  'Warning: this is not necessarily the project-pinned simulator revision.' \
  'The frozen simulation may produce different results with this version.' >&2

printf 'Installing omopsimR into %s\n' "$project_library"
(
  cd -- "$temporary_dir/omopsim"
  NOT_CRAN=true R_LIBS_USER="$project_library" \
    R CMD INSTALL --library="$project_library" r/omopsimR
)

Rscript -e '
  expected <- normalizePath(
    path = renv::paths$library(),
    mustWork = TRUE
  )
  installed <- normalizePath(
    path = dirname(path = find.package(package = "omopsimR")),
    mustWork = TRUE
  )
  if (!identical(x = installed, y = expected)) {
    stop("omopsimR was not loaded from the project library.", call. = FALSE)
  }
  info <- omopsimR::omopsimInfo()
  if (!identical(x = info$backend, y = "extendr")) {
    stop("omopsimR did not report the extendr backend.", call. = FALSE)
  }
  cat(
    "Installed omopsimR with the extendr backend in ",
    installed,
    "\n",
    sep = ""
  )
'
