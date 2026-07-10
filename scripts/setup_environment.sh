#!/usr/bin/env bash
# Rebuilds the `scenicplus` conda env and installs scenicplus (unmodified, from
# the local checkout at ./scenicplus) as a normal pip dependency, plus its
# full pinned dependency tree. Same recipe should be replayed on the HPC
# cluster to keep environments in parity.
#
# scenicplus is not published on PyPI -- the GitHub source tree is the only
# distribution channel, so "pip install scenicplus" below means installing
# the local checkout, not editing it.
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
ENV_NAME="scenicplus"
# Must be in [3.11.0, 3.11.8]: scenicplus itself caps at <=3.11.8, but its
# pinned snakemake==8.5.5 requires >=3.11 -- 3.11.8 exactly is the only
# version satisfying both.
PYTHON_VERSION="3.11.8"

echo "[setup] Recreating conda env '${ENV_NAME}' with python=${PYTHON_VERSION}"
conda env remove -n "${ENV_NAME}" -y || true
conda create -n "${ENV_NAME}" -y "python=${PYTHON_VERSION}"

echo "[setup] Installing HDF5 + PyTables via conda (their pip sdists fail to"
echo "        compile against this machine's clang toolchain: missing HDF5"
echo "        headers, and a hard error on K&R-style C in tables' bundled"
echo "        zlib fork). conda-forge ships working prebuilt binaries."
conda install -n "${ENV_NAME}" -c conda-forge -y hdf5 "pytables=3.9.2"

echo "[setup] Installing pinned dependency tree from requirements.txt"
conda run -n "${ENV_NAME}" python -m pip install --no-cache-dir --upgrade pip
conda run -n "${ENV_NAME}" python -m pip install --no-cache-dir setuptools wheel "cython==0.29.37" "numpy==1.26.4" "pandas==1.5.0"

# pybedtools' sdist doesn't declare setuptools in its build-system requires,
# so it fails inside pip's isolated build venv; every other pinned package
# (notably loomxpy, which uses a poetry build backend) needs isolation left
# on. tables is already installed via conda above (see note there).
# Install everything except those two normally, then pybedtools alone with
# --no-build-isolation so it sees the setuptools/cython/numpy installed above.
grep -vE '^(pybedtools|tables)==' "${REPO_ROOT}/scenicplus/requirements.txt" > /tmp/scenicplus_requirements_filtered.txt
conda run -n "${ENV_NAME}" python -m pip install --no-cache-dir -r /tmp/scenicplus_requirements_filtered.txt
# pybedtools 0.9.1's legacy setup.py needs setuptools<70 (pre-distutils-removal);
# downgrade just for this build, it doesn't affect already-installed packages.
conda run -n "${ENV_NAME}" python -m pip install --no-cache-dir "setuptools<70"
conda run -n "${ENV_NAME}" python -m pip install --no-cache-dir --no-build-isolation "pybedtools==0.9.1"

echo "[setup] Installing scenicplus itself from the local, unmodified checkout"
conda run -n "${ENV_NAME}" python -m pip install --no-cache-dir --no-deps "${REPO_ROOT}/scenicplus"

echo "[setup] Sanity-checking imports"
cat > /tmp/scenicplus_sanity_check.py <<'PY'
import importlib
for mod in ["scenicplus", "scanpy", "loompy", "pycisTopic", "pyscenic", "pycistarget", "ctxcore", "tables", "mudata", "yaml"]:
    try:
        m = importlib.import_module(mod)
        print(f"OK   {mod}: {getattr(m, '__version__', '?')} -- {getattr(m, '__file__', 'NAMESPACE PKG - suspicious!')}")
    except Exception as e:
        print(f"FAIL {mod}: {e}")
        raise
PY
# NOTE: pass the script as a file, not via heredoc on stdin -- `conda run
# python - <<PY` silently executes an empty script (stdin isn't forwarded
# through conda run the way it is for a bare `python`), which looks like a
# successful no-op sanity check instead of failing loudly.
conda run -n "${ENV_NAME}" python /tmp/scenicplus_sanity_check.py

echo "[setup] Done."
