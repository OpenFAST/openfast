#*********************************************************************************************************************************
# LICENSING
# Copyright (C) 2024-2025  National Renewable Energy Laboratory
# Copyright (C) 2025-2026  National Laboratory of the Rockies
#
#    This file is part of openfast_io.
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#*********************************************************************************************************************************
"""
Regression test for two bugs in test_of_io_pytest.py::test_DLLs_exist:

1. getPaths() takes OF_PATH/REPOSITORY_ROOT/BUILD_DIR keyword arguments, but
   test_DLLs_exist() called `getPaths(OF_PATH=...--build_dir...)`: it passed
   the --build_dir CLI option into the OF_PATH slot instead of the BUILD_DIR
   slot. 'discon_dir' (computed from BUILD_DIR) therefore always used the
   hardcoded default BUILD_DIR from conftest.py, ignoring whatever
   --build_dir the caller passed on the command line. Fixed: `getPaths(
   BUILD_DIR=osp.join(request.config.getoption("--build_dir")))`.

2. The "not found" branch called `sys.exit(1)` instead of failing the test
   via pytest. sys.exit() raises SystemExit, which is not how a pytest test
   is supposed to report a failure (see pytest.fail() below in the "BAD"
   case: a normal FAILED test report, not a raw process exit). Fixed:
   `pytest.fail(...)` with the same message.

This test drives openfast_io/openfast_io/tests/test_of_io_pytest.py::test_DLLs_exist
itself as a subprocess (via `pytest <file>::test_DLLs_exist --build_dir=...`),
once against a synthetic --build_dir that *does* contain
glue-codes/openfast/5MW_Baseline/ServoData/DISCON.dll (must pass, and prove
--build_dir was honoured rather than silently falling back to the real
conftest.py default, which is very unlikely to contain this made-up DLL) and
once against an empty --build_dir (must fail, cleanly, as a pytest test
failure with the expected message -- not hang, not crash the runner).

sys.exit(1) is intentionally left unchanged in test_rtest_cloned() and
test_openfast_executable_exists() in the same file -- out of scope for this
fix (see brief).
"""

import os.path as osp
import subprocess
import sys

TEST_FILE = osp.join(osp.dirname(__file__), "test_of_io_pytest.py")

# Generous but bounded: this subprocess only imports the package and runs a
# single filesystem-existence check, it should never take anywhere near this
# long; the timeout exists only to fail (not hang) a CI run on a regression.
TIMEOUT_S = 120


def _run_dlls_exist(build_dir):
    return subprocess.run(
        [
            sys.executable, "-m", "pytest",
            f"{TEST_FILE}::test_DLLs_exist",
            f"--build_dir={build_dir}",
            "-q",
        ],
        capture_output=True,
        text=True,
        timeout=TIMEOUT_S,
    )


def test_dlls_exist_honours_build_dir_override_and_passes(tmp_path):
    """
    With a --build_dir whose glue-codes/openfast/5MW_Baseline/ServoData/
    contains a DISCON.dll, test_DLLs_exist must pass. Since this synthetic
    directory is not the real conftest.py default BUILD_DIR, this also
    proves the override in getPaths(BUILD_DIR=...) is actually used (the pre-
    fix code, which passed the override into OF_PATH instead, would look for
    DISCON.dll under the *default* BUILD_DIR and fail/crash here instead).
    """
    discon_dir = tmp_path / "glue-codes" / "openfast" / "5MW_Baseline" / "ServoData"
    discon_dir.mkdir(parents=True)
    (discon_dir / "DISCON.dll").write_bytes(b"")

    result = _run_dlls_exist(str(tmp_path))

    assert result.returncode == 0, (
        f"test_DLLs_exist did not pass with a --build_dir containing DISCON.dll "
        f"(returncode={result.returncode}):\n{result.stdout}\n{result.stderr}"
    )
    assert "1 passed" in result.stdout, result.stdout


def test_dlls_exist_missing_dll_fails_cleanly_not_via_sys_exit(tmp_path):
    """
    With an empty --build_dir (no DISCON.dll anywhere under it),
    test_DLLs_exist must report a normal pytest FAILED test (via
    pytest.fail()), not call sys.exit(1) (which raises SystemExit and is not
    a clean, reportable pytest failure).
    """
    result = _run_dlls_exist(str(tmp_path))

    assert "FAILED" in result.stdout, (
        f"expected a normal pytest FAILED report for a missing DISCON.dll, got:\n"
        f"{result.stdout}\n{result.stderr}"
    )
    assert "DISCON.dll not found" in result.stdout, result.stdout
    assert "SystemExit" not in result.stdout + result.stderr, (
        "test_DLLs_exist appears to still raise SystemExit (sys.exit) instead of "
        f"failing via pytest.fail():\n{result.stdout}\n{result.stderr}"
    )
