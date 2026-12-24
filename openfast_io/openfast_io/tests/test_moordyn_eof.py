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
Regression test for two bugs that combined to cause an infinite loop in
read_MoorDyn() (and, via the shared root cause, in any other io/ reader that
calls parsing.readline_filterComments()):

1. moordyn.py OUTPUTS-section typo: the terminator check was
       while (data_line[0] and data_line[0][:3] != '---') and not ('END' in data_line):
   but at that point `data_line` is a *raw string* (not a split list), so
   `data_line[0]` is just its first character and `data_line[0][:3]` can
   never equal '---' (a 1-character string sliced to 3 is still that 1
   character). That makes the dashed '--- need this line ---' terminator
   that most MoorDyn primary input files rely on silently ineffective:
   files with no literal 'END' line run the loop past the real end of the
   OUTPUTS section. Fixed in moordyn.py: `data_line[0][:3]` -> `data_line[:3]`.

2. parsing.py root cause: readline_filterComments() never checked for EOF.
   Once the file is exhausted, f.readline() returns '' forever, and the
   `while read: line = f.readline().strip(); if len(line)>0: ...` loop
   never sets `read = False`, so it spins forever instead of returning.
   Fixed in parsing.py: readline_filterComments() now returns '' at true
   EOF (checked on the raw, pre-strip() line, so a blank line inside the
   file -- which still has a '\\n' -- is not mistaken for EOF).

Bug 1 alone made the dashed-only OUTPUTS terminator (the common case in the
shipped r-test corpus) ineffective, so reaching EOF was common. Bug 2 meant
that once EOF was reached -- whether via bug 1 or a genuinely truncated
file -- the reader spun forever instead of failing fast. Fixing 1 alone
(without 2) still leaves every truncated/malformed file hanging; fixing 2
alone (without 1) still leaves every well-formed dashed-only-terminator
file hanging, since it never reaches EOF through its own bug. Both are
needed.

Every other caller of readline_filterComments() in moordyn.py indexes
straight into the `.split()` result (e.g. `data_line[0]`, `data_line[1]`)
or is read_NonLinearEA()'s `while data_line:` loop, which is the one place
the format legitimately ends at EOF with no terminator at all. With the
parsing.py fix, '' makes `.split()` return `[]`: for the indexing callers
this raises IndexError immediately (a fast, loud failure, not silently
wrong data); for read_NonLinearEA() `while []:` is False and the loop ends
normally, which is the intended behavior. See test_read_nonlinear_ea_ends_
at_eof_without_error below for a direct check of that case.

Fixtures:

moordyn_truncated_eof.dat (moordyn_BodiesAndRods.dat below, with its final
dashed terminator line removed) has an OUTPUTS section with neither a
dashed terminator nor a literal 'END', so it genuinely runs off the end of
the file. Under the pre-fix code this hangs read_MoorDyn() forever; after
the fix it must raise some exception instead (IndexError, from indexing
the now-empty `''.split()` result -- see bug 1/2 interaction above).

moordyn_BodiesAndRods.dat (trimmed from
reg_tests/r-test/modules/moordyn/md_BodiesAndRods/moordyn.dat) is a
genuine, valid glue-code MoorDyn file whose OUTPUTS section is terminated
only by a dashed line, with no literal 'END' -- the common case in the
shipped r-test corpus. Under the pre-fix code this file *also* hung
forever (bug 1: the dashed terminator never matched), even though the file
is well-formed and complete. After the fix it must read correctly without
raising.

moordyn_5MW_OC4Semi.dat (trimmed from
reg_tests/r-test/modules/moordyn/md_5MW_OC4Semi/moordyn.dat) has a literal
'END' line in its OUTPUTS section, so it happened to read correctly even
before the fix; it is kept here as a second "known-good" counterpart to
confirm the fix did not break ordinary reads.

No OpenFAST binary or r-test checkout is required: this calls the io/
module functions directly against minimal fixtures under tests/data/.
"""

import multiprocessing
import os.path as osp

from openfast_io.io.moordyn import read_MoorDyn, read_NonLinearEA
from openfast_io.io.aerodyn import read_AeroDynPolar

TEST_DATA_DIR = osp.join(osp.dirname(__file__), "data")
TRUNCATED_FIXTURE = osp.join(TEST_DATA_DIR, "moordyn_truncated_eof.dat")
NO_END_FIXTURE = osp.join(TEST_DATA_DIR, "moordyn_BodiesAndRods.dat")
GOOD_FIXTURE = osp.join(TEST_DATA_DIR, "moordyn_5MW_OC4Semi.dat")
AERODYN_TRUNCATED_POLAR_FIXTURE = osp.join(TEST_DATA_DIR, "aerodyn_polar_truncated.dat")

# Generous but bounded: a correct read of any fixture here takes a fraction
# of a second. If this regresses to the pre-fix infinite loop, the
# subprocess below is killed at this timeout and the test fails instead of
# hanging CI.
TIMEOUT_S = 15


def _run_in_subprocess_with_timeout(target, args, timeout_s=TIMEOUT_S):
    """Run `target(*args, queue)` in a subprocess with a hard wall-clock
    timeout, so that a regression to an infinite loop fails the calling
    test (process killed, "hung" returned) instead of hanging the test
    run / CI indefinitely."""
    ctx = multiprocessing.get_context("spawn")
    queue = ctx.Queue()
    proc = ctx.Process(target=target, args=(*args, queue))
    proc.start()
    proc.join(timeout_s)

    if proc.is_alive():
        proc.terminate()
        proc.join()
        return "hung", None, None

    if not queue.empty():
        result = queue.get()
        if result[0] == "ok":
            return "ok", result[1], None
        return "error", result[1], result[2]

    # Process exited without putting anything on the queue (e.g. crashed).
    return "crashed", None, None


def _read_moordyn_into_queue(moordyn_file, queue):
    fst_vt = {"MoorDyn": {}, "outlist": {"MoorDyn": {}}, "WaterKin": {}}
    try:
        read_MoorDyn(fst_vt, moordyn_file)
    except Exception as exc:  # noqa: BLE001 - we want to report *any* exception back
        queue.put(("error", type(exc).__name__, str(exc)))
        return
    queue.put(("ok", fst_vt))


def _run_read_moordyn_with_timeout(moordyn_file, timeout_s=TIMEOUT_S):
    return _run_in_subprocess_with_timeout(_read_moordyn_into_queue, (moordyn_file,), timeout_s)


def _read_nonlinear_ea_into_queue(stiffness_file, queue):
    try:
        result = read_NonLinearEA({}, stiffness_file)
    except Exception as exc:  # noqa: BLE001
        queue.put(("error", type(exc).__name__, str(exc)))
        return
    queue.put(("ok", result))


def _run_read_nonlinear_ea_with_timeout(stiffness_file, timeout_s=TIMEOUT_S):
    return _run_in_subprocess_with_timeout(_read_nonlinear_ea_into_queue, (stiffness_file,), timeout_s)


def _read_aerodyn_polar_into_queue(af_filename, queue):
    fst_vt = {
        "AeroDyn": {
            "NumAFfiles": 1,
            "AFNames": [af_filename],
            "InCol_Alfa": 1,
            "InCol_Cl": 2,
            "InCol_Cd": 3,
            "InCol_Cm": 4,
            "InCol_Cpmin": 0,
        }
    }
    try:
        read_AeroDynPolar(fst_vt)
    except Exception as exc:  # noqa: BLE001
        queue.put(("error", type(exc).__name__, str(exc)))
        return
    queue.put(("ok", fst_vt))


def _run_read_aerodyn_polar_with_timeout(af_filename, timeout_s=TIMEOUT_S):
    return _run_in_subprocess_with_timeout(_read_aerodyn_polar_into_queue, (af_filename,), timeout_s)


def test_moordyn_truncated_outputs_section_raises_instead_of_hanging():
    """
    Before the fix: read_MoorDyn() on a MoorDyn primary input file whose
    OUTPUTS section runs off the end of the file (no dashed terminator and
    no literal 'END') hangs forever.

    After the fix: it must finish within TIMEOUT_S seconds and raise *some*
    exception, not hang and not silently return partial data. The specific
    exception type is not load-bearing here (it is whatever indexing an
    empty list first fails on), only that it is fast and loud.
    """
    status, info, message = _run_read_moordyn_with_timeout(TRUNCATED_FIXTURE)

    assert status != "hung", (
        "read_MoorDyn() hung on a truncated MoorDyn file whose OUTPUTS section runs off "
        "the end of the file (regression of the OUTPUTS-section EOF infinite loop)"
    )
    assert status == "error", f"expected an exception, got status={status!r} info={info!r}"


def test_moordyn_outputs_section_terminated_only_by_dashes_reads_correctly():
    """
    Before the fix: read_MoorDyn() also hung on this file even though it is
    well-formed and complete, because the dashed '--- need this line ---'
    terminator check itself was broken (data_line[0][:3] instead of
    data_line[:3]) and this file has no literal 'END' line to fall back on.

    After the fix: it must read correctly (no hang, no error).
    """
    status, info, message = _run_read_moordyn_with_timeout(NO_END_FIXTURE)

    assert status != "hung", (
        "read_MoorDyn() hung on a well-formed MoorDyn file whose OUTPUTS section is "
        "terminated only by a dashed line (regression of the OUTPUTS-section dashed "
        "terminator check)"
    )
    assert status == "ok", f"expected a successful read, got status={status!r} message={message!r}"
    assert info["MoorDyn"]["Line_ID"] == [1, 2, 3]
    assert info["outlist"]["MoorDyn"]["Body1PZ"] is True


def test_moordyn_normal_glue_code_file_still_reads_correctly():
    """
    Control case: an ordinary glue-code MoorDyn primary input file (with a
    literal 'END' line terminating OUTPUTS) must still read correctly and
    quickly after the fix.
    """
    status, fst_vt, message = _run_read_moordyn_with_timeout(GOOD_FIXTURE)

    assert status == "ok", f"expected a successful read, got status={status!r} message={message!r}"
    assert fst_vt["MoorDyn"]["Line_ID"] == [1, 2, 3]
    assert fst_vt["MoorDyn"]["LineType"] == ["main", "main", "main"]
    assert fst_vt["outlist"]["MoorDyn"]["FairTen1"] is True
    assert fst_vt["outlist"]["MoorDyn"]["P6Pz"] is True


def test_read_nonlinear_ea_ends_at_eof_without_error():
    """
    read_NonLinearEA()'s table legitimately ends at EOF with no terminator
    line at all (`while data_line:` with no '---'/'END' check). This is the
    one caller that depends on readline_filterComments() returning '' (so
    the split-list is [] and the while-loop condition is naturally False)
    rather than raising. Confirms the parsing.py fix does not turn this
    legitimate EOF-terminated read into an error, and does not hang either.
    """
    # 3-row NonLinearEA table, no terminator - EOF is the only "end" marker
    # this format has.
    import tempfile

    with tempfile.NamedTemporaryFile(mode="w", suffix=".txt", delete=False) as tf:
        tf.write("NonLinearEA table\nStrain    Tension\n(-)       (N)\n")
        tf.write("0.01 1000.0\n0.02 2000.0\n0.03 3000.0\n")
        stiffness_file = tf.name

    status, result, message = _run_read_nonlinear_ea_with_timeout(stiffness_file)

    assert status != "hung", "read_NonLinearEA() hung on an EOF-terminated (no marker) table"
    assert status == "ok", f"expected a successful read, got status={status!r} message={message!r}"
    assert result["Strain"] == [[0.01], [0.02], [0.03]]
    assert result["Tension"] == [[1000.0], [2000.0], [3000.0]]


def test_aerodyn_polar_truncated_mid_table_raises_instead_of_hanging():
    """
    Regression test for the same readline_filterComments() EOF spin, hit
    through io/aerodyn.py's read_AeroDynPolar() instead of moordyn.py.
    read_AeroDynPolar() calls readline_filterComments() 46 times, almost
    all as single `readline_filterComments(f).split()[0]` reads inside a
    `for i in range(polar['NumAlf'])` loop that is bounded by a count read
    from the file, not by a terminator search -- but each individual call
    still spins forever pre-fix if the file runs out before that count is
    satisfied.

    aerodyn_polar_truncated.dat is a minimal AirfoilInfo v1.01 polar
    (derived from the structure of
    glue-codes/fast-farm/5MW_Baseline/Airfoils/Cylinder1.dat) whose table
    declares NumAlf=3 but provides only 2 data rows, so the 3rd
    readline_filterComments() call runs off the end of the file.
    """
    status, info, message = _run_read_aerodyn_polar_with_timeout(AERODYN_TRUNCATED_POLAR_FIXTURE)

    assert status != "hung", (
        "read_AeroDynPolar() hung on a polar file truncated mid-table (regression of the "
        "readline_filterComments EOF infinite loop, shared root cause with moordyn.py)"
    )
    assert status == "error", f"expected an exception, got status={status!r} message={message!r}"
