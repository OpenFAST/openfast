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
Regression test for end-of-file spin loops in io/outlist.py (read_outlist_freeForm,
read_outlist) and io/extptfm.py (read_ExtPtfm), following the same pattern as
test_moordyn_eof.py.

Root cause: each of these readers skips blank lines, or waits for a terminating
'END' line, with a raw `while <blank check>: data = f.readline()` loop. Once the
file is exhausted, f.readline() returns '' forever, and '' always satisfies the
"blank" check, so the loop never terminates: a well-formed OutList terminated by
'END' is fine, but a file that runs out before an 'END' line appears hangs.

Fix: each of these loops now calls parsing.readline_skipBlank(f), which returns
'' at true EOF (checked on the raw, pre-strip() line) instead of spinning. The
callers then check for that '' sentinel and raise, instead of looping forever.

Fortran behaviour for a missing END: NWTC_IO.f90's ReadOutputList loops
(~L5800-5807) calling ReadVar, which (via ReadCVar -> CheckIOS, ~L1355-1365)
treats a true EOF (IOS<0) as ErrID_Fatal ("Premature EOF for file ... occurred
while trying to read ..."), which is >= AbortErrLev and aborts the run. So a
missing 'END' before EOF is a *fatal error* in OpenFAST, not an accepted
end-of-list; the Python fix raises instead of accepting/looping, matching that.

Fixtures (tests/data/):

extptfm_good.dat / extptfm_se_minimal.dat: a minimal, synthetic (not trimmed
from r-test -- small enough to author directly) ExtPtfm primary file (with
HasConnections/HasUserForcing/HasConnForcing all False to avoid needing further
input files) and its 2-DOF Craig-Bampton reduction file, following the format
documented at
https://openfast.readthedocs.io/en/main/source/user/extptfm/input_files.html
and exercised by reg_tests/r-test/.../5MW_OC4Jckt_ExtPtfm/ExtPtfm.dat. Ends
with a literal 'END' OutList terminator; must read correctly both before and
after this fix (it is a control case, not specific to this bug).

extptfm_truncated_eof.dat: extptfm_good.dat truncated immediately after the
'OutList' header line, with no further lines (not even a blank line) before
true EOF. Before the fix, read_ExtPtfm() hangs forever in the "skip blank
lines before the OutList terminator" loop at io/extptfm.py (because the
`while data.split().__len__() == 0:` check at true EOF keeps calling
f.readline(), which keeps returning ''). After the fix it must raise instead.

read_outlist_freeForm()/read_outlist() are exercised directly against in-memory
file-like objects (io.StringIO) rather than fixture files on disk, since they
only need a handful of lines and no other module state.
"""

import io
import multiprocessing
import os.path as osp

from openfast_io.io.outlist import read_outlist, read_outlist_freeForm
from openfast_io.io.extptfm import read_ExtPtfm

TEST_DATA_DIR = osp.join(osp.dirname(__file__), "data")
EXTPTFM_GOOD_FIXTURE = osp.join(TEST_DATA_DIR, "extptfm_good.dat")
EXTPTFM_TRUNCATED_FIXTURE = osp.join(TEST_DATA_DIR, "extptfm_truncated_eof.dat")

# Generous but bounded: a correct read of any fixture here takes a fraction of
# a second. If this regresses to the pre-fix infinite loop, the subprocess
# below is killed at this timeout and the test fails instead of hanging CI.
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


def _read_outlist_freeform_into_queue(text, module, queue):
    fst_vt = {"outlist": {module: {}}}
    try:
        read_outlist_freeForm(fst_vt, io.StringIO(text), module)
    except Exception as exc:  # noqa: BLE001 - we want to report *any* exception back
        queue.put(("error", type(exc).__name__, str(exc)))
        return
    queue.put(("ok", fst_vt))


def _run_read_outlist_freeform_with_timeout(text, module, timeout_s=TIMEOUT_S):
    return _run_in_subprocess_with_timeout(_read_outlist_freeform_into_queue, (text, module), timeout_s)


def _read_outlist_into_queue(text, module, varname, queue):
    fst_vt = {"outlist": {module: {varname: False}}}
    try:
        read_outlist(fst_vt, io.StringIO(text), module)
    except Exception as exc:  # noqa: BLE001
        queue.put(("error", type(exc).__name__, str(exc)))
        return
    queue.put(("ok", fst_vt))


def _run_read_outlist_with_timeout(text, module, varname, timeout_s=TIMEOUT_S):
    return _run_in_subprocess_with_timeout(_read_outlist_into_queue, (text, module, varname), timeout_s)


def _read_extptfm_into_queue(ep_file, queue):
    fst_vt = {"ExtPtfm": {}, "outlist": {"ExtPtfm": {}}}
    try:
        read_ExtPtfm(fst_vt, ep_file)
    except Exception as exc:  # noqa: BLE001
        queue.put(("error", type(exc).__name__, str(exc)))
        return
    queue.put(("ok", fst_vt))


def _run_read_extptfm_with_timeout(ep_file, timeout_s=TIMEOUT_S):
    return _run_in_subprocess_with_timeout(_read_extptfm_into_queue, (ep_file,), timeout_s)


def test_read_outlist_freeform_no_end_trailing_blank_raises_instead_of_hanging():
    """
    Before the fix: a freeForm OutList (used by SeaState/SubDyn) with no 'END'
    line, ending in a blank line right before true EOF, hangs forever in the
    "skip blank lines" loop (the blank-skip check is satisfied by both a real
    blank line and by '' at EOF, so it never distinguishes the two).

    After the fix: it must finish within TIMEOUT_S seconds and raise, matching
    the Fortran reader's fatal "Premature EOF" behaviour for a missing END.
    """
    status, info, message = _run_read_outlist_freeform_with_timeout("Chan1 Chan2\n\n", "SubDyn")

    assert status != "hung", (
        "read_outlist_freeForm() hung on an OutList with no END, trailing a blank line into "
        "true EOF (regression of the OutList EOF infinite loop)"
    )
    assert status == "error", f"expected an exception, got status={status!r} info={info!r}"


def test_read_outlist_freeform_no_end_immediate_eof_raises_instead_of_hanging():
    """
    Same bug, hit via the main loop's own blank-skip re-check instead of the
    pre-loop check: a freeForm OutList with one channel line and then
    immediate true EOF (no blank line, no 'END').
    """
    status, info, message = _run_read_outlist_freeform_with_timeout("Chan1\n", "SubDyn")

    assert status != "hung", (
        "read_outlist_freeForm() hung on an OutList with no END and immediate EOF after the "
        "last channel line (regression of the OutList EOF infinite loop)"
    )
    assert status == "error", f"expected an exception, got status={status!r} info={info!r}"


def test_read_outlist_freeform_with_end_reads_correctly():
    """Control case: a well-formed freeForm OutList terminated by 'END' must
    still read correctly (no hang, no error) after the fix."""
    status, info, message = _run_read_outlist_freeform_with_timeout("Chan1\nEND\n", "SubDyn")

    assert status == "ok", f"expected a successful read, got status={status!r} message={message!r}"
    assert info["outlist"]["SubDyn"]["Chan1"] is True


def test_read_outlist_no_end_raises_instead_of_hanging():
    """
    Same bug and fix as read_outlist_freeForm, but for read_outlist() (used by
    ElastoDyn, AeroDyn, ServoDyn, HydroDyn, etc.): an OutList with no 'END'
    line hangs forever pre-fix; after the fix it must raise.
    """
    status, info, message = _run_read_outlist_with_timeout("Wind1VelX\n", "ElastoDyn", "Wind1VelX")

    assert status != "hung", (
        "read_outlist() hung on an OutList with no END (regression of the OutList EOF "
        "infinite loop)"
    )
    assert status == "error", f"expected an exception, got status={status!r} info={info!r}"


def test_read_outlist_with_end_reads_correctly():
    """Control case: a well-formed OutList terminated by 'END' must still
    read correctly (no hang, no error) after the fix."""
    status, info, message = _run_read_outlist_with_timeout("Wind1VelX\nEND\n", "ElastoDyn", "Wind1VelX")

    assert status == "ok", f"expected a successful read, got status={status!r} message={message!r}"
    assert info["outlist"]["ElastoDyn"]["Wind1VelX"] is True


def test_read_extptfm_truncated_after_outlist_header_raises_instead_of_hanging():
    """
    Before the fix: read_ExtPtfm() on an ExtPtfm primary file truncated
    immediately after the 'OutList' header line (true EOF with no further
    lines at all, not even a blank one) hangs forever in the "skip blank
    lines before the OutList terminator" loop at io/extptfm.py (the
    `while data.split().__len__() == 0:` check at true EOF keeps calling
    f.readline(), which keeps returning '').

    After the fix: it must finish within TIMEOUT_S seconds and raise.
    """
    status, info, message = _run_read_extptfm_with_timeout(EXTPTFM_TRUNCATED_FIXTURE)

    assert status != "hung", (
        "read_ExtPtfm() hung on a file truncated right after the OutList header line "
        "(regression of the ExtPtfm OutList EOF infinite loop)"
    )
    assert status == "error", f"expected an exception, got status={status!r} info={info!r}"


def test_read_extptfm_normal_file_still_reads_correctly():
    """
    Control case: an ordinary, complete ExtPtfm primary file (with a literal
    'END' OutList terminator, and HasConnections/HasUserForcing/HasConnForcing
    all False so no further input files are needed) must still read
    correctly and quickly after the fix.
    """
    status, info, message = _run_read_extptfm_with_timeout(EXTPTFM_GOOD_FIXTURE)

    assert status != "hung", (
        "read_ExtPtfm() hung on a well-formed ExtPtfm file with a literal END OutList "
        "terminator (regression check)"
    )
    assert status == "ok", f"expected a successful read, got status={status!r} message={message!r}"
    assert info["ExtPtfm"]["FlexASCII"]["nDOF"] == 2
