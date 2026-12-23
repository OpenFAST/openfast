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
Regression tests for bugs found while diagnosing the 8 read + 2 write
parity failures against the rc-5.0.1-pinned r-test corpus
(reg_tests/r-test @ fd31c2b88e4731a791d9efe14a765a2a8a6fc837).

No OpenFAST binary or r-test checkout is required: these fixtures are
trimmed/copied directly from the r-test decks that exposed each bug, and
each test calls the io/ module read/write functions directly.

1. read_HydroDyn() (io/hydrodyn.py): several HydroDyn sections read a
   variable-length list (MEMBER JOINTS, CYLINDRICAL/RECTANGULAR
   cross-section properties, ...) and then read exactly one more line,
   unconditionally, assuming it is the next section's dashed separator.
   When the preceding list's count is 0, some r-test decks (e.g.
   MHK_RM1_Floating_Tank-scaled) leave one stray blank line before that
   separator. The old code consumed the blank line instead of the
   separator, then tried to parse the real separator line ("----------------
   CYLINDRICAL MEMBER ...") as the next count field, so
   fst_vt['HydroDyn']['NPropSetsCyl'] ended up being that dashed string
   instead of an int, and `[None]*NPropSetsCyl` raised
   `TypeError: can't multiply sequence by non-int of type 'str'`.
   Fixed by skipping blank lines (parsing.readline_skipBlank) before each
   such separator read.

2. read_MoorDyn() (io/moordyn.py), WATERKIN option: 'SEASTATE' is a valid
   sentinel value (meaning "get water kinematics from the SeaState
   module", not a file name), like the already-handled '0'/'UNUSED', but
   it was not in the skip list, so the reader tried to `open('SEASTATE')`
   as if it were a WaterKin file path and raised FileNotFoundError.

3. read_MoorDyn() (io/moordyn.py), RODS section: Rod_ID was appended as a
   raw string (unlike every sibling ID field in this file, e.g.
   External_ID, which is int()-converted), so write_MoorDyn's
   '{:<7d}'.format(...) on it raised
   `ValueError: Unknown format code 'd' for object of type 'str'`.

4. read_MainInput() (io/fst.py), LinTimes field: when CalcSteady=True (or
   more generally whenever the deck's LinTimes line has fewer actual
   numeric tokens than NLinTimes), read_array(f, NLinTimes, ...) sliced
   the split line to NLinTimes tokens regardless of how many real values
   were present, so it silently absorbed words from the trailing inline
   comment (e.g. the literal field name 'LinTimes' itself) as if they were
   data. write_MainInput's `np.array(..., dtype=float)` on that polluted
   list then raised `ValueError: could not convert string to float:
   'LinTimes'`. Fixed by reading up to the (possibly shorter) line content
   via read_array's existing split_val stop-token feature
   (`split_val='LinTimes'`), then still truncating to NLinTimes so decks
   whose placeholder line legitimately has more tokens than NLinTimes
   (NLinTimes=0 decks with a single "0" placeholder, e.g. MHK_RM1_Fixed)
   keep their original, parity-preserving behavior.
"""

import os.path as osp

import numpy as np
import pytest

from openfast_io.io.hydrodyn import read_HydroDyn
from openfast_io.io.moordyn import read_MoorDyn, write_MoorDyn
from openfast_io.io.fst import read_MainInput, write_MainInput


TEST_DATA_DIR = osp.join(osp.dirname(__file__), "data")
HYDRODYN_FIXTURE = osp.join(TEST_DATA_DIR, "hydrodyn_zero_joints_blankline.dat")
MOORDYN_FIXTURE = osp.join(TEST_DATA_DIR, "moordyn_seastate_rods.dat")
FST_MAIN_FIXTURE_DIR = TEST_DATA_DIR
FST_MAIN_FIXTURE_NAME = "fst_main_lintimes_overcounted.fst"


def test_hydrodyn_zero_count_list_followed_by_blank_line():
    """
    Regression test for the stray-blank-line-before-separator bug.

    Trimmed/copied from
    glue-codes/openfast/MHK_RM1_Floating_Tank-scaled/FRM1Q_HydroDyn.dat
    (pinned r-test @ fd31c2b88e4731a791d9efe14a765a2a8a6fc837), whose
    MEMBER JOINTS section has NJoints=0 followed by one blank line before
    the "CYLINDRICAL MEMBER CROSS-SECTION PROPERTIES" separator.
    """
    fst_vt = {"HydroDyn": {}, "outlist": {"HydroDyn": {}}}
    read_HydroDyn(fst_vt, HYDRODYN_FIXTURE)

    assert fst_vt["HydroDyn"]["NJoints"] == 0
    assert fst_vt["HydroDyn"]["JointID"] == []

    # Prior to the fix, NPropSetsCyl ended up holding the dashed separator
    # line (a str) instead of the int 0, and CylPropSetID's construction
    # (`[None]*NPropSetsCyl`) raised TypeError before this line was ever
    # reached.
    assert fst_vt["HydroDyn"]["NPropSetsCyl"] == 0
    assert isinstance(fst_vt["HydroDyn"]["NPropSetsCyl"], int)
    assert fst_vt["HydroDyn"]["CylPropSetID"] == []

    # Reading continues correctly past the (also count-0, also
    # blank-line-free-this-time) RECTANGULAR section and into the simple
    # circular-member coefficients, confirming the file position wasn't
    # left skewed by the fix.
    assert fst_vt["HydroDyn"]["NPropSetsRec"] == 0
    assert isinstance(fst_vt["HydroDyn"]["CylSimplCd"], float)


def _read_moordyn(path):
    fst_vt = {"Fst": {}, "MoorDyn": {}, "outlist": {"MoorDyn": {}}, "WaterKin": {}}
    read_MoorDyn(fst_vt, path)
    return fst_vt


def test_moordyn_waterkin_seastate_sentinel_not_opened_as_file():
    """
    Regression test for the missing 'SEASTATE' WATERKIN sentinel.

    Trimmed/copied from
    glue-codes/openfast/MHK_RM1_Floating_Tank-scaled/FRM1Q_MoorDyn.dat,
    whose SOLVER OPTIONS section sets `SEASTATE WaterKin` (use SeaState's
    water kinematics, not a separate WaterKin file). Prior to the fix this
    raised FileNotFoundError trying to open a file literally named
    'SEASTATE'.
    """
    fst_vt = _read_moordyn(MOORDYN_FIXTURE)

    assert fst_vt["MoorDyn"]["WaterKin"] == "SEASTATE"
    # read_WaterKin() must not have been called: no WaterKin file exists
    # next to the fixture, and the per-field keys it would set are absent.
    assert "WaveKinMod" not in fst_vt["WaterKin"]


def test_moordyn_rod_id_is_int_and_write_roundtrips(tmp_path):
    """
    Regression test for Rod_ID being read as a str, which broke
    write_MoorDyn's '{:<7d}'.format(...) on it.

    Same fixture as above: its RODS section has 35 rods with integer IDs.
    """
    fst_vt = _read_moordyn(MOORDYN_FIXTURE)

    assert fst_vt["MoorDyn"]["Rod_ID"] == list(range(1, 36))
    assert all(isinstance(i, int) for i in fst_vt["MoorDyn"]["Rod_ID"])

    out_path = tmp_path / "moordyn_out_MoorDyn.dat"
    # Prior to the fix this raised
    # ValueError: Unknown format code 'd' for object of type 'str'
    write_MoorDyn(fst_vt, FAST_runDirectory=str(tmp_path), FAST_namingOut="moordyn_out")

    fst_vt_reread = _read_moordyn(str(out_path))
    assert fst_vt_reread["MoorDyn"]["Rod_ID"] == list(range(1, 36))


def test_fst_lintimes_overcounted_does_not_absorb_comment_text(tmp_path):
    """
    Regression test for NLinTimes being larger than the number of real
    values on the LinTimes line.

    Fixture is glue-codes/openfast/5MW_Land_ModeShapes/5MW_Land_ModeShapes.fst
    verbatim (read_MainInput only parses this top-level file; it does not
    need the submodule files it references). NLinTimes=36 but the LinTimes
    line only has two real values ("30", "60"); prior to the fix, slicing
    to 36 tokens absorbed the trailing inline comment text, including the
    literal field name "LinTimes" itself.
    """
    fst_vt = {"Fst": {}, "outlist": {}}
    read_MainInput(fst_vt, FAST_directory=FST_MAIN_FIXTURE_DIR, FAST_InputFile=FST_MAIN_FIXTURE_NAME)

    assert fst_vt["Fst"]["NLinTimes"] == 36
    assert fst_vt["Fst"]["LinTimes"] == [30.0, 60.0]
    assert all(isinstance(t, float) for t in fst_vt["Fst"]["LinTimes"])

    # Prior to the fix this raised
    # ValueError: could not convert string to float: 'LinTimes'
    out_path = write_MainInput(fst_vt, FAST_runDirectory=str(tmp_path), FAST_namingOut="fst_main_out")

    fst_vt_reread = {"Fst": {}, "outlist": {}}
    read_MainInput(fst_vt_reread, FAST_directory=str(tmp_path), FAST_InputFile=osp.basename(out_path))
    assert fst_vt_reread["Fst"]["LinTimes"] == fst_vt["Fst"]["LinTimes"]


def test_fst_lintimes_zero_count_placeholder_still_truncates_to_empty(tmp_path):
    """
    Narrower check that the fix's `[:NLinTimes]` truncation preserves the
    pre-existing (and still-correct) behavior for NLinTimes=0 decks, whose
    LinTimes line nonetheless has one placeholder token (e.g. "0"). This
    case is not itself a bug (it was never in the 10 reported failures,
    and must keep behaving exactly as before the fix).
    """
    with open(osp.join(FST_MAIN_FIXTURE_DIR, FST_MAIN_FIXTURE_NAME)) as f:
        text = f.read()
    text = text.replace("36   NLinTimes", " 0   NLinTimes").replace("30,         60    LinTimes", "0   LinTimes")
    (tmp_path / "zero.fst").write_text(text)

    fst_vt = {"Fst": {}, "outlist": {}}
    read_MainInput(fst_vt, FAST_directory=str(tmp_path), FAST_InputFile="zero.fst")

    assert fst_vt["Fst"]["NLinTimes"] == 0
    assert fst_vt["Fst"]["LinTimes"] == []
