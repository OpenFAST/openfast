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
Round-trip test for MoorDyn WaterKin read/write.

Covers two bugs in read_WaterKin / write_WaterKin, neither of which is
caught by r-test parity since no r-test MoorDyn deck exercises WaterKin:

1. Key-case mismatch (CurrentMod=2 branch): the reader stored the "Z
   current input type" field as 'current_Z_type' while the writer looked
   it up as 'current_Z_Type'. This made a read -> write -> read round
   trip either raise a KeyError (write side) or silently drop the value.

2. Missing newline (CurrentMod=1 branch): write_WaterKin wrote each
   (z-depth, x-current, y-current) data row with no trailing '\\n', so all
   rows -- and the final '---- need this line ----' separator -- ran
   together on one physical line of the written file, corrupting it and
   breaking the subsequent read.

No OpenFAST binary or r-test checkout is required: this calls the io/
module functions directly against minimal fixtures under tests/data/.
"""

import os.path as osp

import pytest

from openfast_io.io.moordyn import read_WaterKin, write_WaterKin


TEST_DATA_DIR = osp.join(osp.dirname(__file__), "data")
WATERKIN_FIXTURE = osp.join(TEST_DATA_DIR, "WaterKin.dat")
WATERKIN_CURRENTMOD1_FIXTURE = osp.join(TEST_DATA_DIR, "WaterKin_CurrentMod1.dat")


def _read_waterkin(path):
    fst_vt = {"WaterKin": {}}
    read_WaterKin(fst_vt, path)
    return fst_vt


def test_waterkin_roundtrip(tmp_path):
    """read -> write -> read must produce an identical WaterKin dict."""

    fst_vt_1 = _read_waterkin(WATERKIN_FIXTURE)

    # CurrentMod=2 branch - this is the field that had the key-case bug.
    assert fst_vt_1["WaterKin"]["CurrentMod"] == 2
    assert "current_Z_Type" in fst_vt_1["WaterKin"]
    assert fst_vt_1["WaterKin"]["current_Z_Type"] == 2

    out_path = tmp_path / "WaterKin_roundtrip.dat"
    write_WaterKin(fst_vt_1, str(out_path))

    fst_vt_2 = _read_waterkin(str(out_path))

    assert fst_vt_1 == fst_vt_2


def test_waterkin_current_z_type_key_matches_between_reader_and_writer(tmp_path):
    """
    Narrower regression check: writing must not KeyError on the field the
    reader populates, and the value must survive unmodified.
    """

    fst_vt = _read_waterkin(WATERKIN_FIXTURE)

    out_path = tmp_path / "WaterKin_out.dat"
    # Prior to the fix this raised KeyError('current_Z_Type') because the
    # reader only ever set fst_vt['WaterKin']['current_Z_type'].
    write_WaterKin(fst_vt, str(out_path))

    fst_vt_reread = _read_waterkin(str(out_path))
    assert fst_vt_reread["WaterKin"]["current_Z_Type"] == fst_vt["WaterKin"]["current_Z_Type"]


def test_waterkin_currentmod1_roundtrip(tmp_path):
    """
    Regression test for the CurrentMod=1 table-row missing newline:
    write_WaterKin wrote each (z-depth, x-current, y-current) data row with
    no trailing '\\n', so every row (and the final '---- need this line
    ----' separator) ran together on one physical line of the written file.
    read_WaterKin then could not parse the table back out correctly.

    Uses a 4-row table derived from the real r-test CurrentMod=1 deck at
    reg_tests/r-test/modules/moordyn/md_VIV/WaterKin.dat.
    """

    fst_vt_1 = _read_waterkin(WATERKIN_CURRENTMOD1_FIXTURE)

    assert fst_vt_1["WaterKin"]["CurrentMod"] == 1
    assert fst_vt_1["WaterKin"]["z-depth"] == [-11.0, -7.5, -3.0, 0.0]
    assert fst_vt_1["WaterKin"]["x-current"] == [0.2, 0.25, 0.3, 0.35]
    assert fst_vt_1["WaterKin"]["y-current"] == [0.0, 0.01, 0.02, 0.03]

    out_path = tmp_path / "WaterKin_CurrentMod1_roundtrip.dat"
    write_WaterKin(fst_vt_1, str(out_path))

    # Each data row must land on its own line in the written file (the bug
    # merged them all, plus the trailing separator line, onto one line).
    written_lines = out_path.read_text().splitlines()
    assert len(written_lines) >= len(fst_vt_1["WaterKin"]["z-depth"]) + 2

    fst_vt_2 = _read_waterkin(str(out_path))

    assert fst_vt_1 == fst_vt_2
