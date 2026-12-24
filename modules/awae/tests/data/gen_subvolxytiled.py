#!/usr/bin/env python3
"""Generate the synthetic AMReX plotfile `subvolxytiled_0_00000` used by the partial-read unit tests.

The grid has 6 x 6 x 4 cells, split into 2 x 2 x 2 boxes of unequal size (so boxes are split in
X and Y, as in AMR-Wind sampling output, and in Z). The box indices start at (10, 20, 5), so a
reader that forgets to subtract the grid's lower corner fails. Every value encodes its position,
with (i, j, k) the 0-based cell index relative to the grid's lower corner and c the component:

    value(c, i, j, k) = 1000*c + 100*i + 10*j + k

All values are exact in single precision. Run from this directory:

    python3 gen_subvolxytiled.py
"""
import os
import struct

NAME = "subvolxytiled_0_00000"
OFFSET = (10, 20, 5)                       # AMReX index of the grid's lower corner
SPLITS = ([(0, 2), (3, 5)],                # X boxes (grid-relative, inclusive)
          [(0, 3), (4, 5)],                # Y boxes
          [(0, 1), (2, 3)])                # Z boxes
NCELL = (6, 6, 4)
DX = (10.0, 10.0, 10.0)
PROBLO = (0.0, 0.0, 0.0)
TIME = 0.0
VARS = ("velocityx", "velocityy", "velocityz")


def value(c, i, j, k):
    return 1000.0 * c + 100.0 * i + 10.0 * j + k


def amrex_box(lo, hi):
    return "((%d,%d,%d) (%d,%d,%d) (0,0,0))" % (lo + hi)


def main():
    boxes = []                             # (lo, hi) in AMReX index space, X fastest
    for zk in SPLITS[2]:
        for yj in SPLITS[1]:
            for xi in SPLITS[0]:
                lo = (xi[0] + OFFSET[0], yj[0] + OFFSET[1], zk[0] + OFFSET[2])
                hi = (xi[1] + OFFSET[0], yj[1] + OFFSET[1], zk[1] + OFFSET[2])
                boxes.append((lo, hi))

    lvl = os.path.join(NAME, "Level_0")
    os.makedirs(lvl, exist_ok=True)

    dom_lo = OFFSET
    dom_hi = tuple(OFFSET[d] + NCELL[d] - 1 for d in range(3))
    probhi = tuple(PROBLO[d] + (dom_hi[d] + 1) * DX[d] for d in range(3))

    # Plotfile Header (HyperCLaw-V1.1, single level)
    with open(os.path.join(NAME, "Header"), "w") as f:
        f.write("HyperCLaw-V1.1\n%d\n" % len(VARS))
        for v in VARS:
            f.write(v + "\n")
        f.write("3\n%r\n0\n" % TIME)
        f.write("%r %r %r \n" % PROBLO)
        f.write("%r %r %r \n" % probhi)
        f.write("\n")
        f.write(amrex_box(dom_lo, dom_hi) + " \n")
        f.write("0 \n")
        f.write("%r %r %r \n" % DX)
        f.write("0\n0\n")
        f.write("0 %d %r\n0\n" % (len(boxes), TIME))
        for lo, hi in boxes:
            for d in range(3):
                f.write("%r %r\n" % (PROBLO[d] + lo[d] * DX[d], PROBLO[d] + (hi[d] + 1) * DX[d]))
        f.write("Level_0/Cell\n")

    # One FAB per Cell_D file: ASCII FAB header, then little-endian doubles, component-major,
    # X fastest within each component
    mins, maxs = [], []
    for ib, (lo, hi) in enumerate(boxes):
        vals = []
        for c in range(3):
            for k in range(lo[2], hi[2] + 1):
                for j in range(lo[1], hi[1] + 1):
                    for i in range(lo[0], hi[0] + 1):
                        vals.append(value(c, i - OFFSET[0], j - OFFSET[1], k - OFFSET[2]))
        npts = len(vals) // 3
        mins.append([min(vals[c * npts:(c + 1) * npts]) for c in range(3)])
        maxs.append([max(vals[c * npts:(c + 1) * npts]) for c in range(3)])
        hdr = ("FAB ((8, (64 11 52 0 1 12 0 1023)),(8, (8 7 6 5 4 3 2 1)))%s 3\n" % amrex_box(lo, hi))
        with open(os.path.join(lvl, "Cell_D_%05d" % ib), "wb") as f:
            f.write(hdr.encode("ascii"))
            f.write(struct.pack("<%dd" % len(vals), *vals))

    # VisMF header (version 1, NFiles, 3 components, no ghost cells)
    with open(os.path.join(lvl, "Cell_H"), "w") as f:
        f.write("1\n1\n3\n0\n")
        f.write("(%d 0\n" % len(boxes))
        for lo, hi in boxes:
            f.write(amrex_box(lo, hi) + "\n")
        f.write(")\n%d\n" % len(boxes))
        for ib in range(len(boxes)):
            f.write("FabOnDisk: Cell_D_%05d 0\n" % ib)
        for table in (mins, maxs):
            f.write("\n%d,3\n" % len(boxes))
            for row in table:
                f.write("".join("%.17e," % v for v in row) + "\n")


if __name__ == "__main__":
    main()
