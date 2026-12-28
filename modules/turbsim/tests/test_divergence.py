"""Run with python modules/turbsim/tests/test_divergence.py <turbsim executable> [unmodified executable]."""
from pathlib import Path
import runpy
import struct
import subprocess
import sys
import tempfile

import numpy as np


ROOT = Path(__file__).resolve().parents[3]
TEMPLATE = ROOT / "docs/source/user/turbsim/examples/TurbSim.inp"


def divergence(field, steps):
    """Fourth-order stencil in (time, y, z) using InflowWind's streamwise step."""
    total = np.zeros(field.shape[:3])
    for axis, step in enumerate(steps):
        f = field[..., axis]
        d = (np.roll(f, 2, axis) - 8*np.roll(f, 1, axis)
             + 8*np.roll(f, -1, axis) - np.roll(f, -2, axis)) / (12*step)
        if axis != 1:
            np.moveaxis(d, axis, 0)[[0, 1, -2, -1]] = 0
        total += d
    return total


def mirrored_reference(original, steps):
    """Literal MATLAB reflection, using a full 3-D complex FFT and real-space FD4 gradients."""
    rhs = divergence(original, steps)
    nx, _, nz = rhs.shape
    box = np.concatenate((rhs, rhs[::-1, :, :]), axis=0)
    box = np.concatenate((box, box[:, :, ::-1]), axis=2)
    denom = np.zeros_like(box)
    for axis, (n, h) in enumerate(zip(box.shape, steps)):
        theta = 2*np.pi*np.fft.fftfreq(n)
        wave = (8*np.sin(theta) - np.sin(2*theta))/(6*h)
        if n % 2 == 0:
            wave[n//2] = 0
        shape = [1, 1, 1]
        shape[axis] = n
        denom += wave.reshape(shape)**2

    pressure = np.fft.ifftn(-np.fft.fftn(box)/np.where(denom == 0, np.inf, denom)).real
    result = original.copy()
    for axis, h in enumerate(steps):
        gradient = (np.roll(pressure, 2, axis) - 8*np.roll(pressure, 1, axis)
                    + 8*np.roll(pressure, -1, axis) - np.roll(pressure, -2, axis))/(12*h)
        result[..., axis] -= gradient[:nx, :, :nz]
    return result


def matched_reference(original, steps):
    """Direct projection, using eigendecomposition on all three axes."""
    rhs = divergence(original, steps)
    operators = []
    denom = np.zeros_like(rhs)
    for axis, (n, h) in enumerate(zip(rhs.shape, steps)):
        e = np.eye(n)
        d = (np.roll(e, 2, 0) - 8*np.roll(e, 1, 0)
             + 8*np.roll(e, -1, 0) - np.roll(e, -2, 0))/(12*h)
        if axis != 1:
            d[[0, 1, -2, -1]] = 0
        eig, q = np.linalg.eigh(d @ d.T)
        eig[abs(eig) < eig.max()*1e-12] = 0
        shape = [1, 1, 1]
        shape[axis] = n
        denom += eig.reshape(shape)
        rhs = np.moveaxis(np.moveaxis(rhs, axis, -1) @ q, -1, axis)
        operators.append((q, d))
    denom[denom == 0] = np.inf
    p = rhs/denom
    for axis, (q, _) in enumerate(operators):
        p = np.moveaxis(np.moveaxis(p, axis, -1) @ q.T, -1, axis)
    result = original.copy()
    for axis, (_, d) in enumerate(operators):
        result[..., axis] -= np.moveaxis(np.moveaxis(p, axis, -1) @ d, -1, axis)
    assert np.abs(divergence(result, steps)).max() < 1e-10
    return result


def read_bts(path):
    with path.open("rb") as f:
        _, nz, ny, towers, nt = struct.unpack("<h4i", f.read(18))
        dz, dy, dt, speed, _, _ = struct.unpack("<6f", f.read(24))
        scale, offset = np.array(struct.unpack("<6f", f.read(24))).reshape(3, 2).T
        f.read(struct.unpack("<i", f.read(4))[0])  # variable version and timestamp
        values = np.fromfile(f, "<i2").reshape(nt, ny*nz + towers, 3)
    grid = values[:, :ny*nz].reshape(nt, nz, ny, 3).transpose(0, 2, 1, 3)
    # InflowWind samples t + (x0 - x)/UHub. Increasing file time means decreasing x.
    return (grid-offset)/scale, (-dt*speed, dy, dz)


def check_wnd(path, field):
    with path.open("rb") as f:
        f.seek(20)
        ti = np.array(struct.unpack("<3f", f.read(12)))
        f.seek(48)
        speed, = struct.unpack("<f", f.read(4))
        f.seek(104)
        values = np.fromfile(f, "<i2").reshape(field.shape[0], field.shape[2], field.shape[1], 3)
    # TurbSim writes Bladed left-handed v. The two formats have different quantization.
    wnd = values.transpose(0, 2, 1, 3)*ti*speed*1e-5*[1, -1, 1] + [speed, 0, 0]
    np.testing.assert_allclose(wnd, field, atol=0.002, rtol=0)


def check_summary(root, field, summary, column, angle):
    """Compare pre-encoding statistics with an independent reconstruction from the BTS grid."""
    report = root.with_suffix(".sum").read_text()
    for key in ("Runtime Options:", "Mean Wind Speed Profile:", "Hub-Height Simulated Turbulence",
                "Reynolds stresses", "Grid Point Variance Summary:", "Processing complete"):
        assert key in report, (root, key)
    assert report.startswith(("Original", "Corrected")[column] + " full field")
    comparison = summary.split("Full-field comparison before output encoding")[1]

    def row(label):
        line = next(s for s in comparison.splitlines() if s.strip().startswith(label))
        vals = np.array(line.split()[-3:], dtype=float)
        np.testing.assert_allclose(vals[2], vals[1]-vals[0], atol=2e-7, rtol=1e-6)
        return vals[column]

    def stats(label, count):
        line = next(s for s in report.splitlines() if s.strip().startswith(label))
        return np.array(line.split()[-count:], dtype=float)

    recorded = divergence_history(summary)[0 if column == 0 else -1]
    for label, value in zip(("Minimum", "Mean", "Median", "Maximum"), recorded):
        key = label + " |div|"
        np.testing.assert_allclose(row(key), value, rtol=1e-7)
        np.testing.assert_allclose(stats(key, 1), value, rtol=1e-7)
    if column:
        assert "Final mean |div|" in report
    _, ny, nz, _ = field.shape
    hub = field[:, (ny-1)//2:ny//2+1, (nz-1)//2:nz//2+1].mean(axis=(1, 2))
    mean, sigma = hub.mean(axis=0), hub.std(axis=0)
    ti = 100*sigma/abs(mean[0])
    for c, name in enumerate(("U component (X)", "V component (Y)", "W component (Z)")):
        expected = [hub[:, c].min(), mean[c], hub[:, c].max(), sigma[c], ti[c]]
        np.testing.assert_allclose(stats(name, 5), expected, atol=0.002, rtol=0)
        np.testing.assert_allclose([row(name + tag) for tag in (" mean", " sigma", " TI")],
                                   [mean[c], sigma[c], ti[c]], atol=0.002, rtol=0)
        np.testing.assert_allclose(row("Grid mean sigma " + name[0]), field[..., c].std(axis=0).mean(),
                                   atol=0.0002, rtol=0)

    ch, sh = np.cos(np.deg2rad(angle)), np.sin(np.deg2rad(angle))
    u, v, w = ((hub-mean) @ [[ch, -sh, 0], [sh, ch, 0], [0, 0, 1]]).T
    for label, product in zip(("u'w'", "u'v'", "v'w'"), (u*w, u*v, v*w)):
        np.testing.assert_allclose(stats(label, 4)[:3], [product.min(), product.mean(), product.max()],
                                   atol=0.002, rtol=0)
        np.testing.assert_allclose(row(label + " ["), product.mean(), atol=0.0005, rtol=0)


def run(exe, directory, name, options, fail=False, **settings):
    values = dict(NumGrid_Y=7, NumGrid_Z=7, TimeStep=0.2, AnalysisTime=12.8,
                  WrBLFF="True", Echo="True")
    values.update(settings)
    lines = []
    for line in TEMPLATE.read_text().splitlines():
        words = line.split()
        label = words[1] if len(words) > 1 else ""
        if label == "WrDivFreeOrig" or any(word.startswith("DivFree") for word in words[:4]):
            continue
        if label in values:
            line = str(values[label]) + " " + line.split(maxsplit=1)[1]
        lines.append(line)
        if label == "ScaleIEC":
            lines.extend(options)
    path = directory / (name + ".inp")
    path.write_text("\n".join(lines)+"\n")
    proc = subprocess.run([exe, path.name], cwd=directory, text=True, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, timeout=60)
    summary = path.with_suffix(".sum").read_text()
    if fail:
        assert "DivFree" in summary and "ABORTING" in summary, proc.stdout
        return
    assert proc.returncode == 0 and "Processing complete" in summary, proc.stdout
    assert "clockwise" not in summary.lower()
    paired = bool(options) and options[0] != "0 DivFree" and "False WrDivFreeOrig" not in options
    enabled = bool(options) and options[0] != "0 DivFree"
    assert ("Full-field comparison before output encoding" in summary) == enabled
    assert ("Absolute divergence over the regular grid" in summary) == enabled
    if enabled:
        divergence_history(summary)
    if paired:
        assert not path.with_suffix(".bts").exists() and not path.with_suffix(".wnd").exists()
        for column, suffix in enumerate(("_Original", "_Corrected")):
            root = directory / (name + suffix)
            field, steps = read_bts(root.with_suffix(".bts"))
            if values["WrBLFF"] == "True":
                check_wnd(root.with_suffix(".wnd"), field)
                text = root.with_suffix(".sum").read_text()
                # The binary writer stores increasing Y, the InflowWind default.
                assert "clockwise" not in text.lower()
                keys = ("Hub height", "UBar", "TI(u)", "TI(v)", "TI(w)", "Height Offset",
                        "BLADED LEFT-HAND RULE")
                positions = [text.index(key) for key in keys]
                assert positions == sorted(positions), (root, keys)
            else:
                assert not root.with_suffix(".wnd").exists()
            if values.get("WrHAWCFF") != "True":
                check_summary(root, field, summary, column, values.get("HFlowAng", 0))
    else:
        assert not list(directory.glob(name + "_Original.*"))
        assert not list(directory.glob(name + "_Corrected.*"))
        field, steps = read_bts(path.with_suffix(".bts"))
        check_wnd(path.with_suffix(".wnd"), field)
    return field, steps, summary


def check_input_round_trip(directory):
    """Check optional fields and alignment of the next section in openfast_io."""
    util = runpy.run_path(str(ROOT / "openfast_io/openfast_io/turbsim_util.py"))
    for name, options, grid in [
            ("legacy", (None, None, None, None, None), ("7", "7")),
            ("mode1", ("1", None, None, None, None), ("7", "7")),
            ("pair", ("4", None, None, None, "True"), ("7", "7")),
            ("single", ("4", None, None, None, "False"), ("7", "7")),
            ("custom4", ("4", ["0", "0.2", "0.5"], "3", "1e-8", None), ("6", "8"))]:
        source = directory / (name + ".inp")
        rewritten = directory / (name + "_rewritten.inp")
        reader = util["TurbsimReader"]()
        reader.read_input_file(source)
        util["TurbsimWriter"](reader).execute(rewritten)
        for path in (source, rewritten):
            reader.read_input_file(path)
            assert (reader.DivFree, reader.DivFreeMax,
                    reader.DivFreeMaxIter, reader.DivFreeTol, reader.WrDivFreeOrig) == options, path
            assert (reader.NumGrid_Y, reader.NumGrid_Z) == grid, path


def residuals(summary):
    rows = [s.split() for s in summary.splitlines() if "DivFreeStep" in s]
    assert [int(r[1]) for r in rows] == list(range(len(rows)))
    return np.array([float(r[-1]) for r in rows])


def divergence_history(summary):
    """Check the new table against the original mean-only trace, including update zero."""
    trace = residuals(summary)
    lines = summary.split("Absolute divergence over the regular grid")[1].splitlines()
    assert lines[1].split() == ["Update", "Minimum", "Mean", "Median", "Maximum"]
    table = np.array([line.split() for line in lines[2:2+len(trace)]], dtype=float)
    np.testing.assert_array_equal(table[:, 0], np.arange(len(trace)))
    np.testing.assert_allclose(table[:, 2], trace, rtol=1e-7)
    assert np.all(np.isfinite(table)) and np.all(table[:, 1] >= 0)
    assert np.all(table[:, 1:2] <= table[:, 2:4]) and np.all(table[:, 2:4] <= table[:, 4:5])
    return table[:, 1:]


def check_projection(original, field, steps, summary, limits, mode):
    # Reconstruct each update independently from a quantized copy of the input.
    project = mirrored_reference if mode in (1, 2) else matched_reference
    assert ("mirrored x and z, periodic y" in summary) == (mode in (1, 2))
    trace = residuals(summary)
    history = divergence_history(summary)
    expected = original.copy()
    for i, recorded in enumerate(trace):
        if i:
            expected += 0.9*(project(expected, steps)-expected)
            if limits is not None:
                delta = expected-original
                expected = original + delta*np.minimum(1, limits/(abs(delta)+1e-6))
        values = np.abs(divergence(expected, steps))
        assert abs(recorded-values.mean()) < 1e-4
        # Each derivative also includes the effects of BTS quantization.
        np.testing.assert_allclose(history[i], [values.min(), values.mean(), np.median(values), values.max()],
                                   rtol=0, atol=2e-4)
    np.testing.assert_allclose(field, expected, atol=0.002, rtol=0)
    if limits is not None:
        assert np.all(np.max(abs(field-original), axis=(0, 1, 2)) <= limits + 0.0005)
    before = np.mean(abs(divergence(original, steps)))
    after = np.mean(abs(divergence(field, steps)))
    assert after < before
    for label, measured in [("Initial", before), ("Final", after)]:
        line = next(s for s in summary.splitlines() if label+" mean |div|" in s)
        assert abs(float(line.split("=")[1])-measured) < 1e-4
    print(f"{len(trace)-1} updates, mean |div| {trace[0]:.6g} -> {trace[-1]:.6g}, BTS {after:.6g} 1/s")
    return trace


def check_output_pairs(exe, directory):
    """Compare both saved fields with separate runs of the same realization."""
    run(exe, directory, "btsonly", ["1 DivFree"], WrBLFF="False")
    settings = dict(WrFMTFF="True", WrHAWCFF="True", WrADTWR="True", HFlowAng=8, ScaleIEC=1)
    run(exe, directory, "plain", ["0 DivFree", "True WrDivFreeOrig"], **settings)
    run(exe, directory, "single", ["4 DivFree", "False WrDivFreeOrig"], **settings)
    run(exe, directory, "pair", ["4 DivFree", "True WrDivFreeOrig"], **settings)
    for paired, separate in (("pair_Original", "plain"), ("pair_Corrected", "single")):
        # BTS and formatted files contain variable timestamps.
        saved, h = read_bts(directory / (paired + ".bts"))
        expected, steps = read_bts(directory / (separate + ".bts"))
        np.testing.assert_array_equal(saved, expected)
        assert h == steps
        for ext in (".wnd", ".twr", "-u.bin", "-v.bin", "-w.bin"):
            data = (directory / (paired + ext)).read_bytes()
            assert data and data == (directory / (separate + ext)).read_bytes()
        hawc = (directory / (paired + ".hawc")).read_text()
        for component in "uvw":
            assert f"{paired}-{component}.bin" in hawc
            suffix = "." + component
            rows = (directory / (paired + suffix)).read_text().splitlines()[3:]
            assert rows and rows == (directory / (separate + suffix)).read_text().splitlines()[3:]


def check_cases(exe, directory, baseline=None):
    original, steps, _ = run(exe, directory, "legacy", [])
    disabled, _, _ = run(exe, directory, "off", ["0 DivFree"])
    np.testing.assert_array_equal(disabled, original)
    assert (directory/"off.wnd").read_bytes() == (directory/"legacy.wnd").read_bytes()
    if baseline:
        old, _, _ = run(baseline, directory, "old", [])
        np.testing.assert_array_equal(old, original)
        assert (directory/"old.wnd").read_bytes() == (directory/"legacy.wnd").read_bytes()

    # Also exercise an even, rectangular grid with a shorter output interval.
    settings = dict(NumGrid_Y=6, NumGrid_Z=8, UsableTime=4.0, HFlowAng=8)
    angled, h, _ = run(exe, directory, "angled", [], **settings)
    for mode in (1, 2, 3, 4):
        limited = mode in (2, 4)
        options = [f"{mode} DivFree"]
        field, _, summary = run(exe, directory, f"mode{mode}", options)
        saved, _ = read_bts(directory / f"mode{mode}_Original.bts")
        np.testing.assert_array_equal(saved, original)
        assert (directory / f"mode{mode}_Original.wnd").read_bytes() == (directory / "legacy.wnd").read_bytes()
        print(f"Mode {mode}", end=" ")
        trace = check_projection(original, field, steps, summary, np.full(3, 0.35) if limited else None, mode)
        if mode == 3:
            assert 1 < len(trace) < 26 and trace[-1] <= 1e-6 < trace[-2]
            assert "Divergence tolerance reached" in summary
            np.testing.assert_allclose(trace[:5], trace[0]*0.1**np.arange(5), atol=2e-7)
        else:
            # The physical edge stencil after cropping and the component
            # limits can each prevent convergence on this realization.
            assert len(trace) == 26 and trace[-1] > 1e-6 and "Iteration limit reached" in summary
            if mode == 1:
                assert trace[-1] < 0.01*trace[0]

        if mode in (1, 2):
            # Check all edge velocities after just one reflected solve.
            # A reachable target must still terminate the unconstrained run early.
            stop = "1 DivFreeMaxIter" if limited else "0.1 DivFreeTol"
            first, _, summary = run(exe, directory, f"first{mode}", [*options, stop])
            trace = check_projection(original, first, steps, summary, np.full(3, 0.35) if limited else None, mode)
            assert len(trace) == 2
            if not limited:
                assert trace[1] <= 0.1 < trace[0] and "Divergence tolerance reached" in summary

        options.append("0 0.2 0.5 DivFreeMax")
        options.extend(["3 DivFreeMaxIter", "1e-8 DivFreeTol"] if limited else ["0 DivFreeTol"])
        custom, _, summary = run(exe, directory, f"custom{mode}", options, **settings)
        trace = check_projection(angled, custom, h, summary,
                                 np.array([0, 0.2, 0.5]) if limited else None, mode)
        assert len(trace) == (4 if limited else 26)
        if not limited:
            assert "Fixed iteration count" in summary

    check_output_pairs(exe, directory)
    check_input_round_trip(directory)
    for mode in (1, 3):
        _, _, summary = run(exe, directory, f"constant{mode}", [f"{mode} DivFree"], TurbModel='"NONE"')
        np.testing.assert_array_equal(divergence_history(summary), np.zeros((1, 4)))
        small, h, summary = run(exe, directory, f"minimum{mode}", [f"{mode} DivFree", "1e-3 DivFreeTol"],
                                NumGrid_Y=5, NumGrid_Z=5, AnalysisTime=3.2)
        source, _ = read_bts(directory / f"minimum{mode}_Original.bts")
        trace = check_projection(source, small, h, summary, None, mode)
        if mode == 1:
            assert len(trace) == 26 and trace[-1] > 1e-3 and "Iteration limit reached" in summary
        else:
            assert len(trace) >= 2 and trace[-1] <= 1e-3 < trace[-2]
        _, _, summary = run(exe, directory, f"tight{mode}", [f"{mode} DivFree", "1.0E-12 DivFreeTol"])
        trace = residuals(summary)
        if trace[-1] <= 1e-12:
            assert trace[-2] > 1e-12 and "Divergence tolerance reached" in summary
        else:
            # Single-precision velocity storage can prevent such a small residual.
            assert len(trace) == 26 and "Iteration limit reached" in summary
        print(f"Mode {mode} at 1e-12, {len(trace)-1} updates, final {trace[-1]:.6g} 1/s")

    # Pin all components so the target cannot be reached. Both solvers must stop.
    for mode in (2, 4):
        fixed, _, summary = run(exe, directory, f"ceiling{mode}", [
            f"{mode} DivFree", "0 0 0 DivFreeMax", "30 DivFreeMaxIter", "1e-12 DivFreeTol"])
        trace = residuals(summary)
        assert len(trace) == 31 and trace[-1] == trace[0] > 1e-12
        assert "Iteration limit reached above tolerance" in summary
        np.testing.assert_array_equal(fixed, original)

    invalid = [[f"{m} DivFree"] for m in (-1, 5, 6, 7)]
    invalid += [["1 DivFree", value] for value in [
        "0 DivFree", "1 DivFreeUnknown", "0.1 -0.2 0.3 DivFreeMax", "0.1 0.2 DivFreeMax",
        "0 DivFreeMaxIter", "31 DivFreeMaxIter", "1.5 DivFreeMaxIter",
        "NaN DivFreeTol", "-1 DivFreeTol", "1e-13 DivFreeTol", "maybe WrDivFreeOrig"]]
    invalid += [["1 DivFree", value, value] for value in ["2 DivFreeMaxIter", "0 DivFreeTol", "True WrDivFreeOrig"]]
    invalid.append(["1e-6 DivFreeTol"])
    for i, options in enumerate(invalid):
        run(exe, directory, f"invalid{i}", options, fail=True)
    run(exe, directory, "small", ["1 DivFree"], fail=True, NumGrid_Z=4)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        check_cases(Path(sys.argv[1]).resolve(), Path(tmp), Path(sys.argv[2]).resolve() if len(sys.argv) > 2 else None)
    print("TurbSim divergence tests passed.")
