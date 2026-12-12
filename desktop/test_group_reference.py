#!/usr/bin/env python3
"""Integration checks for Desktop observer groups, using dense NumPy references.

Run from the repository root after building spinspec.exe and
ssp_read_window.exe. The reference uses full Kronecker-product operators,
not the sector basis or observer tiles used by the engine.
"""
import argparse
import csv
import math
import os
import struct
import subprocess
import tempfile
from pathlib import Path

import numpy as np

from group_preview import HEADER, component_paths, render_group_window

ROOT = Path(__file__).resolve().parents[1]
GAMMA_H = 42.57747892
GAMMA_P = 17.24
FWHM = 0.5
STEP = 0.01


def spin_operators(n):
    single = (
        np.array([[0, 1], [1, 0]], dtype=complex) / 2,
        np.array([[0, -1j], [1j, 0]], dtype=complex) / 2,
        np.diag([0.5, -0.5]).astype(complex),
    )
    operators = []
    for i in range(n):
        axis_ops = []
        for op in single:
            full = np.array([[1]], dtype=complex)
            for j in range(n):
                full = np.kron(full, op if j == i else np.eye(2))
            axis_ops.append(full)
        operators.append(axis_ops)
    return operators


def reference(gammas, shifts, field, couplings, ids):
    n = len(gammas)
    d = 1 << n
    ops = spin_operators(n)
    h = np.zeros((d, d), dtype=complex)
    for i, (gamma, shift) in enumerate(zip(gammas, shifts)):
        h += field * 1000 * gamma * (1 - shift * 1e-6) * ops[i][2]
    for i, j, value in couplings:
        for axis in range(3):
            h += value * (ops[i][axis] @ ops[j][axis])
    e, v = np.linalg.eigh(h)
    tol = max(1e-10, 64 * np.finfo(float).eps * max(1, np.max(np.abs(e))))
    clusters = []
    for i, energy in enumerate(e):
        if not clusters or energy - e[clusters[-1][0]] > tol:
            clusters.append([])
        clusters[-1].append(i)
    energies = np.array([np.mean(e[c]) for c in clusters])
    dimensions = np.array([len(c) for c in clusters])
    masks = [None, *range(max(ids) + 1)]
    strengths = []
    for mask in masks:
        observer = sum((gammas[i] / GAMMA_H * ops[i][0]
                        for i in range(n) if mask is None or ids[i] == mask),
                       np.zeros_like(h))
        a = v.conj().T @ observer @ v
        pairs = np.zeros((len(clusters), len(clusters)))
        for i, ci in enumerate(clusters):
            for j in range(i, len(clusters)):
                block = a[np.ix_(ci, clusters[j])]
                # The two directions of an intra-level matrix element
                # count only once, including the invariant zero frequency.
                pairs[i, j] = np.sum(np.abs(block)**2) * (0.5 if i == j else 1)
        strengths.append(pairs)
        expected = d / 8 * sum((gammas[i] / GAMMA_H)**2 for i in range(n)
                               if mask is None or ids[i] == mask)
        np.testing.assert_allclose(pairs.sum(), expected, atol=1e-11, rtol=1e-11)
    return energies, dimensions, np.array(strengths)


def read_pairs(path):
    with path.open("rb") as f:
        _, _, _, _, _, levels, count, _, _, _ = HEADER.unpack(f.read(64))
        table = [struct.unpack("<dQ", f.read(16)) for _ in range(levels)]
        pairs = np.zeros((levels, levels))
        previous = (-1, -1)
        for _ in range(count):
            i, j, value = struct.unpack("<IId", f.read(16))
            if not (0 <= i <= j < levels and (i, j) > previous
                    and math.isfinite(value) and value >= 0):
                raise AssertionError(f"Invalid transition in {path}")
            pairs[i, j] = value
            previous = (i, j)
        if f.read(1):
            raise AssertionError(f"Extra bytes in {path}")
    return np.array([e for e, _ in table]), np.array([d for _, d in table]), pairs


def write_model(path, name, gammas, shifts, field, couplings):
    lines = ["# " + name, " ".join(map(str, gammas)),
             " ".join(map(str, shifts)), str(field)]
    lines.extend(f"{i} {j} {value}" for i, j, value in couplings)
    lines.extend(["", "Graph 0", "0", f"{FWHM} 0"])
    path.write_text("\n".join(lines) + "\n", encoding="ascii")


def test_case(parent, engine, reader, name, gammas, shifts, field, couplings, ids):
    folder = parent / name
    folder.mkdir()
    model = folder / "model.set"
    total = folder / "spectrum.ssp"
    count = max(ids) + 1
    write_model(model, name, gammas, shifts, field, couplings)
    env = dict(os.environ, SPINSPEC_RUN_RECORDS="3",
               OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    result = subprocess.run([str(engine), str(model), str(total), "--binary",
                             "--groups", ",".join(map(str, ids))],
                            env=env, cwd=folder, check=True, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    (folder / "engine.log").write_text(result.stdout, encoding="utf-8")
    assert result.stdout.count("Diagonalization:") == 1
    assert "Group partition sum rule (AC+DC): PASSED" in result.stdout
    assert "CALCULATION COMPLETED" in result.stdout

    energy, dim, ref = reference(gammas, shifts, field, couplings, ids)
    observed = []
    for path, expected in zip(component_paths(total, count), ref):
        e, d, pairs = read_pairs(path)
        np.testing.assert_array_equal(d, dim)
        np.testing.assert_allclose(e, energy, atol=2e-10, rtol=0)
        np.testing.assert_allclose(pairs, expected, atol=2e-10, rtol=1e-9)
        observed.append(pairs)
    observed = np.array(observed)
    inter = observed[0] - observed[1:].sum(axis=0)
    ref_inter = ref[0] - ref[1:].sum(axis=0)
    np.testing.assert_allclose(inter, ref_inter, atol=5e-10, rtol=1e-9)
    np.testing.assert_allclose(inter.sum(), 0, atol=1e-10, rtol=0)

    if name == "XA3_zero":
        # For equal P-H scalar couplings, the two nonzero frequencies
        # are J and 2J. Equivalent H spins produce the same total J
        # multiplet structure as the full dense reference.
        r = GAMMA_P / GAMMA_H
        for frequency, proton_strength in ((11, 0.5), (22, 0.625)):
            delta = energy[None, :] - energy[:, None]
            selected = np.abs(delta - frequency) < 1e-8
            expected = np.array([proton_strength * (1-r)**2,
                                 proton_strength, proton_strength*r*r])
            np.testing.assert_allclose(observed[:, selected].sum(axis=1),
                                       expected, atol=1e-10, rtol=1e-10)
            print(f"{name}: {frequency} Hz strengths:", *expected)

    # Entire positive frequency span fits comfortably in this small test.
    # Thus the direct Lorentzian check exercises gridding and FFT without
    # the additional approximation for tails outside the padded window.
    right = math.ceil(energy[-1] - energy[0]) + 5
    output = folder / "components.csv"
    nodes = render_group_window(total, count, output, 0, right, STEP, FWHM,
                                reader=reader, guard=10)
    with output.open(newline="", encoding="ascii") as f:
        rows = csv.reader(f)
        header = next(rows)
        assert header == ["frequency_hz", "total_intensity",
                          *(f"group_{g}" for g in range(count)), "interference"]
        data = np.array([list(map(float, row)) for row in rows])
    assert len(data) == nodes
    x = data[:, 0]
    assert x[0] == 0 and x[-1] == right and np.all(np.diff(x) > 0)
    h = FWHM / 2
    ac = np.triu_indices(len(energy), k=1)
    freqs = (energy[None, :] - energy[:, None])[ac]
    kernel = (h / math.pi) / ((x[:, None] - freqs[None, :])**2 + h*h)
    bounds = []
    for channel, pairs in enumerate(ref):
        strength = pairs[ac]
        exact = kernel @ strength
        bound = strength.sum() / (math.pi * h) * (STEP / FWHM)**2 + 1e-10
        bounds.append(bound)
        assert np.max(np.abs(data[:, channel+1] - exact)) <= bound
    direct_inter = kernel @ ref_inter[ac]
    assert np.max(np.abs(data[:, -1] - direct_inter)) <= sum(bounds)
    np.testing.assert_allclose(data[:, -1], data[:, 1] - data[:, 2:-1].sum(axis=1),
                               atol=1e-12, rtol=1e-12)
    print(f"{name}: SSP pairs, rule sums and rendered AC curves PASSED")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--engine", type=Path, default=ROOT/"build/spinspec.exe")
    parser.add_argument("--reader", type=Path, default=ROOT/"build/ssp_read_window.exe")
    parser.add_argument("--output-root", type=Path, default=ROOT/"build")
    args = parser.parse_args()
    engine, reader = args.engine.resolve(), args.reader.resolve()
    for exe in (engine, reader):
        if not exe.is_file():
            raise SystemExit(f"Missing executable: {exe}")
    args.output_root.mkdir(parents=True, exist_ok=True)
    parent = Path(tempfile.mkdtemp(prefix="group-reference-", dir=args.output_root.resolve()))
    print("Results:", parent, flush=True)
    test_case(parent, engine, reader, "XA3_zero",
              [GAMMA_H]*3 + [GAMMA_P], [0]*4, 0,
              [(0, 3, 11), (1, 3, 11), (2, 3, 11)], [0, 0, 0, 1])
    test_case(parent, engine, reader, "mixed_finite",
              [GAMMA_H, -4.316, GAMMA_P, GAMMA_H],
              [1.2, 0, -0.9, 4.1], 0.001,
              [(0, 1, 11), (0, 2, 7.9), (0, 3, 3.2),
               (1, 2, -2.7), (1, 3, 4.4), (2, 3, 0.89)], [0, 1, 2, 0])
    print("GROUP REFERENCE TESTS PASSED")


if __name__ == "__main__":
    main()
