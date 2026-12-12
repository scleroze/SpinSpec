#!/usr/bin/env python3
"""Reference CLI for group-resolved AC previews from one grouped engine run.

All channels are rendered by ssp_read_window with identical parameters.
The signed interference is the total minus the sum of group curves.
No diagonalization, independent peak normalization, or DC broadening.
Requires only the Python standard library and the existing reader.
"""
import argparse
import csv
import math
import struct
import subprocess
import tempfile
from contextlib import ExitStack
from itertools import zip_longest
from pathlib import Path

HEADER = struct.Struct("<8sIIIIQQddd")
DEFAULT_READER = Path(__file__).resolve().parents[1] / "build" / "ssp_read_window.exe"


def signature(path):
    """Compare exact shared SSP header/level table, excluding pair count.

    The renderer additionally validates all level and transition records.
    """
    with path.open("rb") as f:
        header = f.read(HEADER.size)
        if len(header) != HEADER.size:
            raise ValueError(f"Truncated header: {path}")
        magic, version, size, n, reserved, levels, pairs, field, fwhm, tol = HEADER.unpack(header)
        if (magic != b"SSSPBIN\0" or version != 1 or size != 64 or reserved != 0
                or not 1 <= n <= 16 or not 1 <= levels <= (1 << n)
                or pairs > levels * (levels + 1) // 2
                or not all(map(math.isfinite, (field, fwhm, tol)))
                or fwhm < 0 or tol < 0):
            raise ValueError(f"Invalid SSP metadata: {path}")
        if path.stat().st_size != 64 + 16 * (levels + pairs):
            raise ValueError(f"Invalid SSP size: {path}")
        table = f.read(16 * levels)
        if len(table) != 16 * levels:
            raise ValueError(f"Truncated energy table: {path}")
        return n, header[:32] + header[40:] + table


def component_paths(total, count):
    total = Path(total).resolve()
    n, reference = signature(total)
    if not 1 <= count <= n:
        raise ValueError("Group count must be between 1 and the number of spins.")
    groups = [total.with_name(total.name + f".g{g}.ssp") for g in range(count)]
    actual = {
        p.name for p in total.parent.iterdir()
        if p.name.startswith(total.name + ".g") and p.name.endswith(".ssp")
    }
    if actual != {p.name for p in groups}:
        raise ValueError("Group files do not match the complete requested partition.")
    for path in groups:
        if signature(path) != (n, reference):
            raise ValueError(f"Energy levels or SSP metadata differ: {path}")
    return [total, *groups]


def points(path, stack):
    f = stack.enter_context(path.open(newline="", encoding="ascii"))
    rows = csv.reader(f)
    if next(rows, None) != ["frequency_hz", "intensity"]:
        raise ValueError(f"Invalid renderer CSV header: {path}")
    previous = -1.0
    for row in rows:
        if len(row) != 2:
            raise ValueError(f"Invalid renderer CSV row: {path}")
        x, y = map(float, row)
        if not math.isfinite(x) or not math.isfinite(y) or x <= previous or y < 0:
            raise ValueError(f"Invalid renderer CSV point: {path}")
        previous = x
        yield x, y


def combine_curves(paths, output):
    """Streaming merge; require bitwise-equal numeric frequencies."""
    output = Path(output)
    created = False
    try:
        with ExitStack() as stack:
            sources = [points(Path(p), stack) for p in paths]
            f = stack.enter_context(output.open("x", newline="", encoding="ascii"))
            created = True
            writer = csv.writer(f)
            writer.writerow(["frequency_hz", "total_intensity",
                             *(f"group_{g}" for g in range(len(paths) - 1)),
                             "interference"])
            count = 0
            for row in zip_longest(*sources):
                if any(p is None for p in row):
                    raise ValueError("Different numbers of points in component curves.")
                x = row[0][0]
                if any(p[0] != x for p in row):
                    raise ValueError("Component frequency grids differ.")
                values = [p[1] for p in row]
                interference = math.fsum([values[0], *(-v for v in values[1:])])
                if not math.isfinite(interference):
                    raise ValueError("Nonfinite interference.")
                writer.writerow([format(v, ".17g")
                                 for v in (x, *values, interference)])
                count += 1
            if count < 2:
                raise ValueError("Spectrum must have at least two points.")
        return count
    except BaseException:
        if created:
            output.unlink()
        raise


def render_group_window(total, count, output, left, right, step, fwhm,
                        reader=DEFAULT_READER, guard=100.0):
    output = Path(output).resolve()
    reader = Path(reader).resolve()
    if output.exists():
        raise FileExistsError(output)
    inputs = component_paths(total, count)
    if not reader.is_file():
        raise FileNotFoundError(reader)
    if (not all(map(math.isfinite, (left, right, step, fwhm, guard)))
            or not 0 <= left < right or not 0 < step <= fwhm/10 + fwhm*1e-13
            or fwhm <= 0 or guard <= 0):
        raise ValueError("Invalid local window or linewidth.")
    common = [format(v, ".17g") for v in (left, right, step, fwhm)]
    # Temporary intermediate files reside on the output filesystem, not C:.
    # Only this invocation's own temporary directory is removed.
    with tempfile.TemporaryDirectory(prefix="group-preview-", dir=output.parent) as folder:
        curves = []
        for channel, path in enumerate(inputs):
            target = Path(folder) / f"channel-{channel}.csv"
            subprocess.run([str(reader), str(path), "--window", *common,
                            str(target), format(guard, ".17g")], check=True)
            curves.append(target)
        nodes = combine_curves(curves, output)
    print(f"GROUP PREVIEW COMPLETED: {nodes} common points, {count} groups")
    print("AC only; area-normalized curves; signed interference retained.")
    print(f"Output: {output}")
    return nodes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("total", type=Path, help="Total SSP from a grouped engine run")
    parser.add_argument("groups", type=int, help="Complete number of observer groups")
    parser.add_argument("output", type=Path)
    parser.add_argument("left", type=float)
    parser.add_argument("right", type=float)
    parser.add_argument("step", type=float)
    parser.add_argument("fwhm", type=float)
    parser.add_argument("--reader", type=Path, default=DEFAULT_READER)
    parser.add_argument("--guard", type=float, default=100.0)
    args = parser.parse_args()
    try:
        render_group_window(args.total, args.groups, args.output,
                            args.left, args.right, args.step, args.fwhm,
                            args.reader, args.guard)
    except (OSError, ValueError, OverflowError, subprocess.CalledProcessError) as exc:
        parser.exit(1, f"Group preview failed: {exc}\n")


if __name__ == "__main__":
    main()
