"""Build the ``v3`` offline catalogue from the Seestar photometric-system catalogue tree.

The paper *The Seestar photometric system* synthesises AB magnitudes in the twelve Seestar
bands (R/G/B and LP-filter G for the S50, S30 Pro and S50 Pro) for every row of the ``v2`` dataset --
all 148.7 M GSPC sources with V < 17.5 -- from Gaia DR3 *continuous* XP spectra
(GaiaXPy ``calibrate`` on a 1 nm grid, integrated through the paper's passbands). Its
output is a Hive tree in :mod:`gaiadb`'s own partitioning, but with the raw build's
*several* parts per HEALPix-5 cell (one per Gaia bulk file that contributed) and no
manifest::

    <src>/hpx5=0000/part-000000-003111.parquet
    <src>/hpx5=0000/part-003112-004532.parquet
    ...

This tool folds that tree into a ``gaiadb`` dataset: one ``part.parquet`` per cell, rows
sorted by ``source_id``, written through :func:`gaiadb.write_part` so the on-disk schema,
encoding and manifest are exactly what :func:`gaiadb.cone` and :func:`gaiadb.download`
expect. The paper's tree already carries every ``v2`` column that was ever populated
(``tools/HOSTING.md`` lists them), so nothing is joined from ``v2``; the ``v2`` tree is
only used, when given, to cross-check row counts and ``v_jkc_mag`` per cell.

Resumable: a cell whose output part exists is skipped, so a killed run is restarted with
the same command. Two workers by default -- the job is I/O and the workstation rule is
two long-running workers at most.

Usage::

    uv run python tools/build_gaia_v3.py --src D:/tmp/seestar_catalogue_v3/catalogue_v3 \\
        --out D:/tmp/gaia-seestar-dr3-v3 --v2 D:/tmp/gaia_s50 --workers 2
    uv run python tools/build_gaia_v3.py --out D:/tmp/gaia-seestar-dr3-v3 --finalise
"""

import argparse
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

from seestar_photometry import gaiadb


def cell_table(src, pixel):
    """Every part of one HEALPix-5 cell of the paper's tree as an astropy Table.

    Returns ``None`` when the cell has no part at all (the paper's build writes a cell
    only when a bulk file contributed rows to it, and a cell with no V < 17.5 star --
    there are none over the full sky, but a partial copy has many -- has no directory).
    """
    cell = Path(src) / f"hpx{gaiadb.HPX_LEVEL}={int(pixel):04d}"
    paths = sorted(cell.glob("part-*.parquet"))
    if not paths:
        return None
    table = gaiadb._to_table(gaiadb._read_parts(paths))
    order = np.argsort(np.asarray(table["source_id"], dtype=np.int64), kind="stable")
    return table[order]


def build_cell(src, out, pixel):
    """Write one cell. Returns ``(pixel, rows)``; ``rows`` is -1 for a cell with no source."""
    table = cell_table(src, pixel)
    if table is None:
        return int(pixel), -1
    gaiadb.write_part(table, out, pixel=int(pixel))
    return int(pixel), len(table)


def check_cell(src, v2, pixel):
    """Row count and ``v_jkc_mag`` agreement of one cell against the ``v2`` dataset."""
    import pyarrow.parquet as pq

    table = cell_table(src, pixel)
    old = pq.read_table(gaiadb.part_path(pixel, v2), columns=["source_id", "v_jkc_mag"])
    old_ids = np.asarray(old.column("source_id"), dtype=np.int64)
    if table is None:
        return int(pixel), len(old_ids) == 0, 0, 0.0
    new_ids = np.asarray(table["source_id"], dtype=np.int64)
    same_ids = np.array_equal(np.sort(old_ids), new_ids)
    order = np.argsort(old_ids, kind="stable")
    old_v = np.asarray(old.column("v_jkc_mag"), dtype=np.float32)[order]
    dv = float(np.nanmax(np.abs(np.asarray(table["v_jkc_mag"], dtype=np.float32) - old_v))) \
        if same_ids else np.inf
    return int(pixel), same_ids, len(new_ids), dv


def _parse_parts(text):
    lo, _, hi = text.partition("-")
    return range(int(lo), int(hi or lo) + 1)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--src", help="the paper's catalogue tree (hpx5=NNNN/part-*.parquet)")
    ap.add_argument("--out", help="dataset directory to write (not needed for --check)")
    ap.add_argument("--v2", help="a v2 dataset to cross-check row counts and v_jkc_mag against")
    ap.add_argument("--parts", default=f"0-{gaiadb.N_PARTS - 1}",
                    help="HEALPix-5 range to process, e.g. 0-499 (default: all)")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--check", action="store_true",
                    help="only compare --src with --v2 on the chosen parts; write nothing")
    ap.add_argument("--finalise", action="store_true",
                    help="index the parts on disk and write MANIFEST.json (after a full build)")
    args = ap.parse_args(argv)
    if not args.check and not args.out:
        ap.error("--out is required to build or finalise")
    out = Path(args.out) if args.out else None
    pixels = list(_parse_parts(args.parts))

    if args.check:
        if not (args.src and args.v2):
            ap.error("--check needs --src and --v2")
        t0 = time.perf_counter()
        bad, n_rows, worst = [], 0, 0.0
        with ProcessPoolExecutor(args.workers) as pool:
            for pixel, same, rows, dv in pool.map(check_cell, [args.src] * len(pixels),
                                                  [args.v2] * len(pixels), pixels, chunksize=16):
                n_rows += rows
                worst = max(worst, dv)
                if not same or dv > 1e-6:
                    bad.append(pixel)
        print(f"[v3] checked {len(pixels)} cells, {n_rows} rows, max |dV| {worst:.2e} mag, "
              f"{len(bad)} disagree ({time.perf_counter() - t0:.0f} s)")
        if bad:
            print("[v3] cells that disagree with v2:", bad[:50])
        return 1 if bad else 0

    if args.finalise:
        meta = gaiadb.finalise_manifest(out)
        print(f"[v3] {meta['dataset']}: {len(meta['parts'])} parts, {meta['rows']} rows, "
              f"columns present: {len(meta['columns_present'])} of {len(meta['columns'])}")
        missing = [c for c in gaiadb.COLUMNS if c not in meta["columns_present"]]
        print(f"[v3] masked everywhere: {missing}")
        return 0

    if not args.src:
        ap.error("--src is required to build")
    out.mkdir(parents=True, exist_ok=True)
    todo = [p for p in pixels if not gaiadb.part_path(p, out).exists()]
    print(f"[v3] {len(todo)} of {len(pixels)} cells to write -> {out}", flush=True)
    t0 = time.perf_counter()
    done = rows = empty = 0
    with ProcessPoolExecutor(args.workers) as pool:
        futures = [pool.submit(build_cell, args.src, str(out), p) for p in todo]
        for future in as_completed(futures):
            pixel, n = future.result()
            done += 1
            if n < 0:
                empty += 1
            else:
                rows += n
            if done % 200 == 0 or done == len(todo):
                rate = done / (time.perf_counter() - t0)
                left = (len(todo) - done) / max(rate, 1e-9) / 60
                print(f"[v3] {done}/{len(todo)} cells, {rows} rows, {empty} empty, "
                      f"{rate:.1f} cells/s, ~{left:.0f} min left", flush=True)
    print("[v3] build done; run with --finalise to write the manifest")
    return 0


if __name__ == "__main__":
    sys.exit(main())
