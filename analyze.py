#!/usr/bin/env python3
"""Energy per inference from an energytrace capture of a duty-cycled program.

The program under test runs one compute burst (an inference), sleeps, and
repeats forever (sparse-mcu's `codegen --sleep-mode`: inference, LPM3 for
--sleep-ms). This script finds the bursts in one capture and integrates them.
It reimplements `analyze_trace` of luna's scripts/energy_sweep.py:

  * Power comes from the cumulative-energy column, interpolated onto a uniform
    1 ms grid and differentiated. A plain mean over rows would weight each
    sample, not each millisecond.
  * Bursts are found on a 25 ms moving average of that power, with hysteresis
    at 60% (on) and 30% (off) of the 2nd..98th percentile power band.
  * Only complete bursts count: one the capture opens or closes inside is
    dropped. The first N complete bursts are used.
  * The sleep floor P_sleep is the mean power outside the bursts, from the
    same capture, and comes off each burst:

        E_inf = E_burst - P_sleep * t_burst

Differences from energy_sweep.py, none of which changes a clean capture's
numbers by more than ~0.1%:

  * A capture that closes mid-burst is handled like one that opens mid-burst.
    The zero-padded moving average dips at the trace's end. If the burst's
    power is low there, the dip reads as a falling edge a few ms before the
    end, and energy_sweep.py counted that clipped burst as complete when the
    capture held fewer than N real ones.
  * The clipped bursts at either end are left out of the sleep-floor mean.
  * energytrace.c prints `energy * 100` in 32-bit unsigned arithmetic, so the
    nJ column wraps every 2^32 nJ (~4.3 J, ~14 min at 5 mW). Wraps are undone
    and counted.
  * Timestamp health is reported: rows per second, the largest sampling
    interval and the number of intervals longer than --gap-ms. The rig
    samples every 0.2/0.3/0.4 ms (~3920 rows/s) with a rare tail to ~1.7 ms
    in a clean capture, across which the cumulative energy stays continuous.
    So a gap (lost samples) is an interval longer than 2 ms, two grid steps.
    The energy column is cumulative, so a gap loses no energy; it only blurs
    the power trace across it.

Usage:
  analyze.py [-n N] [--gap-ms MS] [--csv OUT] LOG [LOG ...]
      one row per capture
  analyze.py --ref REF.et.log [--tol FRAC] [-n N] LOG [LOG ...]
      also compare each LOG with REF: energy per inference, burst length and
      burst period within --tol, no gaps in either, and PASS or FAIL

Exit code: 0, or 1 if any capture has too few bursts or any comparison fails.
"""

import argparse
import csv
import os
import sys

import numpy as np

GRID_S = 1e-3                 # uniform resampling step for dE/dt
SMOOTH_MS = 25                # moving average used only for burst detection
ON_FRAC, OFF_FRAC = 0.6, 0.3  # hysteresis thresholds within the power band
WRAP_NJ = 1 << 32             # energytrace.c's energy column is 32-bit

FIELDS = [
    "log", "status", "n_bursts", "n_complete", "e_inference_uj", "e_std_uj",
    "e_first_uj", "active_ms", "active_std_ms", "period_s", "period_std_ms",
    "active_power_mw", "sleep_uw", "mean_power_mw", "capture_s", "total_mj",
    "voltage_v", "rows", "rows_per_s", "dt_median_ms", "dt_max_ms", "n_gaps",
    "n_backward", "energy_wraps",
]


def load_trace(path):
    """-> (t s, cumulative energy mJ, voltage V, timestamps us, wraps)."""
    rows = []
    with open(path, encoding="utf-8", errors="replace") as f:
        for ln in f:
            if ln.startswith("#"):
                continue
            a = ln.split()
            if len(a) != 4:
                continue
            try:
                rows.append([int(x) for x in a])
            except ValueError:        # e.g. an "error ..." line of 4 words
                continue
    if not rows:
        z = np.zeros(0)
        return z, z, z, np.zeros(0, np.int64), 0
    arr = np.array(rows, dtype=np.int64)
    t_us, e_nj = arr[:, 0], arr[:, 3]
    back = np.diff(e_nj) < -(WRAP_NJ // 2)
    if back.any():
        e_nj = e_nj + np.concatenate([[0], np.cumsum(back)]) * WRAP_NJ
    return t_us / 1e6, e_nj / 1e6, arr[:, 2] / 1e3, t_us, int(back.sum())


def timestamp_health(t_us, gap_ms):
    if len(t_us) < 2:
        return {"dt_median_ms": float("nan"), "dt_max_ms": float("nan"),
                "n_gaps": 0, "n_backward": 0}
    dt = np.diff(t_us)
    return {
        "dt_median_ms": round(float(np.median(dt)) / 1e3, 4),
        "dt_max_ms": round(float(dt.max()) / 1e3, 4),
        "n_gaps": int(np.sum(dt > gap_ms * 1e3)),
        "n_backward": int(np.sum(dt <= 0)),
    }


def burst_state(smooth, on, off):
    state = np.zeros(len(smooth), bool)
    cur = False
    for i, val in enumerate(smooth):
        if cur and val < off:
            cur = False
        elif not cur and val > on:
            cur = True
        state[i] = cur
    return state


def analyze(path, n_want=10, gap_ms=2.0):
    """Per-inference energy, burst timing and timestamp health of one capture."""
    t, e, volts, t_us, wraps = load_trace(path)
    rec = {"log": path, "rows": int(len(t)), "energy_wraps": wraps}
    rec.update(timestamp_health(t_us, gap_ms))
    if len(t) < 100:
        rec.update(status="trace_short", n_bursts=0, n_complete=0)
        return rec
    rec.update(capture_s=round(t[-1] - t[0], 3),
               rows_per_s=round((len(t) - 1) / (t[-1] - t[0]), 2),
               total_mj=round(e[-1] - e[0], 4),
               mean_power_mw=round((e[-1] - e[0]) / (t[-1] - t[0]), 4),
               voltage_v=round(float(np.mean(volts)), 4))

    grid = np.arange(t[0], t[-1], GRID_S)
    energy = np.interp(grid, t, e)
    power = np.gradient(energy, GRID_S)                       # mW
    k = SMOOTH_MS
    smooth = np.convolve(power, np.ones(k) / k, mode="same")

    lo, hi = np.percentile(smooth, 2), np.percentile(smooth, 98)
    if hi - lo < 0.2:
        # No usable step between compute and sleep: either the board never
        # ran or it never slept. Averaging that would invent a number.
        rec.update(status="no_bursts", n_bursts=0, n_complete=0)
        return rec
    on, off = lo + ON_FRAC * (hi - lo), lo + OFF_FRAC * (hi - lo)
    state = burst_state(smooth, on, off)

    d = np.diff(state.astype(int))
    starts = np.flatnonzero(d == 1) + 1
    ends = np.flatnonzero(d == -1) + 1
    idle = ~state
    # A capture that opens mid-burst: the zero padding of `mode="same"` makes
    # the first samples read as sleep and fakes a rising edge a few samples
    # in, so ask the raw power instead.
    if len(ends) and len(starts) and ends[0] < starts[0]:
        idle[:ends[0]] = False
        ends = ends[1:]
    if len(starts) and float(np.mean(power[:k])) > off:
        idle[:ends[0] if len(ends) else len(idle)] = False
        starts, ends = starts[1:], ends[1:]
    # The same at the far end: a burst still open when the capture stops,
    # with or without a falling edge faked in its last samples (a faked edge
    # can only fall inside the last smoothing window).
    if len(starts) > len(ends):
        idle[starts[len(ends)]:] = False
        starts = starts[:len(ends)]
    elif (len(ends) and ends[-1] > len(smooth) - k
          and float(np.mean(power[-k:])) > off):
        idle[starts[-1]:] = False
        starts, ends = starts[:-1], ends[:-1]
    n = min(len(starts), len(ends))
    starts, ends = starts[:n], ends[:n]
    rec["n_complete"] = int(n)
    if n == 0:
        rec.update(status="no_bursts", n_bursts=0)
        return rec

    p_sleep = float(np.sum(power[idle]) / max(1, np.sum(idle)))
    used = min(n_want, n)
    st, en = starts[:used], ends[:used]
    dur_b = (en - st) * GRID_S
    e_b = energy[en] - energy[st]
    e_inf = e_b - p_sleep * dur_b                              # mJ
    periods = np.diff(grid[starts])

    rec.update(
        status="ok" if used >= n_want else "few_bursts",
        n_bursts=int(used),
        e_inference_uj=round(float(np.mean(e_inf)) * 1000, 2),
        e_std_uj=round(float(np.std(e_inf)) * 1000, 2),
        e_first_uj=round(float(e_inf[0]) * 1000, 2),
        active_ms=round(float(np.mean(dur_b)) * 1000, 2),
        active_std_ms=round(float(np.std(dur_b)) * 1000, 2),
        period_s=round(float(np.mean(periods)), 4) if n > 1 else float("nan"),
        period_std_ms=(round(float(np.std(periods)) * 1000, 2) if n > 1
                       else float("nan")),
        active_power_mw=round(float(np.mean(e_b / dur_b)), 4),
        sleep_uw=round(p_sleep * 1000, 2),
    )
    return rec


def rel(a, b):
    return (a - b) / b if b else float("nan")


def compare(ref, rec, tol):
    """-> (pass?, [(quantity, ref, this, relative delta)])."""
    rows, ok = [], True
    for key in ("e_inference_uj", "active_ms", "period_s"):
        a, b = rec.get(key, float("nan")), ref.get(key, float("nan"))
        r = rel(a, b)
        rows.append((key, b, a, r))
        ok = ok and abs(r) <= tol            # NaN compares false -> FAIL
    for r in (ref, rec):
        ok = ok and r.get("status") == "ok" and r.get("n_gaps", 1) == 0 \
            and r.get("n_backward", 1) == 0
    return ok, rows


def print_rec(r):
    name = os.path.basename(r["log"])
    if r.get("e_inference_uj") is None:
        print(f"{name}: {r['status']} ({r.get('rows', 0)} rows)")
        return
    print(f"{name}: {r['status']}  {r['e_inference_uj']:.2f} uJ/inference "
          f"(std {r['e_std_uj']:.2f}) over {r['n_bursts']} of "
          f"{r['n_complete']} complete bursts")
    print(f"    burst {r['active_ms']:.2f} ms (std {r['active_std_ms']:.2f})"
          f"  period {r['period_s']:.4f} s (std {r['period_std_ms']:.2f} ms)"
          f"  active {r['active_power_mw']:.3f} mW  sleep "
          f"{r['sleep_uw']:.2f} uW  {r['voltage_v']:.3f} V")
    print(f"    {r['rows']} rows over {r['capture_s']:.3f} s "
          f"({r['rows_per_s']:.1f}/s), sample interval "
          f"median {r['dt_median_ms']:.3f} ms, max {r['dt_max_ms']:.3f} ms, "
          f"gaps {r['n_gaps']}, backward {r['n_backward']}, "
          f"energy wraps {r['energy_wraps']}")


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("logs", nargs="+", help="energytrace capture(s)")
    ap.add_argument("-n", type=int, default=10,
                    help="complete bursts to average (default 10)")
    ap.add_argument("--gap-ms", type=float, default=2.0,
                    help="a sampling interval longer than this is a gap "
                         "(default 2.0; the rig samples every 0.2-0.4 ms)")
    ap.add_argument("--ref", help="capture to compare every LOG with")
    ap.add_argument("--tol", type=float, default=0.01,
                    help="relative tolerance of a comparison (default 0.01)")
    ap.add_argument("--csv", help="write one row per capture to this file")
    a = ap.parse_args()

    bad = False
    recs = [analyze(p, a.n, a.gap_ms) for p in a.logs]
    ref = analyze(a.ref, a.n, a.gap_ms) if a.ref else None
    if ref:
        print("ref ", end="")
        print_rec(ref)
    for r in recs:
        print_rec(r)
        bad = bad or r.get("status") != "ok"
        if ref:
            ok, rows = compare(ref, r, a.tol)
            for key, b, x, d in rows:
                print(f"    vs ref {key:15s} {b:12.4f} -> {x:12.4f}  "
                      f"{d * 100:+7.3f}%")
            print(f"    => {'PASS' if ok else 'FAIL'} (tol {a.tol * 100:g}%, "
                  f"no gaps)")
            bad = bad or not ok
    if a.csv:
        with open(a.csv, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=FIELDS, extrasaction="ignore")
            w.writeheader()
            for r in ([ref] if ref else []) + recs:
                w.writerow(r)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
