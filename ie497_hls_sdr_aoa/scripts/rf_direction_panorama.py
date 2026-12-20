#!/usr/bin/env python3
"""
rf_direction_panorama.py -- a single 2-D map of the whole captured FM band from ONE
dual-channel capture: x = frequency, y = RELATIVE arrival bearing off broadside (from the
inter-channel phase), colour = power. Every strong station lands at its own frequency AND
its own direction, so distinct towers separate into distinct (frequency, bearing) blobs.

WHY THIS IS A TWO-ANTENNA RESULT
--------------------------------
A single antenna gives only the 1-D spectrum -- the x-axis. The second coherent channel adds
the ENTIRE direction axis for free, from one capture, with no sweep and no rotation. The
per-bin inter-channel phase is a RAW observable: it does NOT depend on knowing the exact
sample rate, so the direction structure survives the project's biggest unknown -- re-running
at a different fs only relabels the frequency axis, the bearings are identical (see --fs2).

PHYSICS / CONVENTION (identical to the rest of the toolkit)
-----------------------------------------------------------
    dphi(f) = arg( <X1(f) . conj(X0(f))> )            averaged over windows (cancels FM audio)
    theta(f) = asin( clip( dphi . c / (2*pi*f*d), -1, 1 ) )    angle off broadside; |x|>1 -> NaN
rx0 = even complex sample, rx1 = odd (the capture's native interleave). d = antenna spacing.

HONESTY (the axes say so too)
-----------------------------
* ONE capture: the windows are correlated observations of one fixed geometry, NOT independent
  replicates. Split-half agreement is within-capture REPEATABILITY, not accuracy.
* Bearings are RELATIVE to an unknown array broadside -> UNCALIBRATED (no compass meaning
  until receiver GPS + baseline azimuth are recorded). See the one-parameter calibration hook
  in the README: one global rotation aligns the whole band to FCC tower bearings at once.
* Absolute frequencies / station IDs are PROVISIONAL: fs is pinned to ~12.53 MHz from the
  19 kHz stereo pilot (documented 5 MHz is REFUTED) but not independently certified.
* The array is under-spaced (d/lambda ~ 0.25-0.30): no aliasing, but sin(theta) is compressed
  and phase noise maps to larger angle error near endfire.

Read-only. Streams the capture in bounded chunks (never loads the 10 GB file whole).
Depends only on numpy (+ matplotlib for the plot) -- no scipy, no project imports.
"""
import argparse
import csv
import math
import os
import sys

import numpy as np

C = 299_792_458.0
FM_LO_HZ, FM_HI_HZ = 87.9e6, 108.1e6
BYTES_PER_COMPLEX = 8          # complex64
BYTES_PER_FRAME = 2 * BYTES_PER_COMPLEX   # one rx0 + one rx1


def chunk_positions(samples_per_ch, win_per_chunk, nfft, n_chunks):
    """Start sample (per channel) of each evenly-spaced chunk across the whole file."""
    span = win_per_chunk * nfft
    if n_chunks <= 1 or samples_per_ch <= span:
        return [0]
    last = samples_per_ch - span
    return [int(round(p)) for p in np.linspace(0, last, n_chunks)]


def accumulate(iq_path, nfft, nwin, n_chunks, win):
    """Stream the capture and accumulate the averaged cross-spectrum + per-channel powers.
    Reads at most win_per_chunk*nfft samples/channel at a time -> bounded memory."""
    size = os.path.getsize(iq_path)
    samples_per_ch = size // BYTES_PER_FRAME
    n_chunks = max(1, n_chunks)
    win_per_chunk = max(1, nwin // n_chunks)
    positions = chunk_positions(samples_per_ch, win_per_chunk, nfft, n_chunks)

    Cs = np.zeros(nfft, np.complex128)
    P0 = np.zeros(nfft)
    P1 = np.zeros(nfft)
    # split-half accumulators (first vs second half of the windows actually used)
    CsA = np.zeros(nfft, np.complex128)
    CsB = np.zeros(nfft, np.complex128)
    nA = nB = used = 0
    half = (len(positions) * win_per_chunk) // 2

    with open(iq_path, "rb") as f:
        for s0 in positions:
            f.seek(int(s0) * BYTES_PER_FRAME)
            raw = np.fromfile(f, dtype=np.complex64, count=win_per_chunk * nfft * 2)
            m = raw.size // (2 * nfft)
            if m < 1:
                continue
            raw = raw[: m * 2 * nfft].reshape(m, 2 * nfft)
            X0 = np.fft.fftshift(np.fft.fft(raw[:, 0::2] * win, axis=1), axes=1)
            X1 = np.fft.fftshift(np.fft.fft(raw[:, 1::2] * win, axis=1), axes=1)
            cs = (X1 * np.conj(X0)).sum(axis=0)
            Cs += cs
            P0 += (np.abs(X0) ** 2).sum(axis=0)
            P1 += (np.abs(X1) ** 2).sum(axis=0)
            # attribute this chunk's windows to split-half by running window count
            if used < half:
                CsA += cs
                nA += m
            else:
                CsB += cs
                nB += m
            used += m
    if used == 0:
        sys.exit(f"error: no usable windows read from {iq_path}")
    Cs /= used
    P0 /= used
    P1 /= used
    CsA = CsA / nA if nA else None
    CsB = CsB / nB if nB else None
    return Cs, P0, P1, CsA, CsB, used, samples_per_ch


def bearing_deg(Cs, f_abs, d):
    x = np.angle(Cs) * (C / f_abs) / (2 * math.pi * d)
    out = np.full_like(x, np.nan)
    ok = np.abs(x) <= 1.0
    out[ok] = np.degrees(np.arcsin(x[ok]))
    return out


def load_labels(csv_path):
    """ERP/FCC metadata -> {snapped_freq_0.1MHz: (callsign, fcc_bearing_deg)}."""
    labels = {}
    if not csv_path or not os.path.exists(csv_path):
        return labels
    with open(csv_path) as fh:
        for row in csv.DictReader(fh):
            try:
                key = round(float(row["freq_mhz"]), 1)
            except (KeyError, ValueError):
                continue
            call = row.get("callsign", "") or ""
            try:
                fcc_b = float(row.get("bearing_from_ref_deg", ""))
            except (TypeError, ValueError):
                fcc_b = float("nan")
            labels[key] = (call, fcc_b)
    return labels


def find_cores(f_abs, power, msc, pdb, floor, fs, nfft, min_db, min_msc, guard_hz, max_n):
    guard = max(1, int(round(guard_hz / (fs / nfft))))
    order = np.argsort(power)[::-1]
    cores = []
    for k in order:
        fo = f_abs[k]
        if fo < FM_LO_HZ or fo > FM_HI_HZ:
            continue
        if pdb[k] < floor + min_db:
            break
        if msc[k] < min_msc:
            continue
        if all(abs(k - j) > guard for j in cores):
            cores.append(int(k))
        if len(cores) >= max_n:
            break
    return sorted(cores, key=lambda k: f_abs[k])


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--iq", required=True, help="interleaved complex64 capture (rx0 even, rx1 odd)")
    ap.add_argument("--fs", type=float, default=12.53e6, help="sample rate Hz (PROVISIONAL ~12.53 MHz)")
    ap.add_argument("--center", type=float, default=95.5e6, help="RF center Hz (PROVISIONAL)")
    ap.add_argument("--spacing", type=float, default=0.8318, help="antenna baseline metres (REPORTED)")
    ap.add_argument("--nfft", type=int, default=8192)
    ap.add_argument("--nwin", type=int, default=4000, help="total FFT windows to average")
    ap.add_argument("--chunks", type=int, default=1,
                    help="spread the windows over N chunks across the WHOLE file (use the 10 GB)")
    ap.add_argument("--min-db", type=float, default=10.0, help="carrier core must be this far over floor")
    ap.add_argument("--min-msc", type=float, default=0.5, help="min magnitude-squared coherence for a core")
    ap.add_argument("--max-carriers", type=int, default=100, help="maximum carrier cores to report/label")
    ap.add_argument("--labels", default=None, help="FCC/ERP metadata CSV for provisional callsign labels")
    ap.add_argument("--csv-out", default=None, help="write the per-carrier table here")
    ap.add_argument("--out", required=True, help="output PNG")
    ap.add_argument("--fs2", type=float, default=None,
                    help="also print bearings relabelled at this 2nd fs (robustness demo)")
    args = ap.parse_args()

    N, fs, fc, d = args.nfft, args.fs, args.center, args.spacing
    win = np.hanning(N).astype(np.float64)

    Cs, P0, P1, CsA, CsB, used, spc = accumulate(args.iq, N, args.nwin, args.chunks, win)
    dur = spc / fs
    print(f"{os.path.basename(args.iq)}: {spc:,} samp/ch (~{dur:.1f} s @ fs={fs/1e6:g} MHz), "
          f"averaged {used} windows x {N}-FFT over {max(1,args.chunks)} chunk(s)\n")

    f_abs = fc + (np.arange(N) - N // 2) * (fs / N)
    power = P0 + P1
    msc = (np.abs(Cs) ** 2) / (P0 * P1 + 1e-30)
    th = bearing_deg(Cs, f_abs, d)
    thA = bearing_deg(CsA, f_abs, d) if CsA is not None else np.full(N, np.nan)
    thB = bearing_deg(CsB, f_abs, d) if CsB is not None else np.full(N, np.nan)
    pdb = 10 * np.log10(power / power.max() + 1e-12)
    floor = float(np.median(pdb))

    labels = load_labels(args.labels)
    cores = find_cores(f_abs, power, msc, pdb, floor, fs, N,
                       args.min_db, args.min_msc, 150e3, args.max_carriers)

    rows = []
    for k in cores:
        lo, hi = max(0, k - 3), min(N, k + 4)        # carrier core, +/-3 bins (not the skirts)
        w, tt = power[lo:hi], th[lo:hi]
        g = np.isfinite(tt)
        if not g.any():
            continue
        mth = float(np.average(tt[g], weights=w[g]))
        sp = float(math.sqrt(np.average((tt[g] - mth) ** 2, weights=w[g])))
        snap = round(f_abs[k] / 1e5) / 10.0
        call, fcc_b = labels.get(round(snap, 1), ("", float("nan")))
        dsplit = (thA[k] - thB[k]) if (np.isfinite(thA[k]) and np.isfinite(thB[k])) else float("nan")
        rows.append(dict(f_obs=f_abs[k] / 1e6, snap=snap, bearing=mth, core_sp=sp,
                         msc=float(msc[k]), pdb=float(pdb[k]), dsplit=dsplit,
                         call=call, fcc_bearing=fcc_b, bin=int(k)))

    # ---- report ----
    print(f"CORE blobs: {len(rows)} carriers (MSC>={args.min_msc}, >={args.min_db:g} dB over floor), "
          f"carrier-core +/-3 bins")
    print(f"{'f_obs':>7} {'snap':>6} {'bearing':>8} {'core_sp':>7} {'MSC':>5} {'dB':>6} {'|dSplit|':>8}  call")
    tight, splits = 0, []
    for r in rows:
        print(f"{r['f_obs']:7.2f} {r['snap']:6.1f} {r['bearing']:+8.1f} {r['core_sp']:7.2f} "
              f"{r['msc']:5.2f} {r['pdb']:6.1f} {abs(r['dsplit']):8.2f}  {r['call']}")
        tight += r["core_sp"] < 5
        if np.isfinite(r["dsplit"]):
            splits.append(abs(r["dsplit"]))
    print(f"\nTIGHT cores (core spread < 5 deg): {tight}/{len(rows)}")
    if splits:
        s = np.array(splits)
        print(f"split-half |d bearing| (WITHIN one capture, correlated -> NOT independent): "
              f"median {np.median(s):.2f} deg, 90th pct {np.percentile(s, 90):.2f} deg "
              f"-> within-capture repeatability only, not accuracy")

    if args.fs2:
        print(f"\nfs-ROBUSTNESS: bearings are fs-free; only the frequency labels move.")
        print(f"{'bin':>6} {'f@'+format(fs/1e6,'g'):>10} {'f@'+format(args.fs2/1e6,'g'):>10} "
              f"{'bearing_deg':>12}")
        for r in rows[:8]:
            k = r["bin"]
            f2 = (fc + (k - N // 2) * (args.fs2 / N)) / 1e6
            print(f"{k:6d} {r['f_obs']:10.2f} {f2:10.2f} {r['bearing']:+12.1f}")
        print("  (same bin -> same bearing; different fs -> different MHz label. "
              "Direction survives the fs ambiguity.)")

    if args.csv_out:
        with open(args.csv_out, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["freq_mhz_provisional", "snap_mhz", "bearing_deg_relative", "core_spread_deg",
                        "msc", "power_db", "split_half_dbearing_deg", "callsign_provisional",
                        "fcc_bearing_deg", "bin"])
            for r in rows:
                w.writerow([f"{r['f_obs']:.4f}", f"{r['snap']:.1f}", f"{r['bearing']:.2f}",
                            f"{r['core_sp']:.2f}", f"{r['msc']:.3f}", f"{r['pdb']:.1f}",
                            f"{r['dsplit']:.2f}", r["call"], f"{r['fcc_bearing']:.1f}", r["bin"]])
        print(f"\nwrote carrier table: {args.csv_out}")

    render(f_abs, th, pdb, msc, rows, args, floor, used, dur)


def render(f_abs, th, pdb, msc, rows, args, floor, used, dur):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fmhz = f_abs / 1e6
    sel = ((fmhz >= FM_LO_HZ / 1e6) & (fmhz <= FM_HI_HZ / 1e6)
           & np.isfinite(th) & (pdb > floor + 6) & (msc > args.min_msc))
    size = 4 + (pdb[sel] - floor) * 1.1

    fig, ax = plt.subplots(figsize=(15, 7.5))
    sc = ax.scatter(fmhz[sel], th[sel], c=pdb[sel], s=size, cmap="turbo",
                    vmin=floor, vmax=0, alpha=0.82, edgecolors="none")
    ax.axhline(0, color="0.5", lw=0.6, ls="--")
    for r in rows:
        if r["pdb"] > floor + 12:
            ax.annotate(r["call"] or f"{r['snap']:g}", (r["f_obs"], r["bearing"]),
                        fontsize=7, ha="center", va="bottom", xytext=(0, 4),
                        textcoords="offset points",
                        bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="0.7", lw=0.3, alpha=0.85))
    ax.set_xlabel("absolute frequency (MHz) -- PROVISIONAL (fs & center unverified)")
    ax.set_ylabel("RELATIVE bearing off broadside (deg) -- UNCALIBRATED")
    ax.set_title("RF DIRECTION PANORAMA  dual-channel FM, one capture  |  "
                 f"fs={args.fs/1e6:g}MHz* center={args.center/1e6:g}MHz* d={args.spacing}m  "
                 f"{used} x {args.nfft}-FFT   (*provisional)")
    ax.set_ylim(-95, 95)
    ax.set_xlim(FM_LO_HZ / 1e6, FM_HI_HZ / 1e6)
    ax.grid(alpha=0.15)
    cb = fig.colorbar(sc, ax=ax, pad=0.01)
    cb.set_label("avg power (dB rel max)")
    fig.tight_layout()
    fig.savefig(args.out, dpi=135)
    print(f"saved panorama: {args.out}")


if __name__ == "__main__":
    main()
