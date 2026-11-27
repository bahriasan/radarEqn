from pathlib import Path
import math
import sys
import traceback

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np  # noqa: E402
import radarEqn as R  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402
from matplotlib.backends.backend_agg import FigureCanvasAgg  # noqa: E402

losses = {k: (None if d == "auto" else float(d)) for k, _l, d, *_ in R.LOSS_FIELDS}
fails = 0


def run(label, pris=(250.0,), n=32, km=10.0, chain=None, pw=25.0):
    global fails
    try:
        res = R.radar_calc(70.0, list(pris), pw, "None", None, 0.04, 34.0, 5.0, 13.0, 290.0, None,
                           40.0, 40.0, 1.0, km, losses, 0.0, n_pulses=n, chain=chain)
        fig = Figure(figsize=(8.4, R.CHAIN_HEIGHT_PX / 100), dpi=100)
        FigureCanvasAgg(fig)
        R.draw_chain(fig, res)
        fig.canvas.draw()
        ax = [a for a in fig.axes if a.get_title().startswith("(d)")][0]
        t = [t.get_text() for t in ax.texts if t.get_text().startswith("Target peak:")][0]
        box = [x for x in ax.texts if x.get_text() == t][0].get_window_extent(fig.canvas.get_renderer())
        inside = box.y0 > 0 and box.x0 > 0 and box.x1 < fig.bbox.width
        if not inside:
            fails += 1
        d = res["dwells"][res["lim"]]
        print(("PASS " if inside else "FAIL ") + f"{label}: SNR {d['snr_int_tgt_db']:.1f}, lines {t.count(chr(10))+1}, eclipsed {d['eclipsed']}, "
              f"x {box.x0:.0f}..{box.x1:.0f} y0 {box.y0:.0f}")
        if n <= 20 and chain is not None and chain.get("mag_ripples"):
            print("      small-N note shown:", "Small N:" in t)
            fails += 0 if ("Small N:" in t) == (n >= 8) else 1
    except Exception:
        fails += 1
        print("FAIL " + label)
        traceback.print_exc()


mag = dict(R.CHAIN_DEFAULT, type="magnetron", coho_mode="analog", ripple_off_multiple=True,
           mag_ripples=[{"dev_hz": 23.8e3, "kind": "peak", "fr_hz": 100e3, "sync": False, "lw_hz": 0.0}])
for n in (1, 2, 4, 8, 16, 64, 256):
    run(f"magnetron N={n}", n=n, chain=mag)
run("PRI switcher 250/270/290", pris=(250.0, 270.0, 290.0), chain=mag)
run("eclipsed target (1 km, PW 25 us)", km=1.0, chain=mag)
run("second trip 45 km", km=45.0, chain=mag)
run("very weak target 150 km", km=150.0, chain=mag)
run("clutter +60 dB", chain=dict(mag, clutter_db=60.0))
run("clutter -20 dB", chain=dict(mag, clutter_db=-20.0))
for key in R.CHAIN_TYPES:
    run(f"chain type {key}", chain=dict(R.CHAIN_DEFAULT, type=key))
run("no chain spec", chain=None)

print("\nwindow dependence (flat skirt = random part, discrete line = ripple)")
for n in (16, 32, 64):
    for name, w in (("Blackman-Harris", R.blackman_harris(n)), ("Hamming", np.hamming(n)), ("rect", np.ones(n))):
        enbw = n * np.sum(w ** 2) / np.sum(w) ** 2
        print(f"   N={n:3d} {name:15s} noise bandwidth loss {10*math.log10(enbw):.2f} dB; random skirt re peak = per-pulse variance {10*math.log10(enbw/n):+.1f} dB")

print("\nsmall N: is the PRF/4 ghost separated from the main lobe?")
T, pw, f0 = 250e-6, 25e-6, 34e9
for n in (8, 12, 16, 20, 24, 28, 32, 48):
    sp = dict(mag, f0_hz=f0, pw_s=pw, mag_lock=0.0, mag_noise=[], mag_fjit_khz=0.0, mag_chirp_khz=0.0)
    pc = R.PhaseChain(sp, 1 / pw)
    s = pc.spectrum(R.blackman_harris(n), 4096, T, 6e-5, comps=[c for c in pc.comps if c[1] == "magmc"])
    db = 10 * np.log10(np.fft.fftshift(s) / s[0])
    r = R.spectrum_readout((np.arange(4096) - 2048) / 4096 / T / 1e3, db, n, T)
    peak_at = db[2048 + 1024]
    local = db[2048 + 700: 2048 + 1024].min() < peak_at - 3
    print(f"   N={n:2d}: level at PRF/4 {peak_at:6.1f} dB, separate bump there: {bool(local)}, readout lines={None if r is None else r['lines']}")
print("\nFAILS:", fails)
sys.exit(1 if fails else 0)
