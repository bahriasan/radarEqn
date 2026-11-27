"""(c) above thermal noise: levels against the radar equation and ghost list."""
from pathlib import Path
import sys
import re

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np  # noqa: E402
import radarEqn as R  # noqa: E402
import matplotlib  # noqa: E402
matplotlib.use("Agg")
from matplotlib.figure import Figure  # noqa: E402
from matplotlib.backends.backend_agg import FigureCanvasAgg  # noqa: E402

OUT = str(Path(__file__).resolve().parent / "output")
Path(OUT).mkdir(exist_ok=True)
fails = 0


def check(name, ok, detail=""):
    global fails
    fails += 0 if ok else 1
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))


losses = {k: (None if d == "auto" else float(d)) for k, _l, d, *_ in R.LOSS_FIELDS}


def calc(km=10.0, dff=7e-7, clutter=None, radial=0.0, p_dbm=70.0, win_loss=1.3):
    sp = dict(R.CHAIN_DEFAULT, type="magnetron", coho_mode="analog", ripple_off_multiple=True,
              clutter_db=clutter,
              mag_ripples=[{"dev_hz": dff * 34e9, "kind": "peak", "fr_hz": 100e3, "sync": False, "lw_hz": 0.0}] if dff else [])
    ls = dict(losses, doppler_window=win_loss)
    return R.radar_calc(p_dbm, [250.0], 25.0, "None", None, 0.04, 34.0, 5.0, 13.0, 290.0,
                        None, 40.0, 40.0, 1.0, km, ls, 0.0, n_pulses=32, radial_ms=radial, chain=sp)


def draw(res, name=None):
    fig = Figure(figsize=(8.4, R.CHAIN_HEIGHT_PX / 100), dpi=100)
    FigureCanvasAgg(fig)
    R.draw_chain(fig, res)
    ax = [a for a in fig.axes if a.get_title().startswith("(d)")][0]
    lines = {l.get_label(): l for l in ax.lines}
    text = [t.get_text() for t in ax.texts if t.get_text().startswith("Target peak:")][0]
    if name:
        fig.canvas.draw()
        bb = ax.get_tightbbox(fig.canvas.get_renderer()).transformed(fig.dpi_scale_trans.inverted())
        fig.savefig(OUT + "/" + name, dpi=125, bbox_inches=bb.expanded(1.04, 1.04))
    fig.canvas.draw()
    box = [t for t in ax.texts if t.get_text() == text][0].get_window_extent(fig.canvas.get_renderer())
    return ax, lines, text, (box, fig.bbox)


for km in (5.0, 10.0, 20.0):
    res = calc(km)
    d = res["dwells"][res["lim"]]
    ax, lines, text, (box, fb) = draw(res)
    y = np.asarray(lines["this radar: target echo with all errors"].get_ydata())
    yi = np.asarray(lines["ideal integration (no errors)"].get_ydata())
    snr = d["snr_int_tgt_db"]
    check(f"{km:g} km: black peak sits at the radar equation SNR", abs(y.max() - snr) < 0.05, f"{y.max():.3f} vs {snr:.3f}")
    check(f"{km:g} km: ideal peak minus actual = coherent loss", abs(yi.max() - y.max() - d["jit_loss_db"]) < 0.05)
    check(f"{km:g} km: text inside the figure", box.y0 > 0 and box.x0 > 0 and box.x1 < fb.width, f"y0 {box.y0:.0f} x {box.x0:.0f}..{box.x1:.0f}/{fb.width:.0f}")
a = calc(10.0)["dwells"][0]["snr_int_tgt_db"]
b = calc(20.0)["dwells"][0]["snr_int_tgt_db"]
check("doubling the range moves the curve down 40log2 = 12.04 dB", abs((a - b) - 12.04) < 0.1, f"{a - b:.2f}")

# independent radar equation
lam = 3e8 / 34e9
pt, G = 10 ** ((70 - 30) / 10), 1e4
snr1 = pt * 25e-6 * G ** 2 * lam ** 2 / ((4 * np.pi) ** 3 * 1.380649e-23 * 290 * 10 ** 0.5 * 10000.0 ** 4)
res = calc(10.0)
d = res["dwells"][0]
fixed = sum(v for n_, v, _ in res["budget"] if not n_.startswith(("Doppler window", "Phase noise")))
integ = sum(v for n_, v, _ in res["budget"] if n_.startswith("Doppler window"))
hand = 10 * np.log10(snr1) - fixed + 10 * np.log10(32) - integ - d["jit_loss_db"]
check("SNR agrees with a hand radar equation (coherent loss counted once)", abs(hand - d["snr_int_tgt_db"]) < 0.1,
      f"hand {hand:.2f} program {d['snr_int_tgt_db']:.2f}")

# ghost verdict agrees with the GHOST TARGETS list
seen = set()
for km in (3.0, 5.0, 10.0, 20.0, 40.0):
    res = calc(km)
    d = res["dwells"][0]
    ax, lines, text, _ = draw(res)
    over = "OVER fixed threshold" in text
    rows = [r for r in R.ghost_targets(res, d) if r[0] == "target"]
    ghost = [r for r in rows if abs(abs(r[1]) - 1000) < 60]
    seen.add(over)
    check(f"{km:g} km: ghost verdict = GHOST TARGETS list", over == bool(ghost), f"over={over}, rows={len(ghost)}, snr={d['snr_int_tgt_db']:.1f}")
check("both verdicts were exercised", seen == {True, False}, str(seen))

res = calc(5.0)
ax, lines, text, _ = draw(res, "n_ghost.png")
print(text)
res = calc(20.0)
ax, lines, text, _ = draw(res, "n_weak.png")
print(text)
res = calc(5.0, dff=0.0)
ax, lines, text, _ = draw(res, "n_flat.png")
print(text)
res = calc(5.0, clutter=30.0, radial=8.0)
d = res["dwells"][0]
ax, lines, text, _ = draw(res, "n_clutter.png")
cl = [l for k, l in lines.items() if k.startswith("clutter")]
check("clutter curve drawn when clutter is entered", len(cl) == 1)
x = np.asarray(cl[0].get_xdata())
yc = np.asarray(cl[0].get_ydata())
at = x[int(np.argmax(np.where(np.abs(x + d["dop_app_hz"] / 1e3) < 0.3, yc, -1e9)))]
check("clutter line sits at minus the target Doppler", abs(at + d["dop_app_hz"] / 1e3) < 0.02, f"{at:.3f} kHz, target {d['dop_app_hz']:.0f} Hz")
check("clutter peak = target peak + 30 dB", abs(yc.max() - (max(lines['this radar: target echo with all errors'].get_ydata()) + 30)) < 0.2)
ax, lines, text, (box, fb) = draw(calc(5.0, win_loss=3.2))
check("window note only when entered loss differs from Blackman-Harris", "Entered window loss" not in text)
ax, lines, text, _ = draw(calc(5.0))
check("mismatching entered loss is flagged",
      "! Entered window loss 1.30 dB is not that of the Blackman-Harris window (3.16 dB)"
      in draw(calc(5.0, win_loss=1.3))[2])
print("\nFAILS:", fails)
sys.exit(1 if fails else 0)
