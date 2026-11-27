"""One window: ghost detection must not report window sidelobes."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np  # noqa: E402
import radarEqn as R  # noqa: E402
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


def calc(window, dff=7e-7, lock=3.0, km=5.0, n=32, clutter=None):
    sp = dict(R.CHAIN_DEFAULT, type="magnetron", coho_mode="analog", ripple_off_multiple=True, mag_lock=lock,
              mag_fjit_khz=0.0, mag_chirp_khz=0.0, mag_noise=[], lock_point="centre", clutter_db=clutter,
              mag_ripples=[{"dev_hz": dff * 34e9, "kind": "peak", "fr_hz": 100e3, "sync": False, "lw_hz": 0.0}] if dff else [])
    return R.radar_calc(70.0, [250.0], 25.0, "None", None, 0.04, 34.0, 5.0, 13.0, 290.0, None,
                        40.0, 40.0, 1.0, km, losses, 0.0, n_pulses=n, chain=sp, window=window)


def panels(res, name=None):
    fig = Figure(figsize=(8.4, R.CHAIN_HEIGHT_PX / 100), dpi=100)
    FigureCanvasAgg(fig)
    R.draw_chain(fig, res)
    out = {}
    for a in fig.axes:
        key = a.get_title()[:3]
        if key in ("(c)", "(d)"):
            cap = [t.get_text() for t in a.texts if t.get_text().startswith(("Coherent loss", "Target peak:"))][0]
            out[key] = (a, cap)
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    boxes = {k: [t for t in a.texts if t.get_text() == c][0].get_window_extent(rend) for k, (a, c) in out.items()}
    inside = all(b.x0 > 0 and b.x1 < fig.bbox.width and b.y0 > 0 for b in boxes.values()) \
        and boxes["(c)"].y0 > out["(d)"][0].title.get_window_extent(rend).y1
    if name:
        fig.savefig(OUT + "/" + name, dpi=100)
    return out, inside


# 1) an ideal-ish chain: nothing but the window itself -> no ghosts, whatever the window
for w in R.PROCESSING_WINDOWS:
    res = calc(w, dff=0.0, lock=0.001, km=2.0)
    d = res["dwells"][0]
    rows = R.ghost_targets(res, d) or []
    out, inside = panels(res)
    cap = out["(c)"][1]
    check(f"{w}: no ripple -> no ghost reported although SNR is {d['snr_int_tgt_db']:.0f} dB",
          not rows and "largest ghost" not in cap and inside, f"rows={len(rows)}, inside={inside}")

# 2) the real ripple ghost is found with every window, same ratio, at +-1 kHz
ratios = {}
for w in R.PROCESSING_WINDOWS:
    res = calc(w)
    d = res["dwells"][0]
    rows = [r for r in R.ghost_targets(res, d) if r[0] == "target"]
    out, inside = panels(res)
    cap = out["(c)"][1]
    line = [l for l in cap.split("\n") if "largest ghost" in l]
    if line:
        ratios[w] = (float(line[0].split("): ")[1].split(" dB")[0]), float(line[0].split("ghost at ")[1].split(" kHz")[0]))
    near = [r for r in rows if abs(abs(r[1]) - 1000) < 80]
    if w == "Rectangular":      # sidelobes -13 dB: a -19.6 dBc ghost cannot be read
        check(f"{w}: says it cannot read the ghost, in plot and list",
              not line and "no ghost readable" in cap and not rows and inside, f"list rows {len(rows)}")
    else:
        check(f"{w}: ripple ghost found in plot and list", bool(line) and bool(near) and inside,
              f"{ratios.get(w)}, list rows {len(rows)}, inside={inside}")
vals = [v for w, (v, _a) in ratios.items() if w != "Rectangular"]
check("ghost-to-target ratio is the same within 0.3 dB (tapered windows)", max(vals) - min(vals) < 0.3, str(ratios))
check("ghost position +-1.00 kHz", all(abs(abs(a) - 1.0) < 0.06 for _v, a in ratios.values()), str(ratios))

# 3) a weak ghost below the Hamming sidelobes: seen with Blackman-Harris, window-limited with Hamming
a, _ = panels(calc("Blackman-Harris", dff=5e-8, lock=0.3), "w_bh.png")
b, inside = panels(calc("Hamming", dff=5e-8, lock=0.3), "w_ham.png")
print("   BH     :", a["(c)"][1].replace("\n", " | "))
print("   Hamming:", b["(c)"][1].replace("\n", " | "))
check("weak ghost: Blackman-Harris shows it", "largest ghost" in a["(c)"][1] and "window-limited" not in a["(c)"][1])
check("weak ghost: Hamming says it is window limited and does not call a sidelobe a ghost",
      "window-limited" in b["(c)"][1] and "largest ghost" not in b["(c)"][1] and inside)

# 4) strong target under Hamming: sidelobes over the threshold are announced, not listed
res = calc("Hamming", dff=0.0, lock=0.001, km=2.0)
text = "\n".join(R.ghost_lines(res, res["dwells"][0]) or [])
if text:
    check("Hamming sidelobes over the threshold are announced", "window sidelobes of the target itself reach" in text, text[-200:])
else:
    print("   (no ghost block without magnetron rows)")
res = calc("Hamming", dff=7e-7, km=2.0)
text = "\n".join(R.ghost_lines(res, res["dwells"][0]))
check("ghost block names the window and announces its sidelobes",
      "Hamming window" in text and "window sidelobes of the target itself reach" in text)
print("\nFAILS:", fails)
sys.exit(1 if fails else 0)
