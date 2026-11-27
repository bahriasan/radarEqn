"""Doppler CFAR: factors (measured false alarm rate), threshold, verdicts."""
from pathlib import Path
import math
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


# 1) the factors give the wanted false alarm rate in noise (own detector)
rng = np.random.default_rng(1)
M, PFA, trials = 8, 1e-3, 2_000_000
cells = rng.exponential(size=(trials, 2 * M))
cut = rng.exponential(size=trials)
a, b = cells[:, :M].mean(axis=1), cells[:, M:].mean(axis=1)
est = {"CA": cells.mean(axis=1), "GOCA": np.maximum(a, b), "SOCA": np.minimum(a, b),
       "OS": np.partition(cells, 11, axis=1)[:, 11]}
for kind, z in est.items():
    f = R.cfar_factor(kind, M, PFA, 12)
    got = float(np.mean(cut > f * z))
    check(f"{kind}: measured Pfa", abs(got - PFA) < 0.12 * PFA, f"{got:.2e} for {PFA:g}, factor {f:.2f}")
check("CA 8+8, Pfa 1e-6: 13.4 dB", abs(10 * math.log10(R.cfar_factor('CA', 8, 1e-6)) - 13.41) < 0.02)

# 2) mean threshold in pure noise: exact values
for kind, z in est.items():
    st = R.cfar_resolve({"type": kind, "train": M, "guard": 4, "pfa": 1e-6, "rank": 12}, "Blackman-Harris", 32, 32)
    t = R.cfar_threshold(np.zeros(4096), 128, st, draws=4000)
    want = st["factor"] * (sum(1.0 / (16 - i) for i in range(12)) if kind == "OS" else float(z.mean()))
    check(f"{kind}: noise-only mean threshold", abs(10 * math.log10(t.mean() / want)) < 0.1,
          f"{10*math.log10(t.mean()):.2f} dB, expected {10*math.log10(want):.2f}")

# 3) CA threshold against a direct per-cell loop on a random spectrum
sig = rng.exponential(scale=5.0, size=64)
st = R.cfar_resolve({"type": "CA", "train": 5, "guard": 2, "pfa": 1e-4}, "Hamming", 64, 64)
t = R.cfar_threshold(sig, 1, st)
loop = [st["factor"] * np.mean([1 + sig[(k + s * j) % 64] for s in (-1, 1) for j in range(3, 8)]) for k in range(64)]
check("CA: same as a direct loop over guard and training cells", np.allclose(t, loop))
check("guard auto: BH 4, Hamming 2, scaled with the FFT size",
      [R.cfar_resolve(R.CFAR_DEFAULT, w, n, f)["guard"] for w, n, f in
       (("Blackman-Harris", 32, 32), ("Hamming", 32, 32), ("Blackman-Harris", 20, 32))] == [4, 2, 7])
for bad in (dict(R.CFAR_DEFAULT, train=0), dict(R.CFAR_DEFAULT, pfa=0), dict(R.CFAR_DEFAULT, guard=-1),
            dict(R.CFAR_DEFAULT, rank=40), dict(R.CFAR_DEFAULT, type="XX")):
    try:
        R.cfar_check(bad)
        check("bad option rejected", False, str(bad))
    except ValueError:
        check("bad option rejected", True)

# 4) the radar: ghost and target against the CFAR threshold
losses = {k: (None if d == "auto" else float(d)) for k, _l, d, *_ in R.LOSS_FIELDS}


def calc(cfar, km=5.0, dff=7e-7, n=32, clutter=None, window="Blackman-Harris"):
    sp = dict(R.CHAIN_DEFAULT, type="magnetron", coho_mode="analog", ripple_off_multiple=True, mag_lock=3.0,
              mag_fjit_khz=0.0, mag_chirp_khz=0.0, mag_noise=[], lock_point="centre", clutter_db=clutter,
              mag_ripples=[{"dev_hz": dff * 34e9, "kind": "peak", "fr_hz": 100e3, "sync": False, "lw_hz": 0.0}] if dff else [])
    res = R.radar_calc(70.0, [250.0], 25.0, "None", None, 0.04, 34.0, 5.0, 13.0, 290.0, None,
                       40.0, 40.0, 1.0, km, losses, 0.0, n_pulses=n, chain=sp, window=window)
    res["cfar"] = cfar
    return res


def draw(res, name=None):
    fig = Figure(figsize=(8.4, R.CHAIN_HEIGHT_PX / 100), dpi=100)
    FigureCanvasAgg(fig)
    R.draw_chain(fig, res)
    out = {}
    for ax in fig.axes:
        key = ax.get_title()[:3]
        if key in ("(c)", "(d)"):
            cap = [t for t in ax.texts if t.get_text().startswith(("Coherent loss", "Target peak:"))][0]
            line = [l for l in ax.lines if l.get_label().startswith("CFAR threshold")]
            out[key] = (ax, cap, line)
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    bc, bd = (out[k][1].get_window_extent(rend) for k in ("(c)", "(d)"))
    inside = (bc.x0 > 0 and bd.x0 > 0 and bc.x1 < fig.bbox.width and bd.x1 < fig.bbox.width and bd.y0 > 0
              and bc.y0 > out["(d)"][0].title.get_window_extent(rend).y1)
    if name:
        fig.savefig(OUT + "/" + name, dpi=100)
    return out, inside


off, inside = draw(calc(None))
check("CFAR off: no threshold, no CFAR text", not off["(c)"][2] and not off["(d)"][2] and "CFAR" not in off["(d)"][1].get_text() and inside)
for kind in ("CA", "GOCA", "SOCA", "OS"):
    out, inside = draw(calc(dict(R.CFAR_DEFAULT, type=kind)), f"cfar_{kind}.png")
    c, dd = out["(c)"], out["(d)"]
    ok = len(c[2]) == 1 and len(dd[2]) == 1 and inside
    shift = np.asarray(dd[2][0].get_ydata()) - np.asarray(c[2][0].get_ydata())
    check(f"{kind}: drawn in (c) and (d), same threshold shifted by the ideal SNR", ok and np.ptp(shift) < 1e-6,
          f"inside={inside}")
    cap = [l for l in dd[1].get_text().split("\n") if l.startswith("CFAR")]
    print("      " + "\n      ".join(cap))
    check(f"{kind}: verdict lines identical in both panels", cap == [l for l in c[1].get_text().split("\n") if l.startswith("CFAR")])


def margin_at_ghost(kind, **kw):
    out, _ = draw(calc(dict(R.CFAR_DEFAULT, type=kind, **kw.pop("cfg", {})), **kw))
    line = [l for l in out["(d)"][1].get_text().split("\n") if l.startswith("CFAR at the largest ghost")][0]
    v = float(line.split("ghost: ")[1].split(" dB")[0])
    return v if " OVER" in line else -v


ca, so = margin_at_ghost("CA"), margin_at_ghost("SOCA")
check("CA: the target in the training cells hides its own ghost; SOCA does not", ca < 0 < so, f"CA {ca:+.1f}, SOCA {so:+.1f} dB")
wide = margin_at_ghost("CA", cfg={"guard": 8, "train": 6})
# the target main lobe is +-4 filters around 8 filters from the ghost: 8 guard
# cells remove only part of it, so the margin improves but stays negative
check("more guard cells keep part of the target out: CA margin improves", ca + 2 < wide < 0, f"{ca:+.1f} -> {wide:+.1f} dB")
# own computation of the CA ghost margin from the plotted echo curve
res = calc(dict(R.CFAR_DEFAULT))
out, _ = draw(res)
y = np.asarray(out["(d)"][0].lines[1].get_ydata())
x = np.asarray(out["(d)"][0].lines[1].get_xdata())
i = int(np.argmin(np.abs(x + 1.0)))
i = i - 20 + int(np.argmax(y[i - 20:i + 21]))
p = 1 + 10 ** (y / 10)
train = [p[(i + s * j * 128) % 4096] for s in (-1, 1) for j in range(5, 13)]
mine = 10 * math.log10(p[i]) - 10 * math.log10(R.cfar_factor("CA", 8, 1e-6) * np.mean(train))
check("CA ghost margin = own computation from the curve", abs(mine - ca) < 0.15, f"{mine:+.2f} vs {ca:+.2f} dB")

weak, inside = draw(calc(dict(R.CFAR_DEFAULT), km=60.0))
check("very weak target: under CFAR, no ghost over", " UNDER" in weak["(d)"][1].get_text().split("CFAR CA")[1].split("\n")[0] and inside)
clut, inside = draw(calc(dict(R.CFAR_DEFAULT), clutter=40.0), "cfar_clutter.png")
check("clutter raises the CFAR threshold", np.max(clut["(d)"][2][0].get_ydata()) > np.max(draw(calc(dict(R.CFAR_DEFAULT)))[0]["(d)"][2][0].get_ydata()) + 10 and inside)
few, inside = draw(calc(dict(R.CFAR_DEFAULT), n=16))
check("too few filters: says so, nothing drawn", "CFAR not drawn: needs" in few["(d)"][1].get_text() and not few["(d)"][2] and inside)
flat, inside = draw(calc(dict(R.CFAR_DEFAULT), dff=0.0))
check("no ripple: reports the closest point outside the main lobe", "closest point" in flat["(d)"][1].get_text() and inside)
for w in ("Hamming", "Hann"):
    out, inside = draw(calc(dict(R.CFAR_DEFAULT), window=w))
    check(f"{w} window: drawn and inside", len(out["(d)"][2]) == 1 and inside)

# 5) GUI
got = {}
orig = R.evaluate


def spy(inp, tables):
    got["res"] = orig(inp, tables)
    got["inp"] = inp
    return got["res"]


R.evaluate = spy
from tkinter import ttk  # noqa: E402
errors = []
root = R.build_gui()
root.report_callback_exception = lambda *a: errors.append(repr(a[1]))
root.deiconify()
root.geometry("1280x700")


def walk(w, out_):
    out_.append(w)
    for c_ in w.winfo_children():
        walk(c_, out_)
    return out_


def pump(n=30):
    for _ in range(n):
        root.update()
        root.after(40)


pump(12)
rx = [w for w in walk(root, []) if isinstance(w, ttk.LabelFrame) and str(w.cget("text")) == "Receiver"][0]


def field(text):
    lab = [w for w in rx.grid_slaves(column=0) if isinstance(w, ttk.Label) and str(w.cget("text")) == text][0]
    return [w for w in rx.grid_slaves(row=int(lab.grid_info()["row"]), column=1)][0]


check("GUI default: CA 8, auto guard, 1e-6", got["inp"]["cfar"] == R.CFAR_DEFAULT, str(got["inp"]["cfar"]))
box = field("CFAR (Doppler)")
box.set("SOCA")
box.event_generate("<<ComboboxSelected>>")
pump()
check("GUI type change recalculates", got["res"]["cfar"]["type"] == "SOCA")
for text, value in (("CFAR training / side", "6"), ("CFAR guard / side", "0"), ("CFAR Pfa", "1e-4")):
    root.setvar(str(field(text).cget("textvariable")), value)
pump()
check("GUI fields reach the result", (got["res"]["cfar"]["train"], got["res"]["cfar"]["guard"], got["res"]["cfar"]["pfa"]) == (6, 0, 1e-4),
      str(got["res"]["cfar"]))
box.set("Off")
box.event_generate("<<ComboboxSelected>>")
pump()
check("GUI Off", got["res"]["cfar"] is None)
check("no callback errors", not errors, str(errors[:2]))
root.destroy()
print("\nFAILS:", fails)
sys.exit(1 if fails else 0)
