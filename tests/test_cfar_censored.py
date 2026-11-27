"""Censored (iterative) CFAR: threshold, passes, verdicts, option."""
from pathlib import Path
import math
import sys
from tkinter import ttk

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


def own_ca(signal, step, st, removed, i):
    """CA threshold of one test cell written out cell by cell."""
    cells = []
    for side in (-1, 1):
        for j in range(st["guard"] + 1, st["guard"] + st["train"] + 1):
            k = (i + side * j * step) % len(signal)
            if not removed[k]:
                cells.append(1.0 + signal[k])
    c = len(cells)
    return c, (c * (st["pfa"] ** (-1.0 / c) - 1.0) * float(np.mean(cells)) if c else None)


# 1) threshold with removed cells, against a direct loop with the factor of the cells left
rng = np.random.default_rng(3)
st = R.cfar_resolve(R.CFAR_DEFAULT, "Blackman-Harris", 32, 32)
sig = rng.exponential(scale=3.0, size=32)
sig[0] = 5000.0
removed = np.zeros(32, bool)
removed[[28, 29, 30, 31, 0, 1, 2, 3, 4]] = True
t = R.cfar_threshold(sig, 1, st, removed=removed)
plain = R.cfar_threshold(sig, 1, st)
ok, counts = True, set()
for i in range(32):
    c, want = own_ca(sig, 1, st, removed, i)
    counts.add(c)
    if c < R.CFAR_MIN_CELLS:
        want = plain[i]
    ok &= abs(t[i] / want - 1) < 1e-9
check("CA with removed cells = direct loop, factor of the cells left", ok, f"cell counts {sorted(counts)}")
c, want = own_ca(sig, 1, st, removed, 24)
check("8 cells left use the 8 cell factor (15.7 dB), not the 16 cell one (13.4 dB)",
      c == 8 and abs(10 * math.log10(R.cfar_factor('CA', 4, 1e-6)) - 15.67) < 0.02, f"{c} cells")

# 2) noise-only cells: every type keeps the wanted false alarm rate with fewer cells (own detector)
trials, PFA = 2_000_000, 1e-3
x = rng.exponential(size=(trials, 16))
cut = rng.exponential(size=trials)
for kind, a_left, b_left in (("CA", 3, 5), ("GOCA", 5, 6), ("SOCA", 5, 6), ("OS", 3, 5), ("CA", 0, 8)):
    a, b = x[:, :a_left], x[:, 8:8 + b_left]
    if kind == "CA":
        z = np.concatenate((a, b), axis=1).mean(axis=1)
        f = R.cfar_factor("CA", (a_left + b_left) / 2.0, PFA)
    elif kind == "OS":
        rank = int(round(12 * (a_left + b_left) / 16))
        z = np.partition(np.concatenate((a, b), axis=1), rank - 1, axis=1)[:, rank - 1]
        f = R.cfar_factor("OS", (a_left + b_left) / 2.0, PFA, rank)
    else:
        pick = np.maximum if kind == "GOCA" else np.minimum
        z = pick(a.mean(axis=1), b.mean(axis=1))
        f = R.cfar_factor(kind, min(a_left, b_left), PFA)
    got = float(np.mean(cut > f * z))
    safe = got < 1.15 * PFA
    check(f"{kind} with {a_left}+{b_left} cells: Pfa not above the wanted one", safe and (kind in ('GOCA', 'SOCA') or got > 0.85 * PFA), f"{got:.2e}")

# 3) every type on a flat noise floor with removed cells: finite, near the ordinary level
for kind in ("CA", "GOCA", "SOCA", "OS"):
    st_k = R.cfar_resolve(dict(R.CFAR_DEFAULT, type=kind), "Blackman-Harris", 32, 32)
    gone = np.zeros(4096, bool)
    gone[:700] = True
    t = R.cfar_threshold(np.zeros(4096), 128, st_k, removed=gone)
    d_db = 10 * np.log10(t / R.cfar_threshold(np.zeros(4096), 128, st_k))
    check(f"{kind}: removed cells in pure noise raise the threshold only moderately (fewer cells)",
          np.all(np.isfinite(t)) and np.all(t > 0) and d_db.min() > -1.5 and d_db.max() < 6, f"{d_db.min():+.1f} .. {d_db.max():+.1f} dB")

# 4) the radar
losses = {k: (None if d == "auto" else float(d)) for k, _l, d, *_ in R.LOSS_FIELDS}


def calc(censor, km=5.0, kind="CA", dff=7e-7, clutter=None, p=70.0, window="Blackman-Harris"):
    sp = dict(R.CHAIN_DEFAULT, type="magnetron", coho_mode="analog", ripple_off_multiple=True, mag_lock=3.0,
              mag_fjit_khz=0.0, mag_chirp_khz=0.0, mag_noise=[], lock_point="centre", clutter_db=clutter,
              mag_ripples=[{"dev_hz": dff * 34e9, "kind": "peak", "fr_hz": 100e3, "sync": False, "lw_hz": 0.0}] if dff else [])
    res = R.radar_calc(p, [250.0], 25.0, "None", None, 0.04, 34.0, 5.0, 13.0, 290.0, None,
                       40.0, 40.0, 1.0, km, losses, 0.0, n_pulses=32, chain=sp, window=window)
    res["cfar"] = dict(R.CFAR_DEFAULT, type=kind, censor=censor)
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
            out[key] = (ax, cap, {l.get_label(): np.asarray(l.get_ydata(), float) for l in ax.lines if "CFAR" in l.get_label()})
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    bc, bd = (out[k][1].get_window_extent(rend) for k in ("(c)", "(d)"))
    inside = (bc.x0 > 0 and bd.x0 > 0 and bc.x1 < fig.bbox.width and bd.x1 < fig.bbox.width and bd.y0 > 0
              and bc.y0 > out["(d)"][0].title.get_window_extent(rend).y1)
    if name:
        fig.savefig(OUT + "/" + name, dpi=100)
    return out, inside


def verdict(cap, start):
    line = [l for l in cap.split("\n") if l.startswith(start)][0]
    v = float(line.split(": ", 1)[1].split(" dB")[0])
    return v if " OVER" in line else -v


def target(cap):
    line = [l for l in cap.split("\n") if "): target " in l][0]
    v = float(line.split("): target ")[1].split(" dB")[0])
    return v if " OVER" in line else -v


# GOCA / SOCA with only 2 cells left on one side: CA over all cells left
for kind in ("GOCA", "SOCA"):
    st_k = R.cfar_resolve(dict(R.CFAR_DEFAULT, type=kind), "Hamming", 32, 32)
    gone = np.zeros(32, bool)
    i = 16
    gone[[i - j * 1 for j in range(st_k["guard"] + 1, st_k["guard"] + 7)]] = True     # 2 left on one side
    t = R.cfar_threshold(np.zeros(32), 1, st_k, draws=20000, removed=gone)
    want = R.cfar_factor("CA", 5.0, 1e-6)
    got_ = R.cfar_threshold(np.zeros(32), 1, st_k, draws=20000, removed=gone)[i - i % 8]
    j = i - i % 8
    left = sum(not gone[(j + s_ * k) % 32] for s_ in (-1, 1) for k in range(st_k["guard"] + 1, st_k["guard"] + 9))
    side_a = sum(not gone[(j - k) % 32] for k in range(st_k["guard"] + 1, st_k["guard"] + 9))
    check(f"{kind}: a side with fewer than 4 cells -> CA over all {left} left",
          min(side_a, left - side_a) < 4 and abs(10 * math.log10(got_ / R.cfar_factor("CA", left / 2.0, 1e-6))) < 0.1,
          f"side {side_a}, total {left}, {10*math.log10(got_):.2f} dB")

off, inside0 = draw(calc(False))
on, inside = draw(calc(True), "censored_5km.png")
cap = on["(d)"][1].get_text()
print("   " + "\n   ".join(l for l in cap.split("\n") if "CFAR" in l or "removed" in l))
check("option off: one CFAR curve, no censoring text", len(off["(d)"][2]) == 1 and "removed" not in off["(d)"][1].get_text() and inside0)
check("option on: censored curve and the ordinary one for comparison, in both panels",
      all(len(on[k][2]) == 2 and any(n.startswith("censored CFAR") for n in on[k][2]) and "ordinary CFAR, for comparison" in on[k][2]
          for k in ("(c)", "(d)")) and inside, f"inside={inside}")
check("the ordinary curve equals the CFAR drawn with the option off",
      np.allclose(on["(d)"][2]["ordinary CFAR, for comparison"], list(off["(d)"][2].values())[0]))
check("pass 1 detects the target", "pass 1: +0.00" in cap, cap)
g_on, g_off = verdict(cap, "CFAR at the largest ghost"), verdict(off["(d)"][1].get_text(), "CFAR at the largest ghost")
t_on, t_off = target(cap), target(off["(d)"][1].get_text())
check("censoring the target lowers the threshold at the ghost by more than 15 dB", g_on - g_off > 15, f"{g_off:+.1f} -> {g_on:+.1f} dB")
check("5 km: ghost near the threshold after censoring", abs(g_on) < 3, f"{g_on:+.1f} dB")
check("target margin never gets worse", t_on >= t_off - 0.3, f"{t_off:+.1f} -> {t_on:+.1f} dB")

# when the detections leave too few cells the caption must say so
hi, ins = draw(calc(True, km=2.0))
hc = hi["(d)"][1].get_text()
curves_hi = hi["(d)"][2]
cens = [v for k, v in curves_hi.items() if k.startswith("censored")][0]
check("2 km: ghosts and target removed leave no cell for the target: caption says ordinary threshold is used",
      "Too few training cells at the target (0 left): ORDINARY threshold used there" in hc
      and abs(cens[2048] - curves_hi["ordinary CFAR, for comparison"][2048]) < 1e-6 and ins,
      [l for l in hc.split("\n") if l.startswith("Too few")])
only = draw(calc(True, km=20.0))[0]["(d)"][1].get_text()
check("no such warning when enough cells are left (only the target removed)",
      "pass 1: +0.00" in only and "pass 2" not in only and "Too few training cells" not in only,
      [l for l in only.split("\n") if l.startswith(("Detected", "Too few"))])

# the final threshold at the ghost, recomputed from the plotted curve cell by cell
y = np.asarray(on["(d)"][0].lines[1].get_ydata())
echo = 10 ** (y / 10)
st = R.cfar_resolve(dict(R.CFAR_DEFAULT, censor=True), "Blackman-Harris", 32, 32)
thr, removed, found = R.cfar_censored(echo, 128, st)
i = 2048 - 1024
c, want = own_ca(echo, 128, st, removed, i)
curve = [v for k, v in on["(d)"][2].items() if k.startswith("censored")][0]
check("censored threshold at -1 kHz = own cell by cell sum", abs(10 * math.log10(want) - curve[i]) < 0.02, f"{10*math.log10(want):.2f} vs {curve[i]:.2f} dB, {c} cells")

for kind in ("CA", "GOCA", "SOCA", "OS"):
    for km in (2.0, 5.0, 27.0):
        a, ins = draw(calc(True, km=km, kind=kind), f"censored_{kind}_{km:g}.png" if km == 2.0 else None)
        txt = a["(d)"][1].get_text()
        line = [l for l in txt.split("\n") if "ghost:" in l]
        check(f"{kind} {km:g} km: drawn, inside", ins and len(a["(d)"][2]) == 2, line[0][:90] if line else "")
        if line and " UNDER" in line[0]:
            crossed = [l for l in txt.split("\n") if l.startswith("CFAR is crossed") and abs(abs(float(l.split(" at ")[1].split(" kHz")[0])) - 1.0) < 0.06]
            check(f"{kind} {km:g} km: no 'crossed' claim next to a ghost that is reported under", not crossed, str(crossed))
weak, ins = draw(calc(True, km=60.0))
w_cap = weak["(d)"][1].get_text()
curves = weak["(d)"][2]
check("nothing detected: says so and equals the ordinary CFAR",
      "nothing detected" in w_cap and np.allclose(*curves.values()) and ins)
cl, ins = draw(calc(True, clutter=40.0), "censored_clutter.png")
check("with clutter: drawn and inside", ins and len(cl["(d)"][2]) == 2)
noripple, ins = draw(calc(True, dff=0.0))
check("no ripple: only the target is removed, nothing else detected",
      "pass 1: +0.00" in noripple["(d)"][1].get_text() and "pass 2" not in noripple["(d)"][1].get_text() and ins)

# 5) GUI
got = {}
orig = R.evaluate


def spy(inp, tables):
    got["res"] = orig(inp, tables)
    got["inp"] = inp
    return got["res"]


R.evaluate = spy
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
box = [w for w in walk(root, []) if isinstance(w, ttk.Checkbutton) and str(w.cget("text")).startswith("Censored CFAR")][0]
check("GUI: checkbox off by default", got["inp"]["cfar"]["censor"] is False and "selected" not in box.state())
box.invoke()
pump()
check("GUI: ticking it recalculates with censoring", got["res"]["cfar"]["censor"] is True)
box.invoke()
pump()
check("GUI: unticking turns it off", got["res"]["cfar"]["censor"] is False)
check("no callback errors", not errors, str(errors[:2]))
root.destroy()
print("\nFAILS:", fails)
sys.exit(1 if fails else 0)
