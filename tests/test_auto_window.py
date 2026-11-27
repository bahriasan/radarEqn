"""Doppler window loss 'auto' follows N in the engine, the sweep and the GUI."""
from pathlib import Path
import math
import sys
from tkinter import ttk

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np  # noqa: E402
import radarEqn as R  # noqa: E402

fails = 0


def check(name, ok, detail=""):
    global fails
    fails += 0 if ok else 1
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))


def reference(name, n):
    if name == "Hamming":
        return np.hamming(n)
    if name == "Hann":
        return np.hanning(n + 2)[1:-1]
    if name == "Blackman":
        return np.blackman(n + 2)[1:-1]
    if name == "Blackman-Harris" and n >= 8:
        x = 2 * np.pi * np.arange(n) / (n - 1)
        return 0.35875 - 0.48829 * np.cos(x) + 0.14128 * np.cos(2 * x) - 0.01168 * np.cos(3 * x)
    return np.ones(n)


def numpy_loss(n, name="Blackman-Harris"):
    w = reference(name, n)
    return 10 * math.log10(n * np.sum(w ** 2) / np.sum(w) ** 2)


check("every window = numpy reference, loss and weights, N = 2..300",
      all(np.allclose(R.window_weights(w, n), reference(w, n), atol=1e-12)
          and abs(R.window_loss_db(n, w) - numpy_loss(n, w)) < 1e-9
          for w in R.PROCESSING_WINDOWS for n in range(2, 301)))
check("N = 1: no loss", R.window_loss_db(1) == 0.0)
base = {k: (None if d == "auto" else float(d)) for k, _l, d, *_ in R.LOSS_FIELDS}
check("default of the field is auto", base["doppler_window"] is None)


def calc(losses, pris=(250.0,), n=32, cpi=None, window="Blackman-Harris"):
    return R.radar_calc(70.0, list(pris), 25.0, "None", None, 0.04, 34.0, 5.0, 13.0, 290.0, cpi,
                        40.0, 40.0, 1.0, 10.0, losses, 0.0, n_pulses=None if cpi else n, window=window)


def row(res):
    return next((v, note) for name, v, note in res["budget"] if name.startswith("Doppler window"))


for n in (8, 16, 32, 64, 256):
    a = calc(base, n=n)
    z = calc(dict(base, doppler_window=0.0), n=n)
    diff = z["dwells"][0]["snr_int_tgt_db"] - a["dwells"][0]["snr_int_tgt_db"]
    v, note = row(a)
    check(f"N={n}: SNR lowered by the Hamming loss, budget row shows it",
          abs(diff - numpy_loss(n)) < 1e-9 and abs(v - numpy_loss(n)) < 1e-9 and f"N = {n}" in note, f"{diff:.3f} dB, '{note}'")
for w in R.PROCESSING_WINDOWS:
    r_ = calc(base, window=w)
    check(f"{w}: budget loss and chain window follow the choice",
          abs(row(r_)[0] - numpy_loss(32, w)) < 1e-9 and w in row(r_)[1] and r_["chain"].window == w, f"{row(r_)[0]:.3f} dB")
res = calc(base, pris=(200.0, 250.0, 400.0), cpi=8.0)
ns = [d["n"] for d in res["dwells"]]
check("CPI time with PRI switcher: each dwell has its own N and loss",
      len(set(ns)) == 3 and all(abs(d["window_loss_db"] - numpy_loss(d["n"])) < 1e-9 for d in res["dwells"]),
      ", ".join(f"N={d['n']}: {d['window_loss_db']:.3f}" for d in res["dwells"]))
lim = res["dwells"][res["lim"]]
check("budget row belongs to the limiting dwell", abs(row(res)[0] - lim["window_loss_db"]) < 1e-9)
m = calc(dict(base, doppler_window=2.5))
check("a number overrides auto", row(m)[0] == 2.5 and "auto" not in row(m)[1]
      and abs(calc(dict(base, doppler_window=0.0))["dwells"][0]["snr_int_tgt_db"] - m["dwells"][0]["snr_int_tgt_db"] - 2.5) < 1e-9)
one = calc(base, n=1)
check("N = 1: not applied", row(one)[0] == 0.0 and "not applied" in row(one)[1])
for bad in (dict(base, doppler_window=-1.0), dict(base, straddle=None)):
    try:
        calc(bad)
        check("bad loss rejected", False)
    except (ValueError, TypeError):
        check("bad loss rejected", True)

# GUI: field, recalculation when N changes, override, sweep
got = {}
orig_eval, orig_draw = R.evaluate, R.draw_chain


def spy_eval(inp, tables):
    got["inp"], got["tables"] = inp, tables
    got["res"] = orig_eval(inp, tables)
    return got["res"]


R.evaluate = spy_eval
errors = []
root = R.build_gui()
root.report_callback_exception = lambda *a: errors.append(repr(a[1]))
root.deiconify()
root.geometry("1280x700")


def walk(w, out):
    out.append(w)
    for c in w.winfo_children():
        walk(c, out)
    return out


def pump(n=30):
    for _ in range(n):
        root.update()
        root.after(40)


pump(10)
lab = [w for w in walk(root, []) if isinstance(w, ttk.Label) and str(w.cget("text")) == "Doppler window loss (dB)"][0]
entry = [w for w in lab.master.grid_slaves(row=int(lab.grid_info()["row"])) if w.winfo_class() == "TEntry"][0]
check("GUI field shows auto", entry.get() == "auto", entry.get())


def setv(v):
    root.setvar(str(entry.cget("textvariable")), v)
    root.event_generate("<Return>", when="now")
    pump()


setv("auto")
d = got["res"]["dwells"][got["res"]["lim"]]
check("GUI auto: loss of the current N", abs(d["window_loss_db"] - numpy_loss(d["n"])) < 1e-9, f"N={d['n']}, {d['window_loss_db']:.3f}")
combos = [w for w in walk(root, []) if isinstance(w, ttk.Combobox) and "Hamming" in str(w.cget("values"))]
check("two selectors (Receiver, Doppler tab) share one variable",
      len(combos) == 2 and len({str(c.cget("textvariable")) for c in combos}) == 1)
check("GUI default window", combos[0].get() == "Blackman-Harris", combos[0].get())
before = got["res"]["dwells"][0]["snr_int_tgt_db"]
for name in ("Hamming", "Rectangular", "Hann", "Blackman"):
    root.setvar(str(combos[0].cget("textvariable")), name)
    pump()
    r_ = got["res"]
    sim = R.simulate_doppler(r_, name)
    check(f"GUI {name}: recalculated; SNR, chain and Doppler tab agree",
          r_["chain"].window == name and abs(row(r_)[0] - numpy_loss(32, name)) < 1e-9
          and abs(sim["pl_db"] - row(r_)[0]) < 1e-9
          and abs((r_["dwells"][0]["snr_int_tgt_db"] - before) - (numpy_loss(32) - numpy_loss(32, name))) < 0.35,
          f"loss {row(r_)[0]:.2f}, SNR change {r_['dwells'][0]['snr_int_tgt_db'] - before:+.2f} dB")
root.setvar(str(combos[0].cget("textvariable")), "Blackman-Harris")
pump()
sweep = R.run_sweep(got["inp"], got["tables"], "n", [8, 64])
check("parameter sweep over N works with auto", all(not p["error"] for p in sweep), str([p["error"] for p in sweep]))
setv("2")
check("GUI number overrides", abs(row(got["res"])[0] - 2.0) < 1e-9)
setv("")
check("GUI empty field means auto", "auto" in row(got["res"])[1])
setv("auto")
text = "".join(w.get("1.0", "end") for w in walk(root, []) if w.winfo_class() == "Text" and w.winfo_toplevel() is root)
check("result text shows the auto value with N", "auto: Blackman-Harris, N = " in text)
check("no callback errors", not errors, str(errors[:2]))
root.destroy()
print("\nFAILS:", fails)
sys.exit(1 if fails else 0)
