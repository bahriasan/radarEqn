"""Other ripple, % only in HV / modulator, result boxes."""
from pathlib import Path
import copy
import gc
import math
import sys
import tkinter as tk
from tkinter import ttk

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import radarEqn as R  # noqa: E402

OUT = str(Path(__file__).resolve().parent / "output")
Path(OUT).mkdir(exist_ok=True)
fails = 0


def check(name, ok, detail=""):
    global fails
    fails += 0 if ok else 1
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))


def close(a, b, tol=6e-3):
    return abs(a - b) <= tol * max(abs(b), 1e-12)


f0, pw = 34e9, 25e-6
# ---- model: the user's mixed example, now through "other"
tube = dict(R.TUBE_DEFAULT)
hv = copy.deepcopy(R.HV_DEFAULT)
hv["ripples"][0].update(pct=0.02, kind="pp")
fil = copy.deepcopy(R.FIL_DEFAULT)
fil["ripples"][0]["dff"] = 1e-7
oth = copy.deepcopy(R.OTHER_DEFAULT)
for S, want_hv, want_tot in ((1.0, 2828.4, 17230), (10.0, 282.84, 17003)):
    sp = R.modulator_derive(copy.deepcopy(R.MOD_DEFAULT), dict(tube, stab_s=S), hv, fil, None, oth)
    own = R.source_contributions(sp, f0, pw)
    tot = R.result_summary(sp, f0, pw)
    check(f"S={S:g}: HV follows S, other and filament do not",
          close(own["hv"]["f_rms_hz"], want_hv) and close(own["other"]["f_rms_hz"], 16829) and close(own["filament"]["f_rms_hz"], 2404),
          f"hv {own['hv']['f_rms_hz']:.0f}, other {own['other']['f_rms_hz']:.0f}, fil {own['filament']['f_rms_hz']:.0f}")
    rss = math.sqrt(sum(c["f_rms_hz"] ** 2 for c in own.values()))
    check(f"S={S:g}: total rms = power sum of the four sources", close(tot["f_rms_hz"], want_tot) and abs(rss - tot["f_rms_hz"]) < 1e-6, f"{tot['f_rms_hz']:.0f} Hz")
    peaks = sum(c["peak_hz"] or 0 for c in own.values())
    check(f"S={S:g}: total peak = sum of periodic peaks", abs(peaks - tot["peak_hz"]) < 1e-6 and not tot["random"], f"{tot['peak_hz']:.0f} Hz")
check("modulator default ripple is empty", R.source_contributions(sp, f0, pw)["modulator"]["f_rms_hz"] == 0)
base = R.modulator_derive(copy.deepcopy(R.MOD_DEFAULT), tube, None, None, None, copy.deepcopy(R.OTHER_DEFAULT))
rows = R.mag_ripple_rows(base, f0)
check("default result unchanged: one row 7e-7 peak at 100 kHz", len(rows) == 1 and close(rows[0][0], 23800, 1e-9) and rows[0][1] == 100e3)
o2 = copy.deepcopy(R.OTHER_DEFAULT)
o2["noise"].update(dff=2e-7, bw_hz=3e3)
r = R.result_summary(R.modulator_derive(copy.deepcopy(R.MOD_DEFAULT), tube, other=o2), f0, pw)
check("random part: in rms, not in peak, flagged", r["random"] and close(r["peak_hz"], 23800, 1e-9) and close(r["f_rms_hz"], math.hypot(23800 / 2 ** 0.5, 6800), 1e-9))

# ---- GUI
errors = []
root = R.build_gui()
root.report_callback_exception = lambda *a: errors.append(repr(a[1]))
root.deiconify()
root.geometry("1280x700")


def pump(n=20):
    for _ in range(n):
        root.update()
        root.after(40)


def walk(w, out):
    out.append(w)
    for c in w.winfo_children():
        walk(c, out)
    return out


def frame(start, inside=None):
    return [w for w in walk(inside or root, []) if isinstance(w, ttk.LabelFrame) and str(w.cget("text")).startswith(start)][0]


def at(f, r, c):
    return f.grid_slaves(row=r, column=c)[0]


def get(w):
    return str(root.getvar(str(w.cget("textvariable"))))


def put(w, v):
    root.setvar(str(w.cget("textvariable")), v)
    pump(3)


def labels(f):
    return [str(w.cget("text")) for w in walk(f, []) if isinstance(w, ttk.Label)]


pump()
hvf, modf, tubef, filf, resf = (frame(t) for t in ("2. HV supply", "3. Modulator", "5. Magnetron", "4. Filament", "Result of 1-5"))
check("no df/f in HV and modulator", not any("df/f" in t for t in labels(hvf) + labels(modf)))
check("filament keeps df/f and kHz", "df/f" in labels(filf) and "df (kHz)" in labels(filf))
othf = frame("Other ripple", tubef)
subs = [str(c.cget("text")) for c in othf.winfo_children() if isinstance(c, ttk.LabelFrame)]
check("Other ripple under the magnetron: periodic + random", subs == ["Periodic ripple", "Random ripple"], str(subs))
oper, ornd = [c for c in othf.winfo_children() if isinstance(c, ttk.LabelFrame)]
check("default 7e-7 peak 100 kHz in Other ripple", (get(at(oper, 1, 1)), get(at(oper, 1, 2)), get(at(oper, 1, 3))) == ("7e-07", "peak", "100000"))
check("modulator ripple rows start at 0", all(get(at(frame("Periodic ripple", modf), i, 1)) == "0" for i in (1, 2, 3)))

freq = frame("Frequency deviation", resf)
heads = [get_ for get_ in (str(at(freq, 0, c).cget("text")) for c in range(1, 5))]
check("result columns", heads == ["df/f rms", "df/f peak", "kHz rms", "kHz peak"], str(heads))
names = {str(at(freq, r, 0).cget("text")): r for r in range(1, 6)}
check("result rows", list(names) == ["HV", "Modulator", "Filament", "Other", "TOTAL"], str(list(names)))
boxes = [w for w in walk(resf, []) if w.winfo_class() == "TEntry"]
check("all result boxes are read only", len(boxes) == 25 and all("readonly" in str(w.cget("state")) for w in boxes), str(len(boxes)))


def row(name):
    return [get(at(freq, names[name], c)) for c in range(1, 5)]


check("default results", row("Other") == ["4.95e-07", "7e-07", "16.8", "23.8"] and row("TOTAL") == row("Other") and row("HV") == ["0", "0", "0", "0"], str(row("TOTAL")))
put(at(frame("Periodic ripple", hvf), 1, 1), "0.02")
meas = frame("Periodic ripple", filf)
put(at(meas, 1, 1), "1e-7")
check("mixed inputs in the result boxes", row("HV")[2] == "2.83" and row("Filament")[2] == "2.4" and row("Other")[2] == "16.8" and row("TOTAL")[2] == "17.2", f"HV {row('HV')} TOTAL {row('TOTAL')}")
check("total peak is the sum of the periodic peaks", row("TOTAL")[3] == "31.2", row("TOTAL")[3])
tube_entries = [at(tubef, r, 1) for r in range(7)]
put(tube_entries[1], "10")
check("S = 10 in the GUI changes only HV", row("HV")[2] == "0.283" and row("Other")[2] == "16.8" and row("TOTAL")[2] == "17", f"{row('HV')[2]} {row('TOTAL')[2]}")
put(tube_entries[1], "1")
put(at(ornd, 0, 1), "2e-7")
check("random part marks the peak with *", row("Other")[1].endswith("*") and row("TOTAL")[3].endswith("*") and not row("HV")[1].endswith("*"), str(row("Other")))
put(at(ornd, 0, 1), "0")
put(at(tubef, 6, 1), "1")
ores = frame("Amplitude", resf)
vals = [get(at(ores, r, 1)) for r in range(5)]
check("amplitude, phase, timing, range, missing boxes", vals[4] == "0.0873" and vals[0] == "0" and float(vals[1]) > 0, str(vals))
det = [w for w in resf.winfo_children() if isinstance(w, ttk.Label)][0]
check("chain details in the info pop-up", all(k in det.tooltip.text for k in ("HV ripple 1", "Filament ripple 1", "Other ripple 1")), det.tooltip.text[:80].replace("\n", " | "))
put(at(frame("Periodic ripple", hvf), 1, 1), "x")
check("invalid input shows '-' in the results", row("TOTAL") == ["-"] * 4, str(row("TOTAL")))
put(at(frame("Periodic ripple", hvf), 1, 1), "0.02")
left = frame("Radar").master
check("left menu still narrow", left.winfo_reqwidth() <= 385, f"{left.winfo_reqwidth()} px")
cut = [w for w in walk(left, []) if w.winfo_ismapped() and w.winfo_class() in ("TEntry", "TCombobox", "TLabel", "TCheckbutton")
       and w.winfo_width() < w.winfo_reqwidth() - 3]
check("nothing squeezed", not cut, str(len(cut)))

root.event_generate("<Return>", when="now")
pump(30)
body = "".join(w.get("1.0", "end") for w in walk(root, []) if isinstance(w, tk.Text) and w.winfo_toplevel() is root)
check("result text lists the other ripple", "Other ripple 1 (100000 Hz)" in body)
nb = [w for w in walk(root, []) if isinstance(w, ttk.Notebook)][0]
nb.select(0)
pump(60)
import matplotlib.figure as mf  # noqa: E402

for f in [o for o in gc.get_objects() if isinstance(o, mf.Figure)]:
    if any("phase noise of every block" in a.get_title() for a in f.axes):
        texts = " ".join(t.get_text() for t in f.axes[0].texts)
        check("chain drawing: magnetron shows other and TOTAL", "other df/f 4.9e-07 rms, 7e-07 peak" in texts and "TOTAL freq 17.2 kHz rms, 31.2 peak" in texts)
        f.savefig(OUT + "/chain_screen.png", dpi=f.dpi)
        break
else:
    check("chain figure", False)
check("no callback errors", not errors, str(errors[:2]))
root.destroy()
print("\nFAILS:", fails)
sys.exit(1 if fails else 0)
