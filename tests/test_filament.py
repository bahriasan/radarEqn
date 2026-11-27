from pathlib import Path
import copy
import gc
import sys
import tkinter as tk
from tkinter import ttk

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import radarEqn as R  # noqa: E402

# The real mouse must not decide the result: the tests send the Enter / Leave
# events themselves, so for them the pointer is never resting on a pop-up.
REAL_POINTER_ON_TIP = R.ToolTip._pointer_on_tip
R.ToolTip._pointer_on_tip = lambda self: False

fails = 0
OUT = str(Path(__file__).resolve().parent / "output")
Path(OUT).mkdir(exist_ok=True)


def check(name, ok, detail=""):
    global fails
    fails += 0 if ok else 1
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))


# ---- model
mod, tube = copy.deepcopy(R.MOD_DEFAULT), dict(R.TUBE_DEFAULT)
hv, tm = copy.deepcopy(R.HV_DEFAULT), dict(R.TIMER_DEFAULT)
base = R.modulator_derive(mod, tube, hv, copy.deepcopy(R.FIL_DEFAULT), tm)
none = R.modulator_derive(mod, tube, hv, None, tm)
check("default filament adds nothing", base["mag_ripples"] == none["mag_ripples"] and base["mag_noise"] == none["mag_noise"])
f0 = 34e9
for kind, want in (("peak", 1.0), ("pp", 0.5), ("rms", 2 ** 0.5)):
    fil = copy.deepcopy(R.FIL_DEFAULT)
    fil["ripples"][1].update(dff=1e-7, kind=kind)
    d = R.modulator_derive(mod, tube, hv, fil, tm)
    a, fr = R.mag_ripple_rows(d, f0)[-1][:2]
    check(f"periodic 1e-7 {kind} -> peak {1e-7 * want * f0:.1f} Hz at 100 Hz",
          abs(a - 1e-7 * want * f0) < 1e-6 and fr == 100.0, f"{a:.3f} Hz")
fil = copy.deepcopy(R.FIL_DEFAULT)
fil["noise"].update(dff=2e-7, bw_hz=3e3)
d = R.modulator_derive(mod, tube, hv, fil, tm)
nz = R.mag_noise_rows(d, f0)
check("random 2e-7 rms -> 6.8 kHz rms, B 3 kHz", any(abs(sg - 6800) < 1e-6 and b == 3e3 for sg, b in nz), str(nz))
check("filament adds no amplitude", d["mod_amp_sigma"] == none["mod_amp_sigma"])
fil["ripples"][0]["dff"] = 1e-7
d = R.modulator_derive(mod, tube, hv, fil, tm)
own = R.source_contributions(d, f0, 25e-6)["filament"]["f_rms_hz"]
check("periodic + random add in power", abs(own - (3400 ** 2 / 2 + 6800 ** 2) ** 0.5) < 1e-6, f"{own:.1f} Hz")

# ---- GUI
root = R.build_gui()
root.deiconify()
root.update()



def _popup_text(top):
    for c in top.winfo_children():
        if isinstance(c, tk.Text):
            return c.get("1.0", "end-1c")
    return ""


def _after_leave():
    for _ in range(14):
        root.update()
        root.after(50)


def walk(w, out):
    out.append(w)
    for c in w.winfo_children():
        walk(c, out)
    return out


def frame(start):
    return [w for w in walk(root, []) if isinstance(w, ttk.LabelFrame) and str(w.cget("text")).startswith(start)][0]


def at(f, r, c):
    return f.grid_slaves(row=r, column=c)[0]


def put(w, v):
    root.setvar(str(w.cget("textvariable")), v)
    root.update()


def get(w):
    return str(root.getvar(str(w.cget("textvariable"))))


def disabled(w):
    return w.instate(["disabled"])


fil_f = frame("4. Filament")
fper, frnd = [c for c in fil_f.winfo_children() if isinstance(c, ttk.LabelFrame)]
check("sub-frames", [str(fper.cget("text")), str(frnd.cget("text"))] == ["Periodic ripple", "Random ripple"])
texts = " ".join(str(w.cget("text")) for w in walk(fil_f, []) if isinstance(w, ttk.Label))
check("no sensitivity / % V_f / supply left", not any(x in texts for x in ("ensitivity", "V_f", "supply", "method")), texts[:90])
radar = frame("Radar")
for w in walk(radar, []):
    if isinstance(w, ttk.Label) and str(w.cget("text")).lower().startswith("frequency"):
        freq_e = w.master.grid_slaves(row=int(w.grid_info()["row"]), column=1)[0]
f0 = float(get(freq_e)) * 1e9
for fr_, row, name in ((fper, 1, "periodic 1"), (fper, 2, "periodic 2"), (frnd, 0, "random")):
    a, b = at(fr_, row, 1), at(fr_, row, 2)       # df/f, kHz
    zero = get(a) == "0" and get(b) == "0"
    put(a, "1e-7")
    ok = abs(float(get(b)) - 1e-7 * f0 / 1e3) < 1e-3
    put(b, "5")
    ok = ok and abs(float(get(a)) - 5e3 / f0) / (5e3 / f0) < 1e-6
    put(freq_e, str(2 * f0 / 1e9))                  # kHz master: df/f halves
    ok = ok and get(b) == "5" and abs(float(get(a)) - 2.5e3 / f0) / (2.5e3 / f0) < 1e-6
    put(a, "1e-7")                                 # df/f master: kHz doubles
    ok = ok and abs(float(get(b)) - 2e-7 * f0 / 1e3) < 1e-3
    put(freq_e, str(f0 / 1e9))
    ok = ok and get(a) == "1e-7" and abs(float(get(b)) - 1e-7 * f0 / 1e3) < 1e-3
    put(a, "0")
    check(f"{name}: df/f <-> kHz linked", zero and ok, f"{get(a)} / {get(b)} kHz")


def hover(widget):
    count = lambda: [w for w in walk(root, []) if isinstance(w, tk.Toplevel)]
    before = len(count())
    widget.event_generate("<Enter>")
    for _ in range(14):
        root.update()
        root.after(50)
    shown = len(count()) > before
    widget.event_generate("<Leave>")
    _after_leave()
    return shown


targets = [at(fper, 1, c) for c in range(1, 7)] + [at(frnd, 0, 1), at(frnd, 0, 2), at(frnd, 1, 1)]
n_ok = sum(hover(w) for w in targets)
check("pop-ups on all filament inputs", n_ok == len(targets), f"{n_ok}/{len(targets)}")


def calc():
    root.update()
    root.event_generate("<Return>", when="now")
    for _ in range(30):
        root.update()
        root.after(50)


put(at(fper, 1, 1), "1e-7")
put(at(frnd, 0, 1), "5e-8")
calc()
body = "".join(w.get("1.0", "end") for w in walk(root, []) if isinstance(w, tk.Text))
line = [l for l in body.splitlines() if "Filament" in l]
check("result text lists periodic and random filament parts",
      any("Filament ripple 1 (50 Hz)" in l for l in line) and any("Filament random ripple" in l for l in line), str(line[:2]))
nb = [w for w in walk(root, []) if isinstance(w, ttk.Notebook)][0]
nb.select(0)
for _ in range(60):
    root.update()
    root.after(50)
import matplotlib.figure as mf  # noqa: E402

for f in [o for o in gc.get_objects() if isinstance(o, mf.Figure)]:
    if any("phase noise of every block" in a.get_title() for a in f.axes):
        txt = " ".join(t.get_text() for t in f.axes[0].texts)
        check("chain drawing: filament block", "periodic rows 1" in txt and "random df/f 5e-08 rms" in txt)
        f.set_size_inches(11, 9)
        f.savefig(OUT + "/chain.png", dpi=110)
        break
else:
    check("chain figure found", False)
root.destroy()
print("\nFAILS:", fails)
sys.exit(1 if fails else 0)
