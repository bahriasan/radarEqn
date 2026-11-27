"""Per-block contributions of the chain drawing: values and power sum."""
from pathlib import Path
import copy
import gc
import math
import sys
import tkinter as tk
from tkinter import ttk

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import radarEqn as R  # noqa: E402

fails = 0
OUT = str(Path(__file__).resolve().parent / "output")
Path(OUT).mkdir(exist_ok=True)


def check(name, ok, detail=""):
    global fails
    fails += 0 if ok else 1
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))


f0, pw = 34e9, 25e-6
for topo in ("direct", "pfn"):
    mod, tube = copy.deepcopy(R.MOD_DEFAULT), dict(R.TUBE_DEFAULT, start_jitter_ns=2.0, miss_pct=1.0)
    mod.update(p2p_pct=0.01, droop_pct=0.005, trig_ns=4.0)
    mod["noise"].update(pct=0.003)
    hv = copy.deepcopy(R.HV_DEFAULT)
    hv.update(topology=topo, c2c_pct=0.01)
    hv["ripples"][0].update(pct=0.02, kind="pp")
    hv["noise"].update(pct=0.004)
    fil = copy.deepcopy(R.FIL_DEFAULT)
    fil["ripples"][0]["dff"] = 1e-7
    sp = R.modulator_derive(mod, tube, hv, fil, {"jitter_ns": 3.0})
    own = R.source_contributions(sp, f0, pw)
    tot = R.modulator_summary(sp, f0, pw)
    for key, label in (("f_rms_hz", "frequency"), ("amp_power_pct", "amplitude")):
        rss = math.sqrt(sum(c[key] ** 2 for c in own.values()))
        check(f"{topo}: {label} parts add in power to the total", abs(rss - tot[key]) < 1e-9 * max(tot[key], 1),
              f"{rss:.6g} vs {tot[key]:.6g}; " + ", ".join(f"{k} {c[key]:.4g}" for k, c in own.items()))
    t = math.sqrt(own["modulator"]["timing_ns"] ** 2 + 3 ** 2 + 2 ** 2)
    check(f"{topo}: timing = switch + timer + tube start in power", abs(t - tot["timing_ns"]) < 1e-9)
    check(f"{topo}: filament own = 1e-7 peak", abs(own["filament"]["df_f"] - 1e-7 / math.sqrt(2)) < 1e-15)

# GUI drawing
root = R.build_gui()
root.deiconify()
root.update()


def walk(w, out):
    out.append(w)
    for c in w.winfo_children():
        walk(c, out)
    return out


def frame(start):
    return [w for w in walk(root, []) if isinstance(w, ttk.LabelFrame) and str(w.cget("text")).startswith(start)][0]


def put(w, v):
    root.setvar(str(w.cget("textvariable")), v)
    root.update()


hvf = frame("2. HV supply")
hper, hrnd, hc2c = [c for c in hvf.winfo_children() if isinstance(c, ttk.LabelFrame)]
put(hper.grid_slaves(row=1, column=1)[0], "0.02")
put(hc2c.grid_slaves(row=0, column=1)[0], "0.01")
fper = [c for c in frame("4. Filament").winfo_children() if isinstance(c, ttk.LabelFrame)][0]
put(fper.grid_slaves(row=1, column=1)[0], "1e-7")
root.event_generate("<Return>", when="now")
for _ in range(30):
    root.update()
    root.after(50)
nb = [w for w in walk(root, []) if isinstance(w, ttk.Notebook)][0]
nb.select(0)
for _ in range(60):
    root.update()
    root.after(50)
import matplotlib.figure as mf  # noqa: E402

for f in [o for o in gc.get_objects() if isinstance(o, mf.Figure)]:
    if any("phase noise of every block" in a.get_title() for a in f.axes):
        texts = [t.get_text() for t in f.axes[0].texts]
        own_blocks = [t for t in texts if t.startswith("own freq") or "\nown freq" in t]
        total = [t for t in texts if "TOTAL freq" in t]
        check("three blocks show their own frequency part", len(own_blocks) == 3, str(len(own_blocks)))
        check("magnetron block shows the totals", len(total) == 1 and "TOTAL amp" in total[0] and "timing" in total[0])
        f.set_size_inches(11, 9)
        f.savefig(OUT + "/chain.png", dpi=110)
        break
else:
    check("chain figure found", False)
root.destroy()
print("\nFAILS:", fails)
sys.exit(1 if fails else 0)
