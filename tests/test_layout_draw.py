from pathlib import Path
import gc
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


errors = []
root = R.build_gui()
root.report_callback_exception = lambda *a: errors.append(repr(a[1]))
root.withdraw()
root.update()


def walk(w, out):
    out.append(w)
    for c in w.winfo_children():
        walk(c, out)
    return out


def frame(title_start):
    for w in walk(root, []):
        if isinstance(w, ttk.LabelFrame) and str(w.cget("text")).startswith(title_start):
            return w


# section order in the Transmitter box (magnetron mode)
tx = frame("Transmitter")
rows = []
for c in tx.winfo_children():
    gi = c.grid_info()
    if gi and isinstance(c, ttk.LabelFrame):
        rows.append((int(gi["row"]), str(c.cget("text")), c.winfo_ismapped()))
for r, t, m in sorted(rows):
    print(f"row {r:>2}  {t}")


numbered = [int(t.split(".")[0]) for _r, t, _m in sorted(rows) if t[:1].isdigit() and "." in t[:3]]
check("numbered signal chain sections are in order", numbered == sorted(numbered) and {1, 2, 3, 4, 5} <= set(numbered),
      str(numbered))


def entries(fr):
    return [w for w in walk(fr, []) if w.winfo_class() == "TEntry"]


def put(widget, value):
    root.setvar(str(widget.cget("textvariable")), value)


hv = entries(frame("2. HV supply"))
put(hv[0], "0.02")
put(hv[8], "0.01")
put(entries(frame("5. Magnetron"))[6], "1")
fil = entries(frame("4. Filament"))
put(fil[0], "1")
put(fil[2], "0.2")
put(entries(frame("1. Timer"))[0], "5")
root.update()
root.event_generate("<Return>", when="now")
for _ in range(40):
    root.update()
    root.after(50)

nb = [w for w in walk(root, []) if isinstance(w, ttk.Notebook)][0]
print("tabs:", [nb.tab(i, "text") for i in range(nb.index("end"))])
nb.select(0)
for _ in range(60):
    root.update()
    root.after(50)

import matplotlib.figure as mf  # noqa: E402

figs = [o for o in gc.get_objects() if isinstance(o, mf.Figure)]
print("figures:", len(figs))
done = False
for i, f in enumerate(figs):
    titles = [a.get_title() for a in f.axes]
    if any("phase noise of every block" in t for t in titles):
        f.set_size_inches(11, 9)
        f.savefig(OUT + "/chain.png", dpi=110)
        print("saved chain.png", f.axes[0].get_ylim())
        done = True
        break
print("chain figure saved:", done)
check("chain figure drawn and saved", done)
check("no callback errors", not errors, str(errors[:2]))
root.destroy()
print("FAILS:", fails)
sys.exit(1 if fails else 0)
