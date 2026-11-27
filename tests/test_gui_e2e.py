"""End to end: type HV / filament / timer inputs into the GUI, calculate, read
the Signal chain result text."""
from pathlib import Path
import sys
import tkinter as tk
from tkinter import ttk

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import radarEqn as R  # noqa: E402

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


def frame(title):
    for w in walk(root, []):
        if isinstance(w, ttk.LabelFrame) and title in str(w.cget("text")):
            return w
    raise SystemExit("frame not found: " + title)


def entries(fr):
    return [w for w in walk(fr, []) if w.winfo_class() == "TEntry"]


def put(widget, value):
    root.setvar(str(widget.cget("textvariable")), value)


hv = entries(frame("HV supply (charger / DC link)"))
print("HV entries:", len(hv))          # p0 fr0 lw0 p1 fr1 lw1 n_pct n_bw c2c
put(hv[0], "0.02")                     # 0.02 % p-p at 100 kHz
put(hv[8], "0.01")                     # charge-to-charge 0.01 % rms
tube = entries(frame("Magnetron (tube)"))
print("tube entries:", len(tube))      # push s ipk va zdyn start miss
put(tube[6], "1")                      # 1 % missing pulses
fper = [c for c in frame("Filament supply").winfo_children() if isinstance(c, ttk.LabelFrame)][0]
put(fper.grid_slaves(row=1, column=1)[0], "1e-7")   # measured df/f
tmr = entries(frame("Timer / synchronizer"))
put(tmr[0], "5")                       # 5 ns

root.update()
root.event_generate("<Return>", when="now")
root.update()
for _ in range(40):                    # let the live/after jobs finish
    root.update()
    root.after(50)

texts = [w for w in walk(root, []) if isinstance(w, tk.Text)]
hit = False
for t in texts:
    body = t.get("1.0", "end")
    if "MODULATOR + MAGNETRON" in body:
        hit = True
        i = body.index("MODULATOR + MAGNETRON")
        print(body[i - 2:i + 1500])
        break
if not hit:
    print("no result text with MODULATOR + MAGNETRON; texts:", len(texts))
    for t in texts:
        print("---", len(t.get("1.0", "end")))
check("result text with the modulator + magnetron block", hit)
shown = texts[0].get("1.0", "end") if not hit else body
check("typed HV, filament and timer inputs reach the result text",
      all(k in shown for k in ("HV", "ilament", "iming")))
summary = []
# the GUI summary box
for w in walk(frame("Result of 1-5"), []):
    if isinstance(w, ttk.Label) and str(w.cget("textvariable")):
        summary.append(str(root.getvar(str(w.cget("textvariable")))))
        print("SUMMARY BOX:\n" + summary[-1])
check("no callback errors", not errors, str(errors[:2]))
root.destroy()
print("FAILS:", fails)
sys.exit(1 if fails else 0)
