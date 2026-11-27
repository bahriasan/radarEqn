from pathlib import Path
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


def check(name, ok, detail=""):
    global fails
    fails += 0 if ok else 1
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))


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


def frame(title_start):
    for w in walk(root, []):
        if isinstance(w, ttk.LabelFrame) and str(w.cget("text")).startswith(title_start):
            return w


hv = frame("2. HV supply")
subs = [str(c.cget("text")) for c in hv.winfo_children() if isinstance(c, ttk.LabelFrame)]
print("HV sub-frames:", subs)
check("modulator type is not in the HV section", not any(
    isinstance(w, ttk.Label) and str(w.cget("text")) == "Modulator type" for w in walk(hv, [])))
mod = frame("3. Modulator")
check("modulator type is in the Modulator section", any(
    isinstance(w, ttk.Label) and str(w.cget("text")) == "Modulator type" for w in walk(mod, [])))


def toplevels():
    return [w for w in walk(root, []) if isinstance(w, tk.Toplevel)]


def hover(widget, label):
    before = len(toplevels())
    widget.event_generate("<Enter>")
    for _ in range(14):
        root.update()
        root.after(50)
    shown = len(toplevels()) - before
    text = ""
    if shown:
        for t in toplevels()[before:]:
            text = _popup_text(t)
    widget.event_generate("<Leave>")
    _after_leave()
    gone = len(toplevels()) == before
    check(f"pop-up shows and closes: {label}", bool(shown) and bool(text) and gone, repr(text[:60]))


per = [c for c in hv.winfo_children() if isinstance(c, ttk.LabelFrame)][0]
labels = [w for w in per.winfo_children() if isinstance(w, ttk.Label)]
hover([w for w in labels if str(w.cget("text")) == "ripple (%)"][0], "header ripple (%)")
hover([w for w in labels if str(w.cget("text")) == "freq. (Hz)"][0], "header freq")
ents = [w for w in per.winfo_children() if w.winfo_class() == "TEntry"]
hover(ents[0], "entry ripple row 1")
hover([w for w in walk(hv, []) if isinstance(w, ttk.Label) and "Charge-to-charge" in str(w.cget("text"))][0],
      "label charge-to-charge")
hover([w for w in walk(mod, []) if isinstance(w, ttk.Label) and str(w.cget("text")) == "Modulator type"][0],
      "label modulator type")
tm = frame("1. Timer")
hover([w for w in walk(tm, []) if isinstance(w, ttk.Label) and "Trigger jitter" in str(w.cget("text"))][0],
      "label trigger jitter")
long_notes = [str(w.cget("text"))[:40] for w in walk(hv, [])
              if isinstance(w, ttk.Label) and len(str(w.cget("text"))) > 60]
check("no long grey notes left in the HV section", not long_notes, str(long_notes))
root.destroy()
print("FAILS:", fails)
sys.exit(1 if fails else 0)
