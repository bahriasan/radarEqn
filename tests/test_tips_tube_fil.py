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


def tops():
    return [w for w in walk(root, []) if isinstance(w, tk.Toplevel)]


def hover(widget):
    before = len(tops())
    widget.event_generate("<Enter>")
    for _ in range(14):
        root.update()
        root.after(50)
    now = tops()
    text = ""
    if len(now) > before:
        text = _popup_text(now[-1])
    widget.event_generate("<Leave>")
    _after_leave()
    return text, len(tops()) == before


def frame(start):
    return [w for w in walk(root, []) if isinstance(w, ttk.LabelFrame)
            and str(w.cget("text")).startswith(start)][0]


for title, count in (("5. Magnetron", 7), ("Result of 1-5", 1)):   # filament: test_filament.py
    f = frame(title)
    if title.startswith("Result"):
        targets = [w for w in f.winfo_children() if isinstance(w, ttk.Label)]
    else:
        targets = [w for w in f.winfo_children() if w.winfo_class() == "TEntry"]
    ok = 0
    for w in targets:
        text, closed = hover(w)
        ok += bool(text) and closed
    gray = [w for w in walk(f, []) if isinstance(w, ttk.Label)
            and str(w.cget("foreground")) == "gray45" and str(w.cget("text"))]
    good = ok == count == len(targets) and not gray
    fails += 0 if good else 1
    print(("PASS " if good else "FAIL ") + f"{title}: {ok}/{count} popups, gray texts left: {len(gray)}")
root.destroy()
print("FAILS:", fails)
sys.exit(1 if fails else 0)
