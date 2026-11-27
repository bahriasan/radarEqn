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
root.geometry("1280x700")
for _ in range(10):
    root.update()
    root.after(60)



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


nb = [w for w in walk(root, []) if isinstance(w, ttk.Notebook)][0]
radar = [w for w in walk(root, []) if isinstance(w, ttk.LabelFrame) and str(w.cget("text")) == "Radar"][0]
left = radar.master
canvas = left.master
check("left menu narrow", left.winfo_reqwidth() <= 380, f"{left.winfo_reqwidth()} px (was 633)")
check("right side gets the rest", nb.winfo_width() >= 1280 - canvas.winfo_width() - 80,
      f"notebook {nb.winfo_width()} px, left canvas {canvas.winfo_width()} px, window {root.winfo_width()} px")
gray = [w for w in walk(left, []) if isinstance(w, ttk.Label) and str(w.cget("foreground")) == "gray45"
        and w.winfo_manager() and str(w.cget("text")) not in ("\u24d8",) + R.NOTE_KEEP]
check("no grey notes shown in the left menu", not gray, str([str(w.cget("text"))[:30] for w in gray][:4]))


def clipped():
    out = []
    for w in walk(left, []):
        if w.winfo_ismapped() and w.winfo_class() in ("TEntry", "TCombobox", "TLabel", "TCheckbutton", "TButton"):
            right = w.winfo_rootx() + w.winfo_width()
            if right > canvas.winfo_rootx() + canvas.winfo_width() + 1 or w.winfo_width() < w.winfo_reqwidth() - 3:
                text = str(w.cget("text"))[:30] if w.winfo_class() in ("TLabel", "TCheckbutton", "TButton") else ""
                out.append((w.winfo_class(), w.winfo_width(), w.winfo_reqwidth(), text))
    return out


bad = clipped()
check("no widget cut off or squeezed in the left menu", not bad, f"{len(bad)}: {bad[:8]}")


def hover(widget):
    tops = lambda: [w for w in walk(root, []) if isinstance(w, tk.Toplevel)]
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
    return text


# a typical-value note of a loss row now opens from the row
losses = [w for w in walk(left, []) if isinstance(w, ttk.LabelFrame) and str(w.cget("text")).startswith("Losses")][0]
entry0 = [w for w in losses.grid_slaves(row=0) if w.winfo_class() == "TEntry"][0]
check("loss row pop-up shows the typical value", "typ. 0.5-2" in hover(entry0))
lab0 = [w for w in losses.grid_slaves(row=5) if isinstance(w, ttk.Label) and w.winfo_ismapped()][0]
check("loss label pop-up (Hamming note)", "Hamming" in hover(lab0), str(lab0.cget("text")))
info = [w for w in walk(left, []) if isinstance(w, ttk.Label) and str(w.cget("text")) == "\u24d8" and w.winfo_ismapped()]
check("stand-alone notes became info signs with pop-ups", len(info) >= 1 and all(hover(w) for w in info), f"{len(info)} signs")
timer = [w for w in walk(left, []) if isinstance(w, ttk.LabelFrame) and str(w.cget("text")).startswith("1. Timer")][0]
t = hover([w for w in timer.winfo_children() if w.winfo_class() == "TEntry"][0])
check("detailed pop-ups are kept (timer)", "Timer t = 0" in t and "adds to switch" not in t)
root.destroy()
print("\nFAILS:", fails)
sys.exit(1 if fails else 0)
