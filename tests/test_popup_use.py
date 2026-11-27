"""Pop-ups: stay open while used, selectable, copyable, on screen."""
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


errors = []
root = R.build_gui()
root.report_callback_exception = lambda *a: errors.append(repr(a[1]))
root.deiconify()
root.geometry("1280x700")


def pump(ms):
    for _ in range(max(1, ms // 50)):
        root.update()
        root.after(50)


def walk(w, out):
    out.append(w)
    for c in w.winfo_children():
        walk(c, out)
    return out


pump(500)
tube = [w for w in walk(root, []) if isinstance(w, ttk.LabelFrame) and str(w.cget("text")).startswith("5. Magnetron")][0]
lab = [w for w in walk(tube, []) if isinstance(w, ttk.Label) and "I_pk" in str(w.cget("text"))][0]
tip = lab.tooltip
lab.event_generate("<Enter>")
pump(700)
check("pop-up opens", tip.tip is not None)
body = tip.body
text = body.get("1.0", "end-1c")
check("long I_pk explanation", all(k in text for k in ("σ_P / P = σ_I / I_pk", "ÖRNEK", "ALAN GENLİĞİ", "VARSAYIM", "1,25", "HANGİ GİRİŞLER")))

# leaving the label and entering the pop-up keeps it open
lab.event_generate("<Leave>")
pump(150)
body.event_generate("<Enter>")
pump(1500)
check("stays open after moving into the pop-up", tip.tip is not None and tip.hide_job is None)

# select and copy
a = body.search("FORMÜL", "1.0")
body.tag_add("sel", a, f"{a} lineend")
root.clipboard_clear()
body.focus_force()
pump(200)
body.event_generate("<Control-c>")
pump(100)
clip = root.clipboard_get()
check("Ctrl+C copies the selection", clip == "FORMÜL:  σ_P / P = σ_I / I_pk", repr(clip))
tip.copy(everything=True)
check("copy all", root.clipboard_get() == tip.text)
check("right-click menu has copy entries",
      [tip.menu.entrycget(i, "label") for i in range(tip.menu.index("end") + 1)] == ["Seçimi kopyala", "Tümünü kopyala"])

# mouse drag selects text in the read-only box
body.tag_remove("sel", "1.0", "end")
x0, y0, _w, h = body.bbox("1.0")
body.event_generate("<ButtonPress-1>", x=x0 + 1, y=y0 + h // 2)
pump(100)
check("while the button is held the pop-up is marked in use", tip.pressed)
body.event_generate("<B1-Motion>", x=x0 + 160, y=y0 + h // 2, state=0x100)
body.event_generate("<ButtonRelease-1>", x=x0 + 160, y=y0 + h // 2)
pump(150)
sel = body.get("sel.first", "sel.last") if body.tag_ranges("sel") else ""
check("mouse drag selects text", len(sel) > 5, repr(sel[:40]))
check("text is read only", str(body.cget("state")) == "disabled")

# on screen, scrollable when long
tw = tip.tip
x, y, w, h = tw.winfo_rootx(), tw.winfo_rooty(), tw.winfo_width(), tw.winfo_height()
check("pop-up lies on the screen", x >= 0 and y >= 0 and x + w <= root.winfo_screenwidth() and y + h <= root.winfo_screenheight(),
      f"{x},{y} {w}x{h} on {root.winfo_screenwidth()}x{root.winfo_screenheight()}")
before = body.yview()
body.event_generate("<MouseWheel>", delta=-120, x=10, y=10)
pump(100)
check("wheel scrolls the pop-up when it is longer than the box", before == (0.0, 1.0) or body.yview()[0] > before[0], f"{before} -> {body.yview()}")

# the program's own pointer test (it decides whether the pop-up is in use),
# with a pointer position given by the test
box = tip.tip
root.update()
cx = body.winfo_rootx() + body.winfo_width() // 2
cy = body.winfo_rooty() + body.winfo_height() // 2


def containing(x, y):          # no screen stacking: other windows may be on top
    inside = (box.winfo_rootx() <= x < box.winfo_rootx() + box.winfo_width()
              and box.winfo_rooty() <= y < box.winfo_rooty() + box.winfo_height())
    return body if inside else root


box.winfo_containing = containing
box.winfo_pointerxy = lambda: (cx, cy)
check("pointer over the pop-up counts as in use", REAL_POINTER_ON_TIP(tip), f"{cx},{cy}")
box.winfo_pointerxy = lambda: (root.winfo_rootx() + root.winfo_width() - 5, root.winfo_rooty() + 5)
check("pointer elsewhere does not", not REAL_POINTER_ON_TIP(tip))
del box.winfo_pointerxy, box.winfo_containing

# leaving the pop-up closes it
body.event_generate("<Leave>")
pump(900)
check("closes after the pointer leaves it", tip.tip is None)

# only one pop-up at a time, a click on the widget closes it
vl = [w for w in walk(tube, []) if isinstance(w, ttk.Label) and "V_a" in str(w.cget("text"))][0]
lab.event_generate("<Enter>")
pump(600)
vl.event_generate("<Enter>")
pump(600)
tops = [w for w in walk(root, []) if isinstance(w, tk.Toplevel)]
check("one pop-up at a time", len(tops) == 1 and vl.tooltip.tip is not None and lab.tooltip.tip is None, str(len(tops)))
vl.event_generate("<ButtonPress-1>", x=2, y=2)
pump(100)
check("click on the widget closes it", vl.tooltip.tip is None)

# every pop-up of the left menu opens on screen
tips = [w.tooltip for w in walk(root, []) if hasattr(w, "tooltip")]
bad = []
for t in tips:
    t._show()
    root.update_idletasks()
    if t.tip is None:
        bad.append(("none", t.text[:30]))
        continue
    tw = t.tip
    tw.update_idletasks()
    if tw.winfo_rootx() < 0 or tw.winfo_rootx() + tw.winfo_width() > root.winfo_screenwidth() or tw.winfo_height() > root.winfo_screenheight():
        bad.append((tw.winfo_rootx(), tw.winfo_width(), tw.winfo_height(), t.text[:30]))
    t._close()
check(f"all {len(tips)} pop-ups open within the screen", not bad, str(bad[:3]))
check("no callback errors", not errors, str(errors[:2]))
root.destroy()
print("\nFAILS:", fails)
sys.exit(1 if fails else 0)
