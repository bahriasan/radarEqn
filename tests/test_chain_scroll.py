"""Signal chain tab: scrollable, readable figure at a 1280 px window."""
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


def pump(n=40):
    for _ in range(n):
        root.update()
        root.after(40)


root = R.build_gui()
root.deiconify()
root.geometry("1280x700")


def walk(w, out):
    out.append(w)
    for c in w.winfo_children():
        walk(c, out)
    return out


pump(10)
nb = [w for w in walk(root, []) if isinstance(w, ttk.Notebook)][0]
nb.select(0)
pump(60)
import matplotlib.figure as mf  # noqa: E402

fig = [f for f in [o for o in gc.get_objects() if isinstance(o, mf.Figure)]
       if any("phase noise of every block" in a.get_title() for a in f.axes)][0]
w_px, h_px = fig.get_size_inches() * fig.dpi
scale = fig.canvas.get_tk_widget()
sc = scale.master
check("figure keeps the readable height", h_px >= R.CHAIN_HEIGHT_PX - 5, f"figure {w_px:.0f} x {h_px:.0f} px, view {sc.winfo_width()} x {sc.winfo_height()} px")
check("figure width follows the tab (no sideways scroll at 1280 px)", abs(w_px - max(sc.winfo_width(), R.CHAIN_MIN_WIDTH_PX)) < 8)
y0 = sc.yview()
check("vertical scroll range exists", y0[1] - y0[0] < 0.8, str(y0))
scale.event_generate("<MouseWheel>", delta=-120, x=100, y=100)
pump(4)
check("mouse wheel over the figure scrolls down", sc.yview()[0] > y0[0], str(sc.yview()))
sc.yview_moveto(1.0)
pump(4)
check("can reach the bottom", abs(sc.yview()[1] - 1.0) < 1e-6)
bars = [w for w in walk(sc.master, []) if isinstance(w, ttk.Scrollbar)]
check("horizontal bar hidden when not needed", sum(1 for b in bars if b.winfo_ismapped()) == 1, str([(str(b.cget("orient")), b.winfo_ismapped()) for b in bars]))
root.geometry("1000x700")
pump(30)
check("narrow window: horizontal bar appears", all(b.winfo_ismapped() for b in bars), f"view {sc.winfo_width()} px")
root.geometry("1280x700")
pump(40)
# block texts must stay inside their blocks, as drawn at the on-screen size
fig.canvas.draw()
rend = fig.canvas.get_renderer()
ax = fig.axes[0]
from matplotlib.patches import FancyBboxPatch  # noqa: E402

boxes = [p for p in ax.patches if isinstance(p, FancyBboxPatch)]
over = []
for t in ax.texts:
    if not t.get_text().strip():
        continue
    bb = t.get_window_extent(rend)
    cx, cy = (bb.x0 + bb.x1) / 2, bb.y1 - 2
    for p in boxes:
        pb = p.get_window_extent(rend)
        if pb.x0 <= cx <= pb.x1 and pb.y0 <= cy <= pb.y1:
            ex = max(pb.x0 - bb.x0, bb.x1 - pb.x1, pb.y0 - bb.y0, 0)
            if ex > 3:
                over.append((t.get_text().split("\n")[0][:30], round(ex)))
check("block texts fit inside their blocks", not over, str(over))
fig.savefig(OUT + "/chain_screen.png", dpi=fig.dpi)
root.destroy()
print("\nFAILS:", fails)
sys.exit(1 if fails else 0)
