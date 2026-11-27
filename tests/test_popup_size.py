"""Pop-up width follows the text."""
from pathlib import Path
import sys
from tkinter import ttk

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import radarEqn as R  # noqa: E402

fails = 0


def check(name, ok, detail=""):
    global fails
    fails += 0 if ok else 1
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))


root = R.build_gui()
root.deiconify()
root.geometry("1280x700")
root.update()


def walk(w, out):
    out.append(w)
    for c in w.winfo_children():
        walk(c, out)
    return out


rows = []
for w in walk(root, []):
    t = getattr(w, "tooltip", None)
    if t is None:
        continue
    t._show()
    root.update()                       # lay out, then count the real lines
    if t.tip is None:
        t._show()
        root.update()
    b = t.body
    px = lambda line: int(root.tk.call("font", "measure", b.cget("font"), line))
    paras = t.text.split("\n")
    longest = max(px(p) for p in paras)
    width = t.tip.winfo_reqwidth()
    count = b.count("1.0", "end", "update", "displaylines")
    shown = count[-1] if isinstance(count, tuple) else count
    cap = t.CHARS * px("0") + 20
    clipped = int(b.cget("height")) >= (root.winfo_screenheight() - 120) // 20
    rows.append((t.text, width, longest, shown, len(paras), cap, t.tip.winfo_reqheight(), int(b.cget("height")), clipped))
    t._close()
short = [r for r in rows if r[2] < r[5] - 40]
long_ = [r for r in rows if r[2] > r[5]]
slack = max(r[1] - r[2] for r in short)
check(f"short pop-ups ({len(short)}): width = text width + margin", slack <= 28, f"largest empty margin {slack} px")
check("short pop-ups are not wrapped", all(r[3] == r[4] for r in short), str([r[0][:30] for r in short if r[3] != r[4]][:3]))
check(f"long pop-ups ({len(long_)}): capped width", all(r[1] <= r[5] for r in long_), f"max {max(r[1] for r in long_)} px, cap {max(r[5] for r in long_)} px")
fit = [r for r in rows if not r[8]]
off = [(r[7], r[3], r[0][:35]) for r in fit if r[7] != r[3]]
check(f"box rows = real text lines (no empty or hidden rows), {len(fit)} pop-ups", not off, f"{len(off)} differ: {off[:5]}")
for r in sorted(rows, key=lambda r: r[1])[:3]:
    print("   e.g.", f"{r[1]} x {r[6]} px", repr(r[0][:45]))
root.destroy()
print("\nFAILS:", fails)
sys.exit(1 if fails else 0)
