"""The chain drawing in every mode: no exceptions, level STALO arrows."""
from pathlib import Path
import gc
import sys
import tkinter as tk
from tkinter import ttk

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import radarEqn as R  # noqa: E402

errors, calls, fails = [], [], 0
orig = R.draw_chain


def spy(fig, res):
    try:
        orig(fig, res)
        calls.append(res["chain"].spec)
    except Exception as exc:
        errors.append(repr(exc))
        raise


R.draw_chain = spy
root = R.build_gui()
root.report_callback_exception = lambda *a: errors.append(repr(a[1]))
root.deiconify()
root.geometry("1280x700")


def walk(w, out):
    out.append(w)
    for c in w.winfo_children():
        walk(c, out)
    return out


def pump(n=45):
    for _ in range(n):
        root.update()
        root.after(40)


def check(name, ok, detail=""):
    global fails
    fails += 0 if ok else 1
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))


pump(10)
[w for w in walk(root, []) if isinstance(w, ttk.Notebook)][0].select(0)
pump()
radios = {str(w.cget("value")): w for w in walk(root, []) if isinstance(w, ttk.Radiobutton)
          and str(w.cget("value")) in ("analog", "digital", "none")}
for mode in ("digital", "none", "analog"):
    n = len(calls)
    radios[mode].invoke()
    pump()
    check(f"magnetron, COHO {mode} draws", len(calls) > n and calls[-1]["coho_mode"] == mode and not errors, str(errors[:1]))
box = [w for w in walk(root, []) if isinstance(w, ttk.Combobox) and tuple(w.cget("values")) and
       "magnetron" in " ".join(w.cget("values")).lower()][0]
for value in box.cget("values"):
    if "magnetron" in value.lower():
        continue
    n = len(calls)
    root.setvar(str(box.cget("textvariable")), value)
    box.event_generate("<<ComboboxSelected>>")
    pump()
    check(f"type '{value[:34]}' draws", len(calls) > n and not errors, str(errors[:1]))
root.destroy()
print("\nFAILS:", fails)
sys.exit(1 if fails else 0)
