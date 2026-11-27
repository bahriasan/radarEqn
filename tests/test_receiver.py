"""Receiver section: contents, order, behaviour of the moved fields."""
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


got = {}
orig = R.evaluate


def spy(inp, tables):
    got["inp"] = inp
    got["res"] = orig(inp, tables)
    return got["res"]


R.evaluate = spy
errors = []
root = R.build_gui()
root.report_callback_exception = lambda *a: errors.append(repr(a[1]))
root.deiconify()
root.geometry("1280x700")


def walk(w, out):
    out.append(w)
    for c in w.winfo_children():
        walk(c, out)
    return out


def pump(n=30):
    for _ in range(n):
        root.update()
        root.after(40)


pump(12)
frames = {str(w.cget("text")): w for w in walk(root, []) if isinstance(w, ttk.LabelFrame)}


def frame(start):
    return [w for k, w in frames.items() if k.startswith(start)][0]


def labels(f):
    out = []
    for w in sorted(f.grid_slaves(column=0), key=lambda w: int(w.grid_info()["row"])):
        if isinstance(w, ttk.Label):
            out.append(str(w.cget("text")))
    return out


left = frame("Radar").master
order = [str(w.cget("text")).split(" ")[0] for w in sorted(
    [w for w in left.grid_slaves() if isinstance(w, ttk.LabelFrame)], key=lambda w: int(w.grid_info()["row"]))]
check("section order", order == ["Radar", "Receiver", "Transmitter", "Antenna", "Target", "Losses"], str(order))
rx = labels(frame("Receiver"))
want = ["RX bandwidth", "Noise figure", "System temperature", "Required SNR", "CPI defined by", "CPI (ms)",
        "Pulses per CPI", "FFT points", "Illumination time", "Processing window",
        "CFAR (Doppler)", "CFAR training / side", "CFAR guard / side", "CFAR Pfa", "CFAR OS rank"]
print("   Receiver:", rx)
check("receiver fields in order", len(rx) == len(want) and all(w.lower().split(" (")[0].split()[-1] in r.lower() for w, r in zip(want, rx)))
radar = labels(frame("Radar"))
print("   Radar:", radar)
check("radar keeps the transmit side only", any("Frequency" in r for r in radar) and not any(
    k in r for r in radar for k in ("RX bandwidth", "Noise", "SNR", "temperature", "CPI", "FFT", "Illumination")))
check("no window selector left in Losses", not any("Processing window" in r for r in labels(frame("Losses"))))


def widget(f, text, cls):
    lab = [w for w in f.grid_slaves(column=0) if isinstance(w, ttk.Label) and str(w.cget("text")).startswith(text)][0]
    return [w for w in f.grid_slaves(row=int(lab.grid_info()["row"])) if w.winfo_class() == cls]


def setv(w, v):
    root.setvar(str(w.cget("textvariable")), v)
    root.event_generate("<Return>", when="now")
    pump()


rxf = frame("Receiver")
n_entry = widget(rxf, "Pulses per CPI", "TEntry")[0]
setv(n_entry, "64")
check("N from Receiver drives the result", got["res"]["dwells"][0]["n"] == 64)
cpi_box = widget(rxf, "CPI defined by", "TCombobox")[0]
cpi_box.set("CPI time")
cpi_box.event_generate("<<ComboboxSelected>>")
pump()
cpi_entry = widget(rxf, "CPI", "TEntry")
cpi_entry = [w for w in rxf.grid_slaves() if w.winfo_class() == "TEntry" and int(w.grid_info()["row"]) == 5][0]
setv(cpi_entry, "4")
check("CPI time mode works (4 ms, PRI 250 us -> 16 pulses)", got["res"]["dwells"][0]["n"] == 16, str(got["res"]["dwells"][0]["n"]))
snr = widget(rxf, "Required SNR", "TEntry")[0]
setv(snr, "15")
check("required SNR applied", got["res"]["snr_req_db"] == 15.0)
use = [w for w in rxf.winfo_children() if isinstance(w, ttk.Button)][0]
setv(widget(rxf, "RX bandwidth", "TEntry")[0], "3")
use.invoke()
pump()
check("'Use' copies the suggested bandwidth (LFM 10 MHz)", abs(got["inp"]["bw"] - 10) < 1e-9, str(got["inp"]["bw"]))
nf = widget(rxf, "Noise figure", "TEntry")
chk = [w for w in rxf.winfo_children() if isinstance(w, ttk.Checkbutton) and str(w.cget("text")) == "table"]
check("noise figure keeps its 'table' box", len(chk) == 1 and len(nf) == 1)
box = widget(rxf, "Processing window", "TCombobox")[0]
box.set("Hamming")
pump()
check("window choice in Receiver recalculates", got["res"]["chain"].window == "Hamming")
canvas = left.master
bad = [w for w in walk(left, []) if w.winfo_ismapped() and w.winfo_class() in ("TEntry", "TCombobox", "TLabel", "TButton")
       and (w.winfo_rootx() + w.winfo_width() > canvas.winfo_rootx() + canvas.winfo_width() + 1 or w.winfo_width() < w.winfo_reqwidth() - 3)]
check("nothing cut off, menu width unchanged", not bad and left.winfo_reqwidth() <= 380, f"{left.winfo_reqwidth()} px, {len(bad)} clipped")
check("no callback errors", not errors, str(errors[:2]))
root.destroy()
print("\nFAILS:", fails)
sys.exit(1 if fails else 0)
