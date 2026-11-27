from pathlib import Path
import copy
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


tube = dict(R.TUBE_DEFAULT)
zf, zt = copy.deepcopy(R.FIL_DEFAULT), dict(R.TIMER_DEFAULT)
zh = copy.deepcopy(R.HV_DEFAULT)

# 1. the default modulator row equals the former 11.55 mA default
new = R.modulator_derive(copy.deepcopy(R.MOD_DEFAULT), tube, zh, zf, zt)
legacy = copy.deepcopy(R.MOD_DEFAULT)
legacy["ripples"] = [{"i_ma": 11.55, "kind": "peak", "fr_hz": 1e3, "sync": False, "lw_hz": 0.0}]
legacy["noise"] = {"i_ma": 0.0, "kind": "peak", "bw_hz": 1e3}
legacy["p2p_ma"], legacy["droop_ma"] = 0.0, 0.0
old = R.modulator_derive(legacy, tube, zh, zf, zt)
dflt = R.modulator_derive(copy.deepcopy(R.MOD_DEFAULT), tube, other=copy.deepcopy(R.OTHER_DEFAULT))
row = R.mag_ripple_rows(dflt, 34e9)
check("default: only Other ripple 7e-7 x 34 GHz = 23.8 kHz at 100 kHz",
      len(row) == 1 and abs(row[0][0] - 23800) < 1e-6 and row[0][1] == 100e3, str(row))

m = copy.deepcopy(R.MOD_DEFAULT)
m["ripples"][0]["pct"] = 0.0
# 2. 0.1 % pp at 100 kHz -> 0.05 % peak -> 20 mA -> 20 kHz
m["ripples"].append({"pct": 0.1, "kind": "pp", "fr_hz": 100e3, "sync": False, "lw_hz": 0.0})
d = R.modulator_derive(m, tube, zh, zf, zt)
check("0.1% pp -> 20 kHz peak", abs(d["mag_ripples"][-1]["dev_hz"] - 20000.0) < 1e-6,
      f"{d['mag_ripples'][-1]['dev_hz']:.3f} Hz")
check("modulator ripple note", any(n.startswith("Modulator ripple 2") for n in d["src_notes"]), str(d["src_notes"]))

# 3. random ripple 0.005 % rms -> 2 mA rms -> 2 kHz rms
m = copy.deepcopy(R.MOD_DEFAULT)
m["ripples"][0]["pct"] = 0.0
m["noise"].update(pct=0.005, bw_hz=2e3)
d = R.modulator_derive(m, tube, zh, zf, zt)
check("random 0.005% rms -> 2 kHz rms", any(abs(sg - 2000.0) < 1e-6 for sg, _b in R.mag_noise_rows(d, 34e9)))

# 4. pulse-to-pulse 0.01 % -> 4 kHz, amplitude 2e-4 (field); + HV c2c 0.01 % adds in power
m = copy.deepcopy(R.MOD_DEFAULT)
m["ripples"][0]["pct"] = 0.0
m["p2p_pct"] = 0.01
d = R.modulator_derive(m, tube, zh, zf, zt)
check("p2p 0.01% -> 4 kHz", abs(d["mag_fjit_khz"] - 4.0) < 1e-9)
check("p2p 0.01% -> amplitude 2e-4", abs(d["mod_amp_sigma"] - 2e-4) < 1e-12)
hv = copy.deepcopy(R.HV_DEFAULT)
hv["c2c_pct"] = 0.01
d = R.modulator_derive(m, tube, hv, zf, zt)
check("p2p + HV c2c add in power (5.657 kHz)", abs(d["mag_fjit_khz"] - 4.0 * 2 ** 0.5) < 1e-9, f"{d['mag_fjit_khz']:.4f}")

# 5. droop 0.01 % -> 4 kHz intrapulse
m = copy.deepcopy(R.MOD_DEFAULT)
m["ripples"][0]["pct"] = 0.0
m["droop_pct"] = 0.01
d = R.modulator_derive(m, tube, zh, zf, zt)
check("droop 0.01% -> 4 kHz", abs(d["mag_chirp_khz"] - 4.0) < 1e-9)

# 6. V_a scales the conversion (24 kV doubles dI)
d = R.modulator_derive(m, dict(tube, va_kv=24.0), zh, zf, zt)
check("V_a 24 kV doubles the droop effect", abs(d["mag_chirp_khz"] - 8.0) < 1e-9)

# GUI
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


mod = [w for w in walk(root, []) if isinstance(w, ttk.LabelFrame) and str(w.cget("text")).startswith("3. Modulator")][0]
subs = [str(c.cget("text")) for c in mod.winfo_children() if isinstance(c, ttk.LabelFrame)]
check("Modulator sub-frames", subs == ["Periodic ripple", "Random ripple", "Pulse-to-pulse, flat-top and timing"], str(subs))


def hover(widget):
    before = len([w for w in walk(root, []) if isinstance(w, tk.Toplevel)])
    widget.event_generate("<Enter>")
    for _ in range(14):
        root.update()
        root.after(50)
    tops = [w for w in walk(root, []) if isinstance(w, tk.Toplevel)]
    text = ""
    if len(tops) > before:
        text = _popup_text(tops[-1])
    widget.event_generate("<Leave>")
    _after_leave()
    return text


labels = {str(w.cget("text")): w for w in walk(mod, []) if isinstance(w, ttk.Label)}
for name in ("ripple (%)", "Random ripple (% rms)", "Pulse-to-pulse (% rms)", "Flat-top droop (% rms)", "Switch jitter (ns rms)"):
    t = hover(labels[name])
    check(f"popup '{name}'", bool(t) and ("ÇİFT GİRME" in t or name == "Switch jitter (ns rms)"), t[:50].replace("\n", " "))
hv_f = [w for w in walk(root, []) if isinstance(w, ttk.LabelFrame) and str(w.cget("text")).startswith("2. HV supply")][0]
hl = {str(w.cget("text")): w for w in walk(hv_f, []) if isinstance(w, ttk.Label)}
for name in ("ripple (%)", "Random ripple (% rms)", "Charge-to-charge (% rms)"):
    t = hover(hl[name])
    check(f"HV popup '{name}' warns", "ÇİFT GİRME" in t)
root.destroy()
print("\nFAILS:", fails)
sys.exit(1 if fails else 0)
