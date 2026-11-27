from pathlib import Path
import copy
import math
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import radarEqn as R  # noqa: E402

fails = 0


def check(name, ok, detail=""):
    global fails
    fails += 0 if ok else 1
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))


f0, pw, pri, n = 34e9, 25e-6, 250e-6, 64
mod = copy.deepcopy(R.MOD_DEFAULT)
mod["ripples"][0]["i_ma"] = 0.0
tube = dict(R.TUBE_DEFAULT)
zf, zt = copy.deepcopy(R.FIL_DEFAULT), dict(R.TIMER_DEFAULT)
base = dict(R.CHAIN_DEFAULT, type="magnetron", coho_mode="analog", lock_point="edge",
            mag_lock=0.0, mag_fjit_khz=0.0, mag_chirp_khz=0.0, mag_ripples=[],
            mag_noise=[], f0_hz=f0, pw_s=pw)


def loss(topo, fr, pct=0.1):
    hv = copy.deepcopy(R.HV_DEFAULT)
    hv.update(topology=topo)
    hv["ripples"][0].update(pct=pct, kind="peak", fr_hz=fr)
    d = R.modulator_derive(mod, tube, hv, zf, zt)
    sp = dict(base)
    sp.update({k: d[k] for k in ("mag_ripples", "mag_noise", "mag_fjit_khz",
                                 "mag_chirp_khz", "mod_amp_sigma",
                                 "mod_timing_ns", "mag_miss")})
    return R.PhaseChain(sp, 1.0 / pw).loss_db(n, pri, 0.0), d


for fr in (1.0, 1e3, 100e3, 400e3):
    ld, _ = loss("direct", fr)
    lp, d = loss("pfn", fr)
    print(f"   fr {fr:>9g} Hz   direct {ld:8.4f} dB   pfn {lp:8.4f} dB")
ld, _ = loss("direct", 1.0)
lp, d = loss("pfn", 1.0)
check("slow ripple (1 Hz): PFN == direct", abs(ld - lp) < 0.01, f"{ld:.4f} vs {lp:.4f}")
ld, _ = loss("direct", 100e3)
lp, d = loss("pfn", 100e3)
check("fast ripple (100 kHz): PFN loses more (no averaging)", lp > ld + 0.1, f"{ld:.4f} vs {lp:.4f}")
check("hold flag set on the row", d["mag_ripples"][-1].get("hold") is True)
check("direct rows are not hold", not loss("direct", 100e3)[1]["mag_ripples"][-1].get("hold"))

# analytic check of the hold row: offset D = A sin(theta) constant over the pulse,
# edge lock -> phase error pi D PW at the centre -> loss from E|sinc(D PW)|... use
# the digital-free reference: mean over theta of exp(j*2 pi D (t - 0)) vs lock at 0
import numpy as np
A = 0.1 / 100 * 12e3 / 300 * 1e3 * 1e3   # 0.1 % of 12 kV / 300 ohm = 0.4 A -> 400 mA -> 400 kHz?
A = 0.1 / 100 * 12e3 / 300               # A
A_hz = A * 1e6                           # x 1 MHz/A
th = np.linspace(0, 2 * np.pi, 20001)
D = A_hz * np.sin(th)
t = (np.arange(4096) + 0.5) / 4096 * pw
g = np.exp(1j * 2 * np.pi * np.outer(D, t)).mean(axis=1)      # edge lock: phase(0)=0
# one-pulse expected coherent power, random theta each pulse:
ana = -10 * np.log10(abs(g.mean()) ** 2)
lp, _ = loss("pfn", 400e3)
print(f"   analytic expected-gain loss (hold, A={A_hz / 1e3:.0f} kHz): {ana:.3f} dB; MC (fr 400k, ripple phase advances): {lp:.3f} dB")
print("\nFAILS:", fails)
sys.exit(1 if fails else 0)
