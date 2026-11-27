"""K15 checks: HV supply / filament / timer inputs of radarEqn.py."""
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


mod = copy.deepcopy(R.MOD_DEFAULT)
tube = dict(R.TUBE_DEFAULT)
zero_hv, zero_fil, zero_tmr = (copy.deepcopy(R.HV_DEFAULT),
                               copy.deepcopy(R.FIL_DEFAULT),
                               dict(R.TIMER_DEFAULT))

# 1. all-zero new inputs reproduce the old result exactly
a = R.modulator_derive(mod, tube)
b = R.modulator_derive(mod, tube, zero_hv, zero_fil, zero_tmr)
same = all(a[k] == b[k] for k in ("mag_ripples", "mag_noise", "mag_fjit_khz",
                                  "mag_chirp_khz", "mod_amp_sigma",
                                  "mod_timing_ns", "mag_miss"))
check("zero HV/filament/timer = old behaviour", same)

# 2. HV periodic ripple: 0.02 % p-p -> 0.01 % peak of 12 kV = 1.2 V
#    -> 1.2 V / 300 ohm = 4 mA -> x 1 MHz/A = 4 kHz peak
hv = copy.deepcopy(R.HV_DEFAULT)
hv["ripples"][0].update(pct=0.02, kind="pp", fr_hz=100e3)
d = R.modulator_derive(mod, tube, hv, zero_fil, zero_tmr)
row = d["mag_ripples"][-1]
check("HV ripple 0.02% pp -> 4 kHz peak", abs(row["dev_hz"] - 4000.0) < 1e-6,
      f"{row['dev_hz']:.3f} Hz")
check("HV ripple note present", any("HV ripple 1" in n for n in d["src_notes"]))

# 3. stabilisation factor S divides it
t2 = dict(tube, stab_s=50.0)
d2 = R.modulator_derive(mod, t2, hv, zero_fil, zero_tmr)
check("S = 50 divides the HV effect", abs(d2["mag_ripples"][-1]["dev_hz"] - 80.0) < 1e-9)

# 4. charge-to-charge 0.01 % rms -> 4 mA rms -> 4 kHz P2P and amplitude
hv = copy.deepcopy(R.HV_DEFAULT)
hv["c2c_pct"] = 0.01
d = R.modulator_derive(mod, tube, hv, zero_fil, zero_tmr)
check("c2c 0.01% -> P2P 4 kHz", abs(d["mag_fjit_khz"] - 4.0) < 1e-9,
      f"{d['mag_fjit_khz']:.4f} kHz")
check("c2c 0.01% -> amplitude sigma 2e-4 (field)",
      abs(d["mod_amp_sigma"] - 2e-4) < 1e-12, f"{d['mod_amp_sigma']:.3e}")

# 5. HV noise, rms 0.005 % -> 2 mA rms -> 2 kHz rms
hv = copy.deepcopy(R.HV_DEFAULT)
hv["noise"].update(pct=0.005, bw_hz=2e3)
d = R.modulator_derive(mod, tube, hv, zero_fil, zero_tmr)
nz = R.mag_noise_rows(d, 34e9)
check("HV noise 0.005% rms -> 2 kHz rms (OU sigma)",
      any(abs(sg - 2000.0) < 1e-6 and bw == 2e3 for sg, bw in nz), str(nz))

# 6. filament: measured df/f (no sensitivity any more)
fil = copy.deepcopy(R.FIL_DEFAULT)
d = R.modulator_derive(mod, tube, zero_hv, fil, zero_tmr)
check("filament df/f 0 -> no row", len(d["mag_ripples"]) == len(mod["ripples"]))
fil["ripples"][0]["dff"] = 1e-7
d = R.modulator_derive(mod, tube, zero_hv, fil, zero_tmr)
check("filament df/f 1e-7 -> 3.4 kHz peak at 34 GHz",
      abs(R.mag_ripple_rows(d, 34e9)[-1][0] - 3400.0) < 1e-6)

# 7. timing adds in power: timer 3, switch 4, start 0 -> 5 ns
mod_t = copy.deepcopy(mod)
mod_t["trig_ns"] = 4.0
d = R.modulator_derive(mod_t, tube, zero_hv, zero_fil, {"jitter_ns": 3.0})
check("timing RSS 3 & 4 ns = 5 ns", abs(d["mod_timing_ns"] - 5.0) < 1e-12)
d = R.modulator_derive(mod_t, dict(tube, start_jitter_ns=12.0), zero_hv, zero_fil,
                       {"jitter_ns": 3.0})
check("timing RSS with start 12 ns = 13 ns", abs(d["mod_timing_ns"] - 13.0) < 1e-12)

# 8. engine: missing pulses 1 % -> 20 log10(0.99) = 0.0873 dB coherent loss
f0, pw, pri, n = 34e9, 25e-6, 250e-6, 64
base = dict(R.CHAIN_DEFAULT, type="magnetron", coho_mode="digital", dig_corr="replica",
            dig_err=0.0, dig_memory=True, mag_fjit_khz=0.0, mag_chirp_khz=0.0,
            mag_ripples=[], mag_noise=[], f0_hz=f0, pw_s=pw)
pc0 = R.PhaseChain(dict(base), 1.0 / pw)
spec1 = dict(base, mag_miss=0.01)
pc1 = R.PhaseChain(spec1, 1.0 / pw)
l0, l1 = pc0.loss_db(n, pri, 0.0), pc1.loss_db(n, pri, 0.0)
print("   loss none / 1% missing:", l0, l1)
l0v = l0 if not isinstance(l0, tuple) else l0[0]
l1v = l1 if not isinstance(l1, tuple) else l1[0]
check("missing 1% pulses: extra loss ~ 0.087 dB (+ tiny floor term)",
      abs((l1v - l0v) - 0.0873) < 0.02, f"{l1v - l0v:.4f} dB")

# 9. engine: HV ripple raises the magnetron coherent loss in the same way as
#    the same dI entered as modulator current ripple (consistency of the chain)
via_mod = copy.deepcopy(mod)
via_mod["ripples"][0].update(i_ma=4.0, kind="peak", fr_hz=100e3)
dm = R.modulator_derive(via_mod, tube, zero_hv, zero_fil, zero_tmr)
hv = copy.deepcopy(R.HV_DEFAULT)
hv["ripples"][0].update(pct=0.02, kind="pp", fr_hz=100e3)
mod_off = copy.deepcopy(mod)
mod_off["ripples"][0]["i_ma"] = 0.0
dh = R.modulator_derive(mod_off, tube, hv, zero_fil, zero_tmr)
res = []
for dd in (dm, dh):
    sp = dict(base, coho_mode="analog", lock_point="edge", mag_lock=0.0, f0_hz=f0, pw_s=pw)
    sp.update({k: dd[k] for k in ("mag_ripples", "mag_noise", "mag_fjit_khz",
                                  "mag_chirp_khz", "mod_amp_sigma", "mod_timing_ns",
                                  "mag_miss")})
    pc = R.PhaseChain(sp, 1.0 / pw)
    res.append(pc.loss_db(n, pri, 0.0))
print("   via modulator dI / via HV ripple:", res)
check("HV path == modulator-current path (same dI)", res[0] == res[1])

print("\nFAILS:", fails)
sys.exit(1 if fails else 0)
