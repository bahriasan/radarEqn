"""Independent brute force (own formulas) against the program's engine."""
from pathlib import Path
import math
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np  # noqa: E402
import radarEqn as R  # noqa: E402

T, N, pw, f0, tau = 250e-6, 32, 25e-6, 34e9, 180e-6
fails = 0


def check(name, ok, detail=""):
    global fails
    fails += 0 if ok else 1
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))


def chain(rows, lock, off):
    sp = dict(R.CHAIN_DEFAULT, type="magnetron", coho_mode="analog", lock_point=lock, mag_lock=0.0,
              mag_fjit_khz=0.0, mag_chirp_khz=0.0, f0_hz=f0, pw_s=pw, mag_noise=[], ripple_off_multiple=off,
              mag_ripples=rows)
    return R.PhaseChain(sp, 1.0 / pw)


def brute(dev, fr, step, lock, hold=False, nph=720, m=1000):
    """amplitude per pulse a_k; returns (loss_db, line spectrum fn)."""
    t = (np.arange(m) + 0.5) / m * pw
    t0 = 0.0 if lock == "edge" else pw / 2
    th = 2 * np.pi * np.arange(nph) / nph
    k = np.arange(N)
    a = np.empty((nph, N), complex)
    for i, th0 in enumerate(th):
        ph = th0 + 2 * np.pi * step * k
        if hold:                      # frequency frozen at the trigger value
            df = dev * np.cos(ph)
            err = 2 * np.pi * df[:, None] * (t - t0)[None, :]
        else:                         # f(t) = dev cos(2 pi fr t + ph)
            err = dev / fr * (np.sin(2 * np.pi * fr * t[None, :] + ph[:, None])
                              - np.sin(2 * np.pi * fr * t0 + ph)[:, None])
        a[i] = np.exp(1j * err).mean(axis=1)
    loss = -10 * math.log10(np.mean(np.abs(a.mean(axis=1)) ** 2))
    return loss, a


print("A) coherent loss: program vs brute force")
for lock in ("edge", "centre"):
    for dff in (7e-7, 3e-6):
        for fr in (1e3, 100e3, 101e3, 100.6e3):
            for sync, off in ((True, True), (False, False), (False, True)):
                if sync and fr != 100e3:
                    continue
                pc = chain([{"dev_hz": dff * f0, "kind": "peak", "fr_hz": fr, "sync": sync, "lw_hz": 0.0}], lock, off)
                mm = [c for c in pc.comps if c[1] == "magmc"]
                prog = pc.loss_db(N, T, tau, mm)
                mult = abs(fr * T - round(fr * T)) * N < 1 and round(fr * T) >= 1
                step = 0.0 if sync else (0.25 if (off and mult) else (fr * T) % 1)
                mine, _ = brute(dff * f0, fr, step, lock)
                if abs(prog - mine) > max(0.03, 0.02 * mine):
                    check(f"{lock} {dff:g} {fr:g} sync={sync} off={off}", False, f"{prog:.3f} vs {mine:.3f}")
                else:
                    print(f"   ok {lock:6s} {dff:g} {fr:>8g} sync={sync!s:5} off={off!s:5}  {prog:7.3f} / {mine:7.3f} dB")

print("B) ghost line level re the target peak (Blackman-Harris)")
w = R.blackman_harris(N)
for dff, step in ((7e-7, 0.25), (3e-6, 0.25), (7e-7, 0.15)):
    fr = 100e3 + step * 4000
    pc = chain([{"dev_hz": dff * f0, "kind": "peak", "fr_hz": fr, "sync": False, "lw_hz": 0.0}], "edge", False)
    mm = [c for c in pc.comps if c[1] == "magmc"]
    sp = pc.spectrum(w, 4096, T, tau, comps=mm)
    _, a = brute(dff * f0, fr, step, "edge", nph=360)
    mine = (np.abs(np.fft.fft(a * w, 4096, axis=1)) ** 2).mean(axis=0)
    j = int(round(step * 4096))
    p1 = 10 * math.log10(max(sp[j], sp[-j]) / sp[0])
    p2 = 10 * math.log10(max(mine[j], mine[-j]) / mine[0])
    check(f"line at ±{step*4000:.0f} Hz, df/f {dff:g}", abs(p1 - p2) < 0.3, f"{p1:.2f} vs {p2:.2f} dBc")

print("C) the 180 degree case: one CPI, dependence on the ripple start phase")
_, a = brute(7e-7 * f0, 102e3, 0.5, "edge", nph=360)
sp = np.abs(np.fft.fft(a * w, 4096, axis=1)) ** 2
rel = 10 * np.log10(np.maximum(sp[:, 2048], 1e-30) / sp[:, 0])
_, a25 = brute(7e-7 * f0, 101e3, 0.25, "edge", nph=360)
sp25 = np.abs(np.fft.fft(a25 * w, 4096, axis=1)) ** 2
rel25 = 10 * np.log10(sp25[:, 1024] / sp25[:, 0])
print(f"   PRF/4 line: {rel25.min():.1f} .. {rel25.max():.1f} dBc over start phase")
print(f"   PRF/2 line: {rel.min():.1f} .. {rel.max():.1f} dBc over start phase; power mean "
      f"{10*math.log10(np.mean(10**(rel/10))):.1f}")

print("D) PFN sample-and-hold row")
for fr in (101e3, 100e3):
    for off in (False, True):
        pc = chain([{"dev_hz": 3e-6 * f0, "kind": "peak", "fr_hz": fr, "sync": False, "lw_hz": 0.0, "hold": True}], "centre", off)
        mm = [c for c in pc.comps if c[1] == "magmc"]
        has_hold = bool(mm[0][2].rows[0][4])
        step = 0.25 if (off and fr == 100e3) else (fr * T) % 1
        mine, _ = brute(3e-6 * f0, fr, step, "centre", hold=True)
        prog = pc.loss_db(N, T, tau, mm)
        check(f"hold {fr:g} off={off}", has_hold and abs(prog - mine) < max(0.03, 0.02 * mine), f"hold flag {has_hold}, {prog:.3f} vs {mine:.3f}")

print("E) rows on different PRF multiples under the option (they share ±PRF/4)")
rows = [{"dev_hz": 7e-7 * f0, "kind": "peak", "fr_hz": f, "sync": False, "lw_hz": 0.0} for f in (100e3, 200e3)]
pc = chain(rows, "edge", True)
sp = pc.spectrum(w, 4096, T, tau, comps=[c for c in pc.comps if c[1] == "magmc"])
print(f"   two rows: line at PRF/4 = {10*math.log10(sp[1024]/sp[0]):.1f} dBc")
print("\nFAILS:", fails)
sys.exit(1 if fails else 0)
