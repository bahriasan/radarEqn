"""PRF-synchronous only with 'sync'; new chain plots."""
from pathlib import Path
import sys
from tkinter import ttk

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np  # noqa: E402
import radarEqn as R  # noqa: E402

OUT = str(Path(__file__).resolve().parent / "output")
Path(OUT).mkdir(exist_ok=True)
fails = 0


def check(name, ok, detail=""):
    global fails
    fails += 0 if ok else 1
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))


T, N, pw, f0 = 250e-6, 32, 25e-6, 34e9
U = R.unsynced_multiple
check("rule: multiples without sync", U(100e3, False, N, T) and U(4e3, False, N, T) and U(100.05e3, False, N, T))
check("rule: sync mark, slow ripple, non-multiple are unaffected",
      not U(100e3, True, N, T) and not U(50.0, False, N, T) and not U(101e3, False, N, T) and not U(100.2e3, False, N, T))


def chain(fr, sync, off=False, dff=3e-6, lock="centre"):
    sp = dict(R.CHAIN_DEFAULT, type="magnetron", coho_mode="analog", lock_point=lock, mag_lock=0.0,
              mag_fjit_khz=0.0, mag_chirp_khz=0.0, f0_hz=f0, pw_s=pw, mag_noise=[], ripple_off_multiple=off,
              mag_ripples=[{"dev_hz": dff * f0, "kind": "peak", "fr_hz": fr, "sync": sync, "lw_hz": 0.0}])
    return R.PhaseChain(sp, 1.0 / pw)


def mm(pc):
    return [c for c in pc.comps if c[1] == "magmc"]


res = {}
for key, fr, sync, off in (("sync", 100e3, True, True), ("literal", 100e3, False, False),
                           ("option", 100e3, False, True), ("101k", 101e3, False, False),
                           ("101k+opt", 101e3, False, True)):
    pc = chain(fr, sync, off)
    spur = R.mag_spur(pc, N, T, 0.0)
    res[key] = (pc.loss_db(N, T, 0.0, mm(pc)), R.doppler_floor_dbc(pc, N, T, 0.0, mm(pc)), spur)
    print(f"   {key:<9} loss {res[key][0]:.3f} dB, strongest line {spur[0]:8.1f} dBc at {spur[1]:+7.0f} Hz")
check("literal exact multiple = same as sync (no ghost line)", abs(res["literal"][0] - res["sync"][0]) < 1e-9 and res["literal"][2][0] < -60)
check("option: a line appears at PRF/4 = 1 kHz", res["option"][2][0] > -30 and abs(abs(res["option"][2][1]) - 1000) < 20)
check("option: same line level as a real 101 kHz ripple (within 1 dB)", abs(res["option"][2][0] - res["101k"][2][0]) < 1.0,
      f"{res['option'][2][0]:.2f} vs {res['101k'][2][0]:.2f} dBc")
check("option leaves a non-multiple untouched", res["101k"][:2] == res["101k+opt"][:2])
check("option leaves a synced row untouched", abs(res["sync"][0] - chain(100e3, True, False).loss_db(N, T, 0.0, mm(chain(100e3, True, False)))) < 1e-9)
slow = [chain(50.0, False, o).loss_db(N, T, 0.0, mm(chain(50.0, False, o))) for o in (False, True)]
check("slow ripple (50 Hz) untouched", slow[0] == slow[1])
db = R.doppler_line_list(chain(100e3, False, True), N, T, 0.0)["db"]
far = db[len(db) // 16: -len(db) // 16]
check("option: lines with deep valleys between them, no flat random floor", float(far.max() - far.min()) > 15, f"{far.max():.1f} .. {far.min():.1f} dB")

# GUI plots
got = {}
orig = R.draw_chain


def spy(fig, r):
    orig(fig, r)
    got.update(fig=fig, res=r)


R.draw_chain = spy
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


def pump(n=45):
    for _ in range(n):
        root.update()
        root.after(40)


def frame(start, inside=None):
    return [w for w in walk(inside or root, []) if isinstance(w, ttk.LabelFrame) and str(w.cget("text")).startswith(start)][0]


def put(w, v):
    root.setvar(str(w.cget("textvariable")), v)


pump(10)
[w for w in walk(root, []) if isinstance(w, ttk.Notebook)][0].select(0)
pump()
oper = frame("Periodic ripple", frame("Other ripple"))
dff, fr, sync = (oper.grid_slaves(row=1, column=c)[0] for c in (1, 3, 5))


def run(d_, f_, s_=False):
    put(dff, d_)
    put(fr, f_)
    if ("selected" in sync.state()) != s_:
        sync.invoke()
    root.event_generate("<Return>", when="now")
    pump()
    fig = got["fig"]
    ax = [a for a in fig.axes if a.get_title().startswith("(c)")][0]
    texts = [t.get_text() for t in ax.texts]
    return fig, ax, [t for t in texts if t.startswith("Coherent loss")][0], texts


def save(fig, ax, name):
    fig.canvas.draw()
    bb = ax.get_tightbbox(fig.canvas.get_renderer()).transformed(fig.dpi_scale_trans.inverted())
    fig.savefig(OUT + "/" + name, dpi=125, bbox_inches=bb.expanded(1.04, 1.04))


fig, ax, text, texts = run("7e-7", "100000")
titles = sorted(a.get_title()[:3] for a in fig.axes if a.get_title().startswith("("))
check("three plots: (a) L(f), (b) floor, (c) spectrum; no loss-vs-range plot",
      titles == ["(a)", "(b)", "(c)", "(d)"] and not any("Coherent loss of the target (dB)" in a.get_title() for a in fig.axes), str(titles))
labels = [l.get_label() for l in ax.lines if not l.get_label().startswith("_")]
check("(c): ideal, actual and the CFAR threshold only",
      labels[:2] == ["ideal integration (no errors)", "this radar: target echo with all errors"]
      and len(labels) == 3 and labels[2].startswith("CFAR threshold (CA")
      and not [p for p in ax.patches if p.get_alpha() == 0.18], str(labels))
print("   " + text.replace("\n", "\n   "))
check("default (option on): ripple shows as lines, position note written", "largest ghost target" in text and "representative" in text)
check("label on the plot: target minus largest ghost, same number as below",
      any(x.startswith("target \u2212 largest ghost") and x.split("\n")[1] in text for x in texts), str(texts))
save(fig, ax, "c_lines.png")
opt = [w for w in walk(frame("1. Timer"), []) if isinstance(w, ttk.Checkbutton)][0]
check("option is on by default", "selected" in opt.state())
opt.invoke()
fig, ax, text, texts = run("7e-7", "100000")
print("   " + text.replace("\n", "\n   "))
check("option off: flat skirt set by the COHO lock, 37.4 dB", any("no ghost line" in x for x in texts) and "Actual peak to skirt: 37.4 dB" in text and "representative" not in text)
opt.invoke()
save(fig, ax, "c_flat.png")
fig, ax, text, texts = run("6e-6", "101000")
print("   " + text.replace("\n", "\n   "))
save(fig, ax, "c_above.png")
check("line case: largest ghost with its frequency", "largest ghost" in text.lower() and "kHz" in text)
yc = np.asarray(ax.lines[1].get_ydata())
x = np.asarray(ax.lines[1].get_xdata())
d = got["res"]["dwells"][got["res"]["lim"]]
rd = R.spectrum_readout(x, yc, d["n"], d["pri_us"] * 1e-6)
far = np.abs(x) > rd["guard_khz"]
check("read-out agrees with the curve", abs(rd["level_db"] - yc[far].max()) < 1e-9 and abs(rd["peak_db"] - yc[~far].max()) < 1e-9)
fig, ax, text, texts = run("3e-6", "100000", True)
body = R.format_result(got["res"]) if False else ""
shown = "".join(w.get("1.0", "end") for w in walk(root, []) if w.winfo_class() == "Text" and w.winfo_toplevel() is root)
check("with sync: result text says synchronous", "PRF-synchronous: same segment" in shown)
fig, ax, text, texts = run("3e-6", "100000", False)
shown = "".join(w.get("1.0", "end") for w in walk(root, []) if w.winfo_class() == "Text" and w.winfo_toplevel() is root)
check("without sync: result text says the multiple is ignored", "exact multiple ignored (option)" in shown)
fig.canvas.draw()
rend = fig.canvas.get_renderer()
a3 = [a for a in fig.axes if a.get_title().startswith("(c)")][0]
note = [t for t in a3.texts if t.get_text().startswith("Coherent loss")][0].get_window_extent(rend)
print("   fig",fig.bbox.width,fig.bbox.height,"axes",a3.get_window_extent(rend).bounds,"note",note.bounds,"bottom",a3.get_gridspec().bottom)
check("text below the plot lies inside the figure", note.y0 > 0 and note.x0 > 0 and note.x1 < fig.bbox.width, f"y0 {note.y0:.0f}")
fig.savefig(OUT + "/chain_screen.png", dpi=fig.dpi)
check("no callback errors", not errors, str(errors[:2]))
root.destroy()
print("\nFAILS:", fails)
sys.exit(1 if fails else 0)
