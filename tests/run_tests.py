"""Run every test_*.py and audit_*.py in this folder, each in its own process.

    py -3 tests/run_tests.py              all tests
    py -3 tests/run_tests.py window pfn   only files whose name has a word

Exit code 1 if any file fails. Needs numpy and matplotlib; the GUI tests open
windows (keep the mouse away: the pop-up tests are sensitive to the pointer).
"""
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main(words):
    files = sorted(HERE.glob("test_*.py")) + sorted(HERE.glob("audit_*.py"))
    if words:
        files = [f for f in files if any(w in f.name for w in words)]
    if not files:
        print("no test file matches")
        return 1
    env = dict(os.environ, PYTHONIOENCODING="utf-8")
    failed = []
    for f in files:
        run = subprocess.run([sys.executable, "-X", "utf8", str(f)], env=env,
                             capture_output=True, text=True,
                             encoding="utf-8", errors="replace")
        ok = run.returncode == 0
        print(("ok    " if ok else "FAIL  ") + f.name, flush=True)
        if not ok:
            failed.append(f.name)
            bad = [ln for ln in run.stdout.splitlines()
                   if ln.startswith("FAIL")]
            for ln in bad[:10] + run.stderr.strip().splitlines()[-4:]:
                print("      " + ln)
    print(f"\n{len(files) - len(failed)}/{len(files)} files passed")
    if failed:
        print("failed: " + ", ".join(failed))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
