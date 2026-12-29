"""Do two versions of the core give the same answers, bit for bit, and which is faster? A change made only for speed must pass.

    python3 tools/same.py [git revision, default origin/main] [--jobs 6] [--scale 1]

72 searches on generated maps: 1 to 80 variables, 20 to 10,500 places, with and without a price on borders, weight limits, as many
regions as possible, maps in two pieces, uneven prices, a place with 300 neighbours. Labels, cost, variation left, work and moves are
compared. The two versions run at the same time, side by side, so both feel the same load. About a minute."""
import argparse, math, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
a = argparse.ArgumentParser(); a.add_argument("revision", nargs="?", default="origin/main"); a.add_argument("--jobs", type=int, default=6); a.add_argument("--scale", default="1"); a = a.parse_args()
with tempfile.TemporaryDirectory() as d:
    d = Path(d); (d / "old").mkdir()
    tar = subprocess.run(["git", "archive", a.revision, "core/src"], cwd=ROOT, check=True, capture_output=True).stdout; subprocess.run(["tar", "xf", "-", "-C", str(d / "old")], input=tar, check=True)
    for name, src in (("old", d / "old/core/src"), ("new", ROOT / "core/src")): subprocess.run(["c++", "-std=c++14", "-O2", "-I", str(src), "-o", str(d / f"run-{name}"), str(ROOT / "core/tests/same.cpp"), str(src / "geoseam.cpp"), "-pthread"], check=True)
    run = lambda q: subprocess.run([str(d / f"run-{q[0]}"), str(q[1]), str(a.jobs), a.scale], check=True, capture_output=True, text=True).stdout.splitlines()
    with ThreadPoolExecutor(2 * a.jobs) as ex: out = list(ex.map(run, [(v, j) for j in range(a.jobs) for v in ("old", "new")]))
old, new = ({int(l.split()[0]): l.split() for o in out[i::2] for l in o} for i in (0, 1)); assert len(old) == len(new) == 72, (len(old), len(new))
bad = [c for c in old if old[c][1:7] != new[c][1:7]]; t = lambda c: float(old[c][-1]) / max(1e-9, float(new[c][-1])); long = [c for c in sorted(old) if float(old[c][-1]) > .1]
print(" case   places  variables  price  kind   old s   new s  times as fast"); [print(f"{c:5d} {old[c][8]:>8s} {old[c][9]:>10s} {old[c][10]:>6s} {old[c][11]:>5s} {float(old[c][-1]):7.2f} {float(new[c][-1]):7.2f} {t(c):7.2f}" + ("   DIFFERENT" if c in bad else "")) for c in sorted(old) if c % 3 == 0 or c in bad]
print(f"\n{'all 72 answers are the same, bit for bit' if not bad else f'{len(bad)} OF 72 ANSWERS DIFFER: {bad}'}; {math.exp(sum(math.log(t(c)) for c in long) / len(long)):.2f} times as fast (geometric mean of the {len(long)} searches over 0.1 s)")
sys.exit(bool(bad))
