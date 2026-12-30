"""Is a version of the core that can use several cores as good as another version, the same at any number of cores, and how much sooner?

    python3 tools/cores.py [git revision, default origin/main] [--draw 1] [--maps 2] [--effort 1] [--jobs 11] [--part quality|same|speed]

Quality: 24 kinds of generated map (those of core/tests/same.cpp), --maps of each, the same total work for both versions, one core each.
Same: the new version at 1, 2, 3, 4 and 7 cores, bit for bit. Speed: the new version at 1, 2, 4 and 8 cores, one search at a time,
with nothing else running. A higher --draw gives maps not seen before. Results of the old version are kept in the temporary folder
of the system. The rule is in design/speed.md. About a minute in all, and 20 seconds more the first time."""
import argparse, json, math, random, statistics, subprocess, tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
a = argparse.ArgumentParser(); a.add_argument("revision", nargs="?", default="origin/main"); a.add_argument("--part", default="")
for name, value, kind in (("draw", 1, int), ("maps", 2, int), ("effort", 1, float), ("jobs", 11, int)): a.add_argument("--" + name, type=kind, default=value)
a = a.parse_args(); bad = []
KIND = "plain, limits, most regions, two pieces, uneven prices, star, weights".split(", ")

def interval(d):
    r = random.Random(1); m = sorted(statistics.mean(r.choices(d, k=len(d))) for _ in range(4000)); return statistics.mean(d), m[100], m[3899]

with tempfile.TemporaryDirectory() as d:
    d = Path(d); (d / "src").mkdir()
    tar = subprocess.run(["git", "archive", a.revision, "core/src"], cwd=ROOT, check=True, capture_output=True).stdout; subprocess.run(["tar", "xf", "-", "-C", str(d / "src")], input=tar, check=True)
    for name, src in (("old", d / "src/core/src"), ("new", ROOT / "core/src")): subprocess.run(["c++", "-std=c++14", "-O2", "-I", str(src), "-o", str(d / name), str(ROOT / "core/tests/same.cpp"), str(src / "geoseam.cpp"), "-pthread"], check=True)
    def run(version, case, scale, draw, seed, cores): return subprocess.run([str(d / version), str(case), "1000", str(scale), str(draw), str(seed), str(cores)], check=True, capture_output=True, text=True).stdout.split()
    cost = lambda r: __import__("struct").unpack(">d", bytes.fromhex(r[3]))[0]
    commit = subprocess.run(["git", "rev-parse", a.revision], cwd=ROOT, check=True, capture_output=True, text=True).stdout.strip()
    kept = Path(tempfile.gettempdir()) / f"geoseam-cores-{commit[:12]}-{__import__('zlib').crc32((ROOT / 'core/tests/same.cpp').read_bytes()):08x}.json"
    known = json.loads(kept.read_text()) if kept.exists() else {}
    def many(jobs, workers):
        def one(j):
            if j[0] != "old": return run(*j)
            key = " ".join(map(str, j[1:]))
            if key not in known: known[key] = run(*j)
            return known[key]
        with ThreadPoolExecutor(workers) as ex: out = list(ex.map(one, jobs))
        kept.write_text(json.dumps(known)); return out

    if a.part in ("", "quality"):
        # "again" is the old version with another seed: how much two searches differ by chance alone
        todo = [(3 * k + m % 3, a.draw + m // 3) for k in range(22) for m in range(a.maps)]
        order = sorted(range(len(todo)), key=lambda i: -(todo[i][0] // 3 in (9, 10, 14)))   # the long ones first
        jobs = [(v, todo[i][0], -a.effort, todo[i][1], s, 1) for i in order for v, s in (("old", 0), ("old", 1), ("new", 0), ("new", 1))]
        out = many(jobs, a.jobs); diff, chance, rows = [], [], {}
        for j in range(0, len(out), 4):
            o, again, n, n2 = out[j:j + 4]; case = jobs[j][1]
            got = [r[1] == "0" for r in (o, again, n, n2)]; key = KIND[int(o[11])]
            row = rows.setdefault(key, {"d": [], "valid": [0, 0], "k": [0, 0], "t": [0, 0]})
            row["valid"][0] += got[0] + got[1]; row["valid"][1] += got[2] + got[3]; row["k"][0] += int(o[7]) + int(again[7]); row["k"][1] += int(n[7]) + int(n2[7])
            row["t"][0] += float(o[-1]) + float(again[-1]); row["t"][1] += float(n[-1]) + float(n2[-1])
            if all(got) and (key != "most regions" or len({r[7] for r in (o, again, n, n2)}) == 1):
                x = (cost(n) + cost(n2) - cost(o) - cost(again)) / 2; row["d"].append(x); diff.append(x); chance.append(abs(cost(o) - cost(again)))
        print("extra cost of the new version, percentage points of variation; two searches on each map\n\nkind             maps    mean   worst   valid old/new   regions old/new   seconds old/new")
        for key, r in rows.items(): print(f"{key:15s} {len(r['d']):5d} {statistics.mean(r['d'] or [0]):7.3f} {max(r['d'] or [0]):7.3f}   {r['valid'][0]:5d} {r['valid'][1]:5d}     {r['k'][0]:6d} {r['k'][1]:6d}      {r['t'][0]:7.1f} {r['t'][1]:7.1f}")
        m, lo, hi = interval(diff); print(f"\nall {len(diff)} maps: {m:+.3f} [{lo:+.3f}, {hi:+.3f}]; two seeds of the old version differ by {statistics.mean(chance):.3f} on average")
    if a.part in ("", "same"):
        cases = [c for c in range(72) if c % 3 == a.draw % 3]; cores = (1, 2, 3, 4, 7)
        out = many([("new", c, .15, a.draw, 0, k) for c in cases for k in cores], 4)
        for i, c in enumerate(cases):
            if len({tuple(r[1:7]) for r in out[5 * i:5 * i + 5]}) > 1: bad.append(c)
        print(f"\nat 1, 2, 3, 4 and 7 cores: " + (f"DIFFERENT in cases {bad}" if bad else f"all {len(cases)} answers the same, bit for bit"))
    if a.part in ("", "speed"):
        cases = [6, 18, 21, 27, 33, 39, 45]; print("\nplaces   variables  kind            old s  1 core  2 cores  4 cores  8 cores")
        gain = {1: [], 2: [], 4: [], 8: []}
        for c in cases:
            o = run("old", c, -a.effort / 3, a.draw, 0, 1); r = {k: run("new", c, -a.effort / 3, a.draw, 0, k) for k in gain}; t = {k: float(r[k][-1]) for k in gain}
            for k in gain: gain[k].append(math.log(float(o[-1]) / t[k]))
            print(f"{o[8]:>6s} {o[9]:>11s}  {KIND[int(o[11])]:14s} {float(o[-1]):6.2f} {t[1]:7.2f} {t[2]:8.2f} {t[4]:8.2f} {t[8]:8.2f}")
        print("times as fast as the old version, geometric mean: " + ", ".join(f"{math.exp(statistics.mean(v)):.2f} at {k}" for k, v in gain.items()))
raise SystemExit(bool(bad))
