"""Tables of this folder from the runs of run.py and those of v0.1.0: python study/results/0.2.0/summarise.py [runs.json]
With a file of runs it first writes real-maps.csv. Every map counts once; intervals come from drawing maps again 10,000 times."""
import csv, json, sys
from pathlib import Path
import numpy as np

here = Path(__file__).resolve().parent
names = {"geoseam": "geoSEAM", "geoseam-default": "geoSEAM, default options", "ward": "Ward (scikit-learn)", "redcap-azp": "AZP annealing from REDCAP", "skater": "SKATER"}
if len(sys.argv) > 1:
    rows = json.load(open(sys.argv[1]))
    with open(here / "real-maps.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n"); w.writerow("map regions made_from method problem data_used second_measurement seconds".split())
        for r in rows: w.writerow([r["map"], r["k"], r["made_from"], names[r["method"]], r["problem"], *(f"{r[c]:.4f}" if c in r else "" for c in ("used", "second")), r.get("seconds", "")])


def read(file):
    D = {}
    for r in csv.DictReader(open(file)):
        if r["data_used"] and not r.get("problem"): D.setdefault(r["method"], {})[r["map"], int(r["regions"]), int(r["made_from"])] = (float(r["data_used"]), float(r["second_measurement"]))
    return D


new, old = read(here / "real-maps.csv"), read(here.parent / "real-maps.csv"); draws = np.random.default_rng(1)


def lead(a, b, which):
    """How much less variation a leaves than b: mean, interval, maps ahead, maps, and the same in percent of what b leaves."""
    both = [q for q in a if q in b]; maps = sorted({q[0] for q in both})
    d = np.array([np.mean([b[q][which] - a[q][which] for q in both if q[0] == m]) for m in maps])
    s = np.array([100 * (1 - np.mean([a[q][which] for q in both if q[0] == m]) / np.mean([b[q][which] for q in both if q[0] == m])) for m in maps])
    i = draws.integers(0, len(maps), (10000, len(maps))); q = lambda v: np.percentile(v[i].mean(1), [2.5, 97.5])
    return f"{d.mean():.2f} [{q(d)[0]:.2f}, {q(d)[1]:.2f}] | {(d > 0).sum()} of {len(maps)} | {s.mean():.1f}% [{q(s)[0]:.1f}, {q(s)[1]:.1f}]", dict(zip(maps, d))


print("answers:", {m: len(v) for m, v in new.items()})
for title, a in (("no price on borders", new["geoSEAM"]), ("default options", new["geoSEAM, default options"])):
    print(f"\n{title}: lead in points | maps ahead | less variation left")
    for m in ("AZP annealing from REDCAP", "Ward (scikit-learn)", "SKATER"):
        for w, n in ((0, "data used"), (1, "second measurement")): print(f"  {m}, {n}: {lead(a, new[m], w)[0]}")
print("\n0.2.0 against v0.1.0, positive is better")
for m in ("geoSEAM", "AZP annealing from REDCAP", "Ward (scikit-learn)", "SKATER"):
    for w, n in ((0, "data used"), (1, "second measurement")):
        t, d = lead(new[m], old[m], w); print(f"  {m}, {n}: {t}", {k: round(float(v), 2) for k, v in d.items() if abs(v) > .15})

# The averages in the main README: variance explained on the second measurement, in the cases that every method answered.
shared = set.intersection(*(set(v) for v in new.values())); maps = sorted({q[0] for q in shared})
print(f"\naverage score, {len(shared)} cases on {len(maps)} maps")
for m, v in new.items(): print(f"  {m}: {np.mean([np.mean([100 - v[q][1] for q in shared if q[0] == a]) for a in maps]):.1f}")
