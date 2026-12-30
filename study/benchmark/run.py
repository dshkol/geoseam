"""geoSEAM against established methods on the real maps, scored on the data used and on a second measurement.

    python study/benchmark/run.py --maps chi-311,nyc-311 --jobs 4        # all 18 maps if --maps is left out
    python study/benchmark/run.py --methods geoseam,ward                 # without R

Regions are made from one measurement of a map and scored on the other, both ways round, for 8 regions, 20
regions and one region per 50 places. Every method gets the same time, 5 seconds plus 5 per 1,000 places.
The methods `redcap-azp` and `skater` need R with rgeoda."""
import argparse, gzip, json, subprocess, tempfile, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
import geoseam

ROOT = Path(__file__).resolve().parent.parent
NAMES = {"geoseam": "geoSEAM", "geoseam-default": "geoSEAM, default options", "ward": "Ward with contiguity (scikit-learn)", "redcap-azp": "AZP annealing from REDCAP (rgeoda)", "skater": "SKATER (rgeoda)"}


def ward(X, e, k, seconds, seed):
    from sklearn.cluster import AgglomerativeClustering
    n = len(X); m = coo_matrix((np.ones(len(e)), (e[:, 0], e[:, 1])), shape=(n, n))
    return AgglomerativeClustering(k, connectivity=m + m.T, linkage="ward").fit_predict(X)


def rgeoda(method):
    def run(X, e, k, seconds, seed):
        with tempfile.TemporaryDirectory() as d:
            np.savetxt(f"{d}/x.csv", X, delimiter=","); np.savetxt(f"{d}/e.csv", e + 1, fmt="%d", delimiter=",")
            subprocess.run(["Rscript", ROOT / "benchmark/rgeoda.R", method, d, str(k), str(seconds), str(seed)], check=True, capture_output=True, timeout=600 + 5 * seconds)
            return np.loadtxt(f"{d}/labels.csv", dtype=int)
    return run


# One core for geoSEAM, as the others have. With its default options it stops by effort and not by the clock.
METHODS = {"geoseam": lambda X, e, k, s, seed: geoseam.regions(X, e, k, simplicity=0, min_size=0, seconds=s, seed=seed, cores=1), "geoseam-default": lambda X, e, k, s, seed: geoseam.regions(X, e, k, min_size=0, seed=seed), "ward": ward, "redcap-azp": rgeoda("redcap-azp"), "skater": rgeoda("skater")}


def main():
    a = argparse.ArgumentParser(); a.add_argument("--maps"); a.add_argument("--methods", default=",".join(METHODS)); a.add_argument("--jobs", type=int, default=4); a.add_argument("--seed", type=int, default=1); a = a.parse_args()
    built = ROOT / "maps/built"; names = a.maps.split(",") if a.maps else [m["map"] for m in json.load(open(built / "maps.json"))]
    M = {m: [json.load(gzip.open(built / f"{m}.m{w}.json.gz", "rt")) for w in (0, 1)] for m in names}; methods = a.methods.split(","); jobs = []
    for m in names:
        n = M[m][0]["n"]; jobs += [(m, k, w, s) for k in sorted({8, 20, max(2, round(n / 50))}) for w in (0, 1) for s in methods]

    def one(q):
        m, k, w, s = q; X = [np.array(h["x"]) for h in M[m]]; e = np.array(M[m][0]["edges"]); t = time.time()
        try: g = METHODS[s](X[w], e, k, 5 + 5 * M[m][0]["n"] / 1000, a.seed)
        except (geoseam.NoDivision, subprocess.SubprocessError) as err: return dict(map=m, k=k, made_from=w, method=s, problem=f"{type(err).__name__}")
        bad = geoseam.check(e, g, k)
        return dict(map=m, k=k, made_from=w, method=s, problem="; ".join(bad), used=100 - geoseam.variance_explained(X[w], g), second=100 - geoseam.variance_explained(X[1 - w], g), seconds=round(time.time() - t, 1))
    out = ROOT / "benchmark/out"; out.mkdir(exist_ok=True)
    with ThreadPoolExecutor(a.jobs) as ex: rows = list(ex.map(one, jobs))
    (out / "runs.json").write_text(json.dumps(rows, indent=1)); D = {(r["map"], r["k"], r["made_from"], r["method"]): r for r in rows if not r["problem"]}
    for r in rows:
        if r["problem"]: print("not a valid answer:", r["map"], r["k"], r["method"], r["problem"])
    print("\nVariation left inside regions on the second measurement, %: mean over numbers of regions and both ways round\n")
    print("| map | " + " | ".join(NAMES[s] for s in methods) + " |\n|---|" + "--:|" * len(methods))
    for m in names:
        def mean(s): v = [D.get(q[:3] + (s,)) for q in jobs if q[0] == m and q[3] == s]; return f"{np.mean([r['second'] for r in v]):.2f}" if all(v) else ""
        print(f"| {m} | " + " | ".join(mean(s) for s in methods) + " |")


if __name__ == "__main__":
    main()
