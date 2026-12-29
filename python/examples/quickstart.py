"""A 30 x 30 grid of places with two gradually changing values, divided into 12 regions."""
import numpy as np, geoseam

r = np.random.default_rng(1); s = 30; g = np.arange(s * s).reshape(s, s)
neighbours = np.vstack([np.c_[g[:, :-1].ravel(), g[:, 1:].ravel()], np.c_[g[:-1].ravel(), g[1:].ravel()]])
true = np.c_[np.sin(g.ravel() // s / 5), np.cos(g.ravel() % s / 6)]
first, second = (true + r.normal(size=true.shape) * .3 for _ in range(2))          # the same places, measured twice

labels = geoseam.regions(first, neighbours, k=12, seconds=3)
print("regions:", len(set(labels)), " problems:", geoseam.check(neighbours, labels, k=12))
print(f"variation left inside regions: {geoseam.cost(first, labels):.1f}% on the data used, {geoseam.cost(second, labels):.1f}% on the second measurement")
