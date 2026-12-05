# Copyright (c) d-SEAMS developers
"""Plot the lifetime CSV from the hydrogen-bond tutorial."""

import csv

import matplotlib.pyplot as plt

with open("lifetimes.csv", newline="") as source:
    rows = list(csv.DictReader(source))
lag = [float(row["lag_ps"]) for row in rows]
intermittent = [float(row["intermittent"]) for row in rows]
continuous = [float(row["continuous"]) for row in rows]
origins = [int(row["n_origins"]) for row in rows]

fig, (curves, samples) = plt.subplots(
    2,
    sharex=True,
    figsize=(6, 4.5),
    layout="constrained",
    height_ratios=[3, 1],
)
curves.plot(lag, intermittent, "o-", label="Intermittent", color="#0072B2")
curves.plot(lag, continuous, "s--", label="Continuous", color="#D55E00")
curves.set(ylabel="Fraction of starting bonds", ylim=(0, 1.05))
curves.legend(loc="lower left", frameon=False)
samples.plot(lag, origins, "o-", color="#555555")
samples.set(xlabel="Lag (ps)", ylabel="Origins", ylim=(0, None))
fig.savefig("lifetimes.svg")
