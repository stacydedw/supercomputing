import re
import sys
from collections import defaultdict

path = sys.argv[1]
plot_prefix = sys.argv[2] if len(sys.argv) > 2 else None

runs = defaultdict(list)
for line in open(path):
    if not line.startswith("RESULT"):
        continue
    kv = dict(re.findall(r"(\w+)=(\S+)", line))
    key = (int(kv["procs"]), int(kv["threads"]))
    runs[key].append(float(kv["time"]))

rows = []
for (procs, threads), times in sorted(runs.items(), key=lambda kv: (kv[0][0] * kv[0][1], kv[0][0])):
    rows.append((procs, threads, procs * threads, min(times), sum(times) / len(times)))

base = rows[0]
base_cores, base_time = base[2], base[3]

print(f"{'procs':>5} {'thr':>4} {'cores':>6} {'t_min,s':>10} {'t_avg,s':>10} {'speedup':>8} {'effic.':>7}")
table = []
for procs, threads, cores, tmin, tavg in rows:
    speedup = base_time / tmin
    eff = speedup / (cores / base_cores)
    table.append((procs, threads, cores, tmin, speedup, eff))
    print(f"{procs:>5} {threads:>4} {cores:>6} {tmin:>10.3f} {tavg:>10.3f} {speedup:>8.2f} {eff:>7.2f}")

best = min(rows, key=lambda r: r[3])
print(f"\nbest: procs={best[0]} threads={best[1]} time={best[3]:.3f} s")

if plot_prefix:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    labels = [f"{p}x{t}" for p, t, *_ in table]
    cores = [r[2] for r in table]
    fig, axes = plt.subplots(1, 3, figsize=(15, 4))
    series = [("time, s", [r[3] for r in table]), ("speedup", [r[4] for r in table]),
              ("efficiency", [r[5] for r in table])]
    for ax, (name, ys) in zip(axes, series):
        ax.plot(cores, ys, "o-")
        ax.set_xlabel("cores")
        ax.set_ylabel(name)
        ax.grid(True)
        for x, y, lab in zip(cores, ys, labels):
            ax.annotate(lab, (x, y), textcoords="offset points", xytext=(0, 6), ha="center", fontsize=7)
    fig.tight_layout()
    fig.savefig(plot_prefix + ".png", dpi=150)
    print("saved", plot_prefix + ".png")