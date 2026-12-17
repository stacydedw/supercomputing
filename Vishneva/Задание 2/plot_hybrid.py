import matplotlib.pyplot as plt

# Данные из results_hybrid.txt
procs = [4, 8, 16, 32, 64, 128, 256]
threads = [64, 32, 16, 8, 4, 2, 1]
time_hybrid = [1.579, 1.705, 1.475, 1.373, 1.126, 1.203, 1.113]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))

# График 1: время vs число MPI-процессов
ax1.plot(procs, time_hybrid, 'bo-', linewidth=2, markersize=8)
ax1.set_xlabel('Число MPI-процессов')
ax1.set_ylabel('Время (с)')
ax1.set_title('Время vs число MPI-процессов (256 ядер, 4 узла broadwell)')
ax1.grid(True)
ax1.set_xscale('log', base=2)
ax1.set_xticks(procs)
ax1.set_xticklabels([str(p) for p in procs])
for p, t in zip(procs, time_hybrid):
    ax1.annotate(f'{p}×{256//p}', (p, t), textcoords="offset points",
                 xytext=(0, 10), ha='center', fontsize=8)

# График 2: время vs число OpenMP-потоков
ax2.plot(threads, time_hybrid, 'rs-', linewidth=2, markersize=8)
ax2.set_xlabel('Число OpenMP-потоков на процесс')
ax2.set_ylabel('Время (с)')
ax2.set_title('Время vs число потоков (256 ядер, 4 узла broadwell)')
ax2.grid(True)
ax2.set_xscale('log', base=2)
ax2.set_xticks(threads)
ax2.set_xticklabels([str(t) for t in threads])
for t, time in zip(threads, time_hybrid):
    ax2.annotate(f'{256//t}×{t}', (t, time), textcoords="offset points",
                 xytext=(0, 10), ha='center', fontsize=8)

plt.tight_layout()
plt.savefig('plot_hybrid_v2.png', dpi=150)
plt.show()
print("saved plot_hybrid_v2.png")