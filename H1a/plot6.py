import numpy as np
import matplotlib.pyplot as plt

r, g_r = np.loadtxt("data/task6/gr.csv", delimiter=",", unpack=True)

plt.plot(r, g_r, linewidth=1.5, label="g(r)")

plt.xlabel("r (Å)")
plt.ylabel("g(r)")
plt.xlim(0, r[-1])
plt.ylim(bottom=0)
plt.legend()
plt.grid(alpha=0.3)
plt.tight_layout()
plt.savefig("plots/task6/plot.png")
