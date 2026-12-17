import numpy as np
import matplotlib.pyplot as plt

q, S_q = np.loadtxt("data/task7/sq.csv", delimiter=",", unpack=True)

plt.plot(q, S_q, linewidth=1.5, label="S(q)")
size = 15

plt.xlabel("q (Å^-1)", fontsize=size)
plt.ylabel("S(q)",fontsize=size)
plt.xlim(0, q[-1])
plt.ylim(bottom=0)
plt.tight_layout()
plt.savefig("plots/task7/sq.png")
