import numpy as np
import matplotlib.pyplot as plt

q, S_q = np.loadtxt("data/task7/sq.csv", delimiter=",", unpack=True)

plt.plot(q, S_q, linewidth=1.5, label="S(q)")

plt.xlabel("q Å^-1)")
plt.ylabel("S(q)")
plt.xlim(0, q[-1])
plt.ylim(bottom=0)
plt.tight_layout()
plt.savefig("plots/task7/sq.png")
