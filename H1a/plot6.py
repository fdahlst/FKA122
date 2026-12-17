import numpy as np
import matplotlib.pyplot as plt

r, g_r = np.loadtxt("data/task6/gr.csv", delimiter=",", unpack=True)

plt.plot(r, g_r, linewidth=1.5, label="g(r)")
size = 15
plt.xlabel("r (Å)", fontsize=size)
plt.ylabel("g(r)",fontsize=size)
plt.xlim(0, r[-1])
plt.ylim(bottom=0)
plt.tight_layout()
plt.savefig("plots/task6/plot.png")


mask = r>3
rm = r[mask][np.argmin(g_r[mask])]
mask = r<rm
print(f"rm:{rm}")

integrand = g_r[mask]*4*np.pi*r[mask]**2
I = np.trapezoid(integrand ,r[mask],1e-3)
L = 4*4.238
n = 256/(L**3)
I*=n

print(f"I: {I}")
