import numpy as np
import matplotlib.pyplot as plt
'''
energy = np.genfromtxt("data/task2/energies_400.csv", delimiter = ",")[10000:]
steps = range(len(energy))

plt.plot(steps,energy)
plt.xlabel("timesteps")
plt.ylabel("Energy (eV)")
plt.title("400 K")
plt.tight_layout()
plt.savefig("plots/task2/400.png")
plt.cla()

energy = np.genfromtxt("data/task2/energies_500.csv", delimiter = ",")[10000:]
steps = range(len(energy))

plt.plot(steps,energy)
plt.xlabel("timesteps")
plt.ylabel("Energy (eV)")
plt.title("500 K")
plt.tight_layout()
plt.savefig("plots/task2/500.png")
plt.cla()

energy = np.genfromtxt("data/task2/energies_700.csv", delimiter = ",")[10000:]
steps = range(len(energy))

plt.plot(steps,energy)
plt.xlabel("timesteps")
plt.ylabel("Energy (eV)")
plt.title("700 K")
plt.tight_layout()
plt.savefig("plots/task2/700.png")
plt.cla()

energy = np.genfromtxt("data/task2/energies_1000.csv", delimiter = ",")[10000:]
steps = range(len(energy))

plt.plot(steps,energy)
plt.xlabel("timesteps")
plt.ylabel("Energy (eV)")
plt.title("1000 K")
plt.tight_layout()
plt.savefig("plots/task2/1000.png")
plt.cla()
'''
energy = np.genfromtxt("data/task2/energies_906.csv", delimiter = ",")[10000:]
steps = range(len(energy))

plt.plot(steps,energy)
plt.xlabel("timesteps")
plt.ylabel("Energy (eV)")
plt.title("906 K")
plt.tight_layout()
plt.savefig("plots/task2/906.png")
plt.cla()
