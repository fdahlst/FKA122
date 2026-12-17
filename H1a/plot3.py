import numpy as np
import matplotlib.pyplot as plt

temperatures = np.genfromtxt("data/task3/temperatures.csv",delimiter=",")
pressures = np.genfromtxt("data/task3/pressures.csv",delimiter=",")
end_positions = np.genfromtxt("data/task3/end_positions.csv", delimiter = ",")
positions = np.genfromtxt("data/task3/positions.csv", delimiter = ",")
lattice_const = np.genfromtxt("data/task3/lattice_constant.csv", delimiter = ",")


size = 15
t = np.linspace(0,30,len(temperatures))

plt.plot(t,lattice_const)
plt.xlabel("time (ps)",fontsize=size)
plt.ylabel("Lattice constant (Å)",fontsize=size)
plt.vlines(10,min(lattice_const),4.5, color="black")
plt.ylim(4,4.5)
plt.tight_layout()
plt.savefig("plots/task3/lattice_const.png")
plt.cla()

plt.plot(t,temperatures)
plt.xlabel("time (ps)",fontsize=size)
plt.ylabel("temperature (K)",fontsize=size)
plt.vlines(10,min(temperatures),max(temperatures), color="black")
plt.tight_layout()
plt.savefig("plots/task3/temp.png")
plt.cla()

plt.plot(t,pressures)
plt.xlabel("time (ps)",fontsize=size)
plt.ylabel("pressures (eV/Å^3)",fontsize=size)
plt.vlines(10,min(pressures),max(pressures),color="black")
plt.tight_layout()
plt.savefig("plots/task3/pressures.png")
plt.cla()


plt.figure(figsize=(12, 12))
plt.subplot(3,1,1)
plt.plot(t, positions[:,0]-positions[0,0])
plt.plot(t, positions[:,3]-positions[0,3])
plt.plot(t, positions[:,6]-positions[0,6])
plt.ylabel("displacement (Å)",fontsize = size)
plt.xlabel("time (ps)",fontsize = size)
plt.title("x")
plt.vlines(10,-1,1,color="black")

plt.subplot(3,1,2)
plt.plot(t, positions[:,1]-positions[0,1])
plt.plot(t, positions[:,4]-positions[0,4])
plt.plot(t, positions[:,7]-positions[0,7])
plt.ylabel("displacement (Å)",fontsize = size)
plt.xlabel("time (ps)",fontsize = size)
plt.title("y")
plt.vlines(10,-1,1,color="black")

plt.subplot(3,1,3)
plt.plot(t, positions[:,2]-positions[0,2])
plt.plot(t, positions[:,5]-positions[0,5])
plt.plot(t, positions[:,8]-positions[0,8])
plt.ylabel("displacement (Å)",fontsize = size)
plt.xlabel("time (ps)",fontsize = size)
plt.title("z")

plt.vlines(10,-1,1,color="black")
plt.tight_layout()
plt.savefig("plots/task3/displacement.png")

print(f"Average temp: {np.median(temperatures[10000:])}")
print(f"Average pressure: {np.median(pressures[10000:])}")
print(f"Average lattice constant: {np.median(lattice_const[10000:])}")

