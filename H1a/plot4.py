import numpy as np
import matplotlib.pyplot as plt

temperatures = np.genfromtxt("data/task4/temperatures.csv",delimiter=",")
pressures = np.genfromtxt("data/task4/pressures.csv",delimiter=",")
end_positions = np.genfromtxt("data/task4/end_positions.csv", delimiter = ",")
#positions = np.genfromtxt("data/task4/positions.csv", delimiter = ",")
lattice_const = np.genfromtxt("data/task4/lattice_constant.csv", delimiter = ",")
'''

size = 15
t = np.linspace(0,30,len(temperatures))

plt.plot(t,lattice_const)
plt.xlabel("time (ps)",fontsize=size)
plt.ylabel("Lattice constant (Å)",fontsize=size)
plt.vlines(10,min(lattice_const),4.5, color="black")
plt.ylim(4,4.5)
plt.savefig("plots/task4/lattice_const.png")
plt.cla()

plt.plot(t,temperatures)
plt.xlabel("time (ps)",fontsize=size)
plt.ylabel("temperature (K)",fontsize=size)
plt.vlines(10,min(temperatures),max(temperatures), color="black")
plt.savefig("plots/task4/temp.png")
plt.cla()

plt.plot(t,pressures)
plt.xlabel("time (ps)",fontsize=size)
plt.ylabel("pressures (eV/Å^3)",fontsize=size)
plt.vlines(10,min(pressures),max(pressures),color="black")
plt.savefig("plots/task4/pressures.png")
plt.cla()


plt.figure(figsize=(12, 12))
plt.subplot(3,1,1)
plt.plot(t, positions[:,0]-positions[0,0])
plt.plot(t, positions[:,3]-positions[0,3])
plt.plot(t, positions[:,6]-positions[0,6])
plt.ylabel("displacement (Å)",fontsize = size)
plt.xlabel("time (ps)",fontsize = size)
plt.title("x")
plt.vlines(10,-10,10,color="black")

plt.subplot(3,1,2)
plt.plot(t, positions[:,1]-positions[0,1])
plt.plot(t, positions[:,4]-positions[0,4])
plt.plot(t, positions[:,7]-positions[0,7])
plt.ylabel("displacement (Å)",fontsize = size)
plt.xlabel("time (ps)",fontsize = size)
plt.title("y")
plt.vlines(10,-10,10,color="black")

plt.subplot(3,1,3)
plt.plot(t, positions[:,2]-positions[0,2])
plt.plot(t, positions[:,5]-positions[0,5])
plt.plot(t, positions[:,8]-positions[0,8])
plt.ylabel("displacement (Å)",fontsize = size)
plt.xlabel("time (ps)",fontsize = size)
plt.title("z")

plt.vlines(10,-10,10,color="black")
plt.tight_layout()
plt.savefig("plots/task4/displacement.png")
'''

print(f"Average temp: {np.mean(temperatures[20000:])}")
print(f"Average pressure: {np.mean(pressures[20000:])}")
print(f"lattice constant: {np.mean(lattice_const[20000])}")

