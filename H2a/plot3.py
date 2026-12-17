import numpy as np
import matplotlib.pyplot as plt

c = np.genfromtxt('data/task3/c.csv', delimiter = ',')
U = np.genfromtxt('data/task3/energies.csv', delimiter = ',')
p = np.genfromtxt('data/task3/p.csv', delimiter = ',')
r = np.genfromtxt('data/task3/r.csv', delimiter = ',')

s_c_block = np.genfromtxt('data/task3/S_c_block.csv', delimiter = ',')
s_p_block = np.genfromtxt('data/task3/S_p_block.csv', delimiter = ',')
s_r_block = np.genfromtxt('data/task3/S_r_block.csv', delimiter = ',')
s_u_block = np.genfromtxt('data/task3/S_u_block.csv', delimiter = ',')

s_c_corr= np.genfromtxt('data/task3/S_c_corr.csv', delimiter = ',')
s_p_corr= np.genfromtxt('data/task3/S_p_corr.csv', delimiter = ',')
s_r_corr= np.genfromtxt('data/task3/S_r_corr.csv', delimiter = ',')
s_u_corr= np.genfromtxt('data/task3/S_u_corr.csv', delimiter = ',')

N_temp = len(c)
min_temp = 300
dT = 10
temp = np.array(range(N_temp))*dT+min_temp

plt.plot(temp,c)
plt.ylabel("C (eV/K)")
plt.xlabel("Temperature (K)")
plt.tight_layout()
plt.savefig("plots/task3/c.png")
plt.cla()

plt.plot(temp,U)
plt.ylabel("U (eV)")
plt.xlabel("Temperature (K)")
plt.tight_layout()
plt.savefig("plots/task3/U.png")
plt.cla()

plt.plot(temp,p)
plt.ylabel("P")
plt.xlabel("Temperature (K)")
plt.tight_layout()
plt.savefig("plots/task3/p.png")
plt.cla()

plt.plot(temp,r)
plt.ylabel("r")
plt.xlabel("temperature (k)")
plt.tight_layout()
plt.savefig("plots/task3/r.png")
plt.cla()

plt.plot(temp,s_c_block, label = "Block")
plt.plot(temp, s_c_corr, label = "Correlation")
plt.ylabel("s")
plt.xlabel("temperature (k)")
plt.title("C")
plt.legend()
plt.tight_layout()
plt.savefig("plots/task3/s_c.png")
plt.cla()

plt.plot(temp,s_p_block, label = "Block")
plt.plot(temp, s_p_corr, label = "Correlation")
plt.ylabel("s")
plt.xlabel("temperature (k)")
plt.title("P")
plt.legend()
plt.tight_layout()
plt.savefig("plots/task3/s_p.png")
plt.cla()

plt.plot(temp,s_r_block, label = "Block")
plt.plot(temp, s_r_corr, label = "Correlation")
plt.ylabel("s")
plt.xlabel("temperature (k)")
plt.title("r")
plt.legend()
plt.tight_layout()
plt.savefig("plots/task3/s_r.png")
plt.cla()

plt.plot(temp,s_u_block, label = "block")
plt.plot(temp, s_r_corr, label = "Correlation")
plt.ylabel("s")
plt.xlabel("temperature (k)")
plt.legend()
plt.title("U")
plt.tight_layout()
plt.savefig("plots/task3/s_u.png")
plt.cla()

plt.plot(temp,s_c_corr)
plt.ylabel("s")
plt.xlabel("temperature (k)")
plt.title("C, Correlation function")
plt.tight_layout()
plt.savefig("plots/task3/s_c_corr.png")
plt.cla()

plt.plot(temp,s_p_corr)
plt.ylabel("s")
plt.xlabel("temperature (k)")
plt.title("P, Correlation function")
plt.tight_layout()
plt.savefig("plots/task3/s_p_corr.png")
plt.cla()

plt.plot(temp,s_r_corr)
plt.ylabel("s")
plt.xlabel("temperature (k)")
plt.title("r, Correlation function")
plt.tight_layout()
plt.savefig("plots/task3/s_r_corr.png")
plt.cla()

plt.plot(temp,s_u_corr)
plt.ylabel("s")
plt.xlabel("temperature (k)")
plt.title("U, Correlation function")
plt.tight_layout()
plt.savefig("plots/task3/s_U_corr.png")
plt.cla()








