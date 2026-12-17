import numpy as np

kinetic = np.genfromtxt("data/task3/kinetic.csv",delimiter=",")[20000:]
potential = np.genfromtxt("data/task3/potential.csv",delimiter=",")[20000:]/256
print(len(kinetic))
delta_ek = (kinetic**2).mean() - kinetic.mean()**2
delta_ep = (potential**2).mean() - potential.mean()**2

N = 256
kb = 8.6171e-5
T = 500+273.15

CV_ek = 3*kb/2
CV_ek *= 1/(1-2*N*delta_ek/(3*kb**2*T**2))

CV_ep = 3*kb/2
CV_ep *= 1/(1-2*N*delta_ep/(3*kb**2*T**2))
print(delta_ek)
print(delta_ep)

eV_to_J = 1.602176634e-19
m_Al = 26.9815385e-3 / 6.02214076e23  # kg/atom
conv = eV_to_J / m_Al

print(f"CV_ek: {CV_ek} eV/(atom*K), CV_ep: {CV_ep} eV/(atom*K), diff: {CV_ek-CV_ep} eV/(atom*K)")
print(f"CV_ek: {CV_ek*conv} J/(kg*K), CV_ep: {CV_ep*conv} J/(kg*K), diff: {(CV_ek-CV_ep)*conv} J/(kg*K)")
