import numpy as np

kinetic = np.genfromtxt("data/task3/kinetic.csv",delimiter=",")[15000:]*256
potential = np.genfromtxt("data/task3/potential.csv",delimiter=",")[15000:]

delta_ek = (kinetic**2).mean() - kinetic.mean()**2
delta_ep = (potential**2).mean() - potential.mean()**2

N = 256
kb = 8.6171e-5
T = 500+273.15

CV_ek = 3*N*kb/2
CV_ek *= 1/(1-2*delta_ek/(3*N*kb**2*T**2))

CV_ep = 3*N*kb/2
CV_ep *= 1/(1-2*delta_ep/(3*N*kb**2*T**2))

print(delta_ek)
print(delta_ep)

print(f"CV_ek: {CV_ek}, CV_ep: {CV_ep}, diff: {CV_ek-CV_ep}")
