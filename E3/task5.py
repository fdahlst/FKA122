import numpy as np 
import matplotlib.pyplot as plt

v_high = np.genfromtxt("data/task3/velocities_high_1.csv", delimiter = ",")
v_low = np.genfromtxt("data/task3/velocities_low_1.csv", delimiter = ",")
M = 1000
dt = 0.001


c_high = np.zeros(M-1)
c_low = np.zeros(M-1)
c_high[0] = np.mean(v_high*v_high)
c_low[0] = np.mean(v_low*v_low)
for l in range(1,M-1):
    c_high[l] = np.mean(v_high[:-l]*v_high[l:])
    c_low[l] = np.mean(v_low[:-l]*v_low[l:])

plt.plot(dt*np.arange(M-1),c_high, label = "high")
plt.plot(dt*np.arange(M-1),c_low, label = "low")
plt.xlabel("Time (ms)")
plt.ylabel("Auto correlation function")
plt.legend()
plt.xlim(0,1)
plt.savefig("plots/task5/task5.png")
plt.cla()

n = 10000
freqs = np.fft.rfftfreq(n,dt)
fft_high = np.abs(np.fft.rfft(c_high, n=n))
fft_low = np.abs(np.fft.rfft(c_low,n=n))

plt.plot(freqs,fft_high, label = "high")
plt.plot(freqs,fft_low, label = "low")
plt.xlabel("frequency (kHz)")
plt.ylabel("Powerspectrum")
plt.legend()
plt.xlim(0,10)
plt.savefig("plots/task5/task6.png")
