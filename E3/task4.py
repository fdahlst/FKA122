import numpy as np
import matplotlib.pyplot as plt

v_high = np.genfromtxt("data/task3/velocities_high_1.csv", delimiter = ",")
v_low = np.genfromtxt("data/task3/velocities_low_1.csv", delimiter = ",")

dt = 0.05
M = 200;
v_h = v_high[::50]
v_l = v_low[::50]

seg_length =int(len(v_h)/M)
print(seg_length)
freqs = np.fft.rfftfreq(seg_length,dt)
fft_high = np.zeros(len(freqs))
fft_low = np.zeros(len(freqs))
for i in range(M-1):
    fft_high += np.abs(np.fft.rfft(v_h[i*seg_length:(i+1)*seg_length]))
    fft_low += np.abs(np.fft.rfft(v_l[i*seg_length:(i+1)*seg_length]))

fft_high /= M
fft_low /= M

plt.plot(freqs,np.abs(fft_high)**2, label = "High")
plt.plot(freqs,np.abs(fft_low)**2, label = "Low")
plt.legend()
plt.xlabel("Frequency (KHz)")
plt.ylabel("Powerspectrum")
plt.xlim(0,10)
plt.title("dt = 0.05")
plt.savefig("plots/task4/5.png")
plt.cla()

dt = 0.025
freqs = np.fft.rfftfreq(seg_length,dt)
fft_high = np.zeros(len(freqs))
fft_low = np.zeros(len(freqs))
v_h = v_high[::25]
v_l = v_low[::25]
for i in range(M-1):
    fft_high += np.abs(np.fft.rfft(v_h[i*seg_length:(i+1)*seg_length]))
    fft_low += np.abs(np.fft.rfft(v_l[i*seg_length:(i+1)*seg_length]))

fft_high /= M
fft_low /= M

plt.plot(freqs,np.abs(fft_high)**2, label = "High")
plt.plot(freqs,np.abs(fft_low)**2, label = "Low")
plt.legend()
plt.xlabel("Frequency (KHz)")
plt.ylabel("Powerspectrum")
plt.xlim(0,10)
plt.title("dt = 0.025")
plt.savefig("plots/task4/25.png")
plt.cla()

