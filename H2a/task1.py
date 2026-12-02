import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import root_scalar

T_c = 905

def P_zero(P,T):
    return P-np.tanh(T_c*P/T)

T_min = 1
T_max = 1000
P = []

T = np.arange(T_min,T_max,1)

for temp in T:
    if(temp<T_c):
        root = root_scalar(P_zero, args = (temp,), bracket = [1e-6,1])
        P.append(root.root)
    else:
        P.append(0)

plt.plot(T,P)
plt.xlabel("T (K)")
plt.ylabel("P(T)")
plt.tight_layout()
plt.savefig("plots/task1/PT.png")
plt.cla()

U = []
E_cucu = -436 * 1e-3
E_cuzn = -294 * 1e-3
E_znzn = -113 * 1e-3
delta_E = E_cucu + E_znzn - 2*E_cuzn
E_0 = 2*(E_cucu+E_znzn+2*E_cuzn)

for p in P:
    U.append(E_0-2*p**2*delta_E)

N = 8
U = np.array(U)
U*=N

plt.plot(T,U, label = f"N = {N}")
plt.xlabel("T (K)")
plt.ylabel("U(T) (eV)")
plt.legend()
plt.tight_layout()
plt.savefig("plots/task1/UT.png")
plt.cla()

C = np.gradient(U)
plt.plot(T,C, label = f"N = {N}")
plt.xlabel("T (K)")
plt.ylabel("C(T) (eV/K)")
plt.legend()
plt.tight_layout()
plt.savefig("plots/task1/CT.png")
plt.cla()




