import numpy as np
import matplotlib.pyplot as plt

L = np.array([16, 32, 64, 128, 256])
rho_c = np.array([0.563, 0.575, 0.583, 0.586, 0.589])

# Compute central differences for derivative approximation
d_rho_c = np.diff(rho_c) / np.diff(L)
L_mid = (L[:-1] + L[1:]) / 2

ln_d_rho_c = np.log(d_rho_c)
ln_L_mid = np.log(L_mid)

plt.plot(ln_L_mid, ln_d_rho_c, 'o-', label='ln(dρc/dL) vs ln(L)')
plt.xlabel("ln(L)")
plt.ylabel("ln(dρc/dL)")
plt.title("Figure 4: Slope gives 1 + 1/ν")
plt.grid(True)
plt.legend()
plt.show()
