### Genera estats de tensions aleatoris i els grafica
### J.A. Mayugo 2015 (versio Python)
import numpy as np
import matplotlib.pyplot as plt
from f_criteri_MC import f_criteri_MC   # o be copiar la funcio a l'inici d'aquest fitxer

## Dades problema
S_ut = 360    # MPa, resistencia a traccio
S_uc = 780    # MPa, resistencia a compressio
punts = 5000  # nombre d'estats de tensions aleatoris

## Genera estats plans de tensions aleatoris
rng = np.random.default_rng()
sigma_x  = rng.uniform(-S_uc, S_ut, punts)
sigma_y  = rng.uniform(-S_uc, S_ut, punts)
sigma_xy = rng.uniform(-S_ut, S_ut, punts)

## Tensions principals (cercle de Mohr) i coeficient de seguretat
centre = (sigma_x + sigma_y) / 2
radi = np.hypot((sigma_x - sigma_y) / 2, sigma_xy)
sigma_A, sigma_B = centre + radi, centre - radi
SF = np.array([f_criteri_MC(S_ut, S_uc, a, b)[0] for a, b in zip(sigma_A, sigma_B)])

## Grafica els punts que el criteri estima que no hi ha rotura
plt.rcParams.update({'font.size': 16})
fig, ax = plt.subplots()
for SF_min, SF_max, estil, etiqueta in [(1, 2, '.b', r'$1 \leq SF < 2$'),
                                        (2, 3, '.m', r'$2 \leq SF < 3$'),
                                        (3, np.inf, '.g', r'$SF \geq 3$')]:
    m = (SF >= SF_min) & (SF < SF_max)
    ax.plot(sigma_A[m], sigma_B[m], estil, markersize=5, label=etiqueta)
ax.set_xlabel(r'$\sigma_A$ [MPa]', fontsize=18)
ax.set_ylabel(r'$\sigma_B$ [MPa]', fontsize=18)
ax.legend(loc='upper left', fontsize=14)
fig.tight_layout()
fig.savefig('./figures/DiAM_test_criteria.pdf')
plt.show()