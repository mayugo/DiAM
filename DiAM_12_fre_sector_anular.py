"""Fre de disc amb pastilles de sector anular (desgast uniforme).

DiAM - Disseny i assaig de màquines (UdG)
- Solució analítica de pa, F, re i rbar.
- Integració numèrica genèrica sobre una malla cartesiana amb màscara:
  la forma de la pastilla és la funció dins(x, y) i la llei de pressió p(x, y).
- Estudi paramètric variant el radi interior ri, amb un bucle que troba
  el mínim de la pressió màxima.
- Anàlisi tèrmica d'una frenada.
"""
import numpy as np
import matplotlib.pyplot as plt

# %% Dades
ri = 100.0        # mm, radi interior de la pastilla
ro = 140.0        # mm, radi exterior de la pastilla
theta = 68.0      # graus, angle del sector
f = 0.37          # coeficient de fricció dinàmic
Tt = 1500e3       # N·mm, parell de frenada total (dues pastilles)

I_eq = 12.0       # kg·m2, moment d'inèrcia equivalent del sistema que s'atura
n_0 = 1500.0      # min-1, velocitat inicial del disc
m_d = 8.0         # kg, massa del disc
C_p = 500.0       # J/(kg·°C), calor específica de l'acer

h = 0.5           # mm, mida de les cel·les de la malla

T = Tt / 2                              # N·mm, parell de cada pastilla
theta1 = np.deg2rad(90 - theta / 2)     # rad, pastilla simètrica respecte de l'eix y
theta2 = np.deg2rad(90 + theta / 2)     # rad


# %% Solució analítica
def fre_analitic(ri, ro, theta1, theta2, f, T):
    """Solució analítica amb desgast uniforme (p = pa*ri/r)."""
    dth = theta2 - theta1
    pa = 2 * T / (dth * f * ri * (ro**2 - ri**2))
    F = dth * pa * ri * (ro - ri)
    re = (ro + ri) / 2
    rb = (np.cos(theta1) - np.cos(theta2)) / dth * re
    return pa, F, re, rb


# %% Integració numèrica genèrica
def fre_numeric(dins, pres, caixa, f, T, h):
    """Integració sobre una malla cartesiana amb màscara.

    dins(X, Y)  -> True als punts de la pastilla (geometria)
    pres(X, Y)  -> pressió amb pa = 1 (llei de pressió)
    caixa       -> (xmin, xmax, ymin, ymax), rectangle que conté la pastilla
    """
    xmin, xmax, ymin, ymax = caixa
    nx = int(np.ceil((xmax - xmin) / h))
    ny = int(np.ceil((ymax - ymin) / h))
    x = xmin + (np.arange(nx) + 0.5) * h      # centres de les cel·les
    y = ymin + (np.arange(ny) + 0.5) * h
    X, Y = np.meshgrid(x, y)
    M = dins(X, Y)                             # màscara
    R = np.hypot(X, Y)                         # distància r al centre: sqrt(X**2 + Y**2), mòdul de (X,Y)
    P = np.where(M, pres(X, Y), 0.0)
    dA = h * h
    SA = np.sum(M) * dA
    SF = np.sum(P) * dA
    ST = np.sum(f * P * R) * dA
    SM = np.sum(P * Y) * dA
    pa = T / ST
    F = pa * SF
    re = T / (f * F)
    rb = pa * SM / F
    return SA, pa, F, re, rb


# geometria i llei de pressió del sector anular (desgast uniforme)
def sector(ri, ro, theta1, theta2):
    """Retorna la funció dins(X, Y), la llei de pressió p(X, Y) i la caixa."""
    def dins(X, Y):
        R = np.hypot(X, Y)      # distància r al centre: sqrt(X**2 + Y**2), mòdul de (X,Y)
        t = np.arctan2(Y, X)    # angle respecte de l'eix x
        return (R >= ri) & (R <= ro) & (t >= theta1) & (t <= theta2)

    def pres(X, Y):
        return ri / np.hypot(X, Y)  # p = ri/r, amb r = sqrt(X**2 + Y**2)

    caixa = (ro * np.cos(theta2), ro * np.cos(theta1),
             ri * min(np.sin(theta1), np.sin(theta2)), ro)
    return dins, pres, caixa

# %% Cas base: analític i numèric
pa, F, re, rb = fre_analitic(ri, ro, theta1, theta2, f, T)
A_an = (theta2 - theta1) * (ro**2 - ri**2) / 2
dins, pres, caixa = sector(ri, ro, theta1, theta2)
A_n, pa_n, F_n, re_n, rb_n = fre_numeric(dins, pres, caixa, f, T, h)

print(f"Cas base: ri = {ri:g} mm, ro = {ro:g} mm, theta = {theta:g} graus, h = {h:g} mm")
print(f"{'':6s} {'Analític':>12s} {'Numèric':>12s}")
print(f"{'A':6s} {A_an:12.0f} {A_n:12.0f}   mm2")
print(f"{'pa':6s} {pa:12.3f} {pa_n:12.3f}   MPa")
print(f"{'F':6s} {F:12.1f} {F_n:12.1f}   N")
print(f"{'re':6s} {re:12.1f} {re_n:12.1f}   mm")
print(f"{'rbar':6s} {rb:12.1f} {rb_n:12.1f}   mm")

# %% Estudi paramètric: bucle en ri i cerca del mínim de pa
ri_min, ri_max, d_ri = 40.0, 120.0, 1.0      # mm
ri_v = np.arange(ri_min, ri_max + d_ri / 2, d_ri)
pa_v, F_v, re_v, rb_v = (np.zeros_like(ri_v) for _ in range(4))
pa_best, ri_best = np.inf, None
for k, r_int in enumerate(ri_v):
    # mateix càlcul numèric que el cas base, amb el radi interior r_int
    dins_k, pres_k, caixa_k = sector(r_int, ro, theta1, theta2)
    _, pa_v[k], F_v[k], re_v[k], rb_v[k] = fre_numeric(dins_k, pres_k, caixa_k, f, T, h)
    if pa_v[k] < pa_best:                    # guarda el mínim
        pa_best, ri_best = pa_v[k], r_int

print(f"\nBucle (pas {d_ri:g} mm): mínim de pa a ri = {ri_best:.0f} mm, pa = {pa_best:.2f} MPa")

# comprovació amb el mínim analític, ri = ro/sqrt(3)
ri_opt = ro / np.sqrt(3)
pa_opt = fre_analitic(ri_opt, ro, theta1, theta2, f, T)[0]
print(f"Analític: ri = ro/sqrt(3) = {ri_opt:.1f} mm, pa = {pa_opt:.2f} MPa")

# %% Anàlisi tèrmica d'una frenada
w_0 = 2 * np.pi * n_0 / 60            # rad/s
E = 0.5 * I_eq * w_0**2               # J
t_f = I_eq * w_0 / (Tt * 1e-3)        # s, parell constant
P_0 = Tt * 1e-3 * w_0                 # W
P_m = E / t_f                         # W
dT = E / (m_d * C_p)                  # °C
print(f"\nFrenada: E = {E/1e3:.1f} kJ, t_f = {t_f:.2f} s, P_0 = {P_0/1e3:.0f} kW, "
      f"P_mitjana = {P_m/1e3:.0f} kW, dT = {dT:.1f} °C")

# %% Figura 1: pa i F
fig1, ax1 = plt.subplots()
ax1.plot(ri_v, pa_v, color="tab:blue", lw=1.5)
ax1.plot(ri_best, pa_best, "o", color="tab:blue")
ax1.set_xlabel(r"$r_i$ [mm]")
ax1.set_ylabel(r"$p_a$ [MPa]", color="tab:blue")
ax1.tick_params(axis="y", colors="tab:blue")
ax1.grid(True, alpha=0.3)
ax2 = ax1.twinx()
ax2.plot(ri_v, F_v / 1e3, color="tab:orange", lw=1.5)
ax2.set_ylabel(r"$F$ [kN]", color="tab:orange")
ax2.tick_params(axis="y", colors="tab:orange")
fig1.tight_layout()
fig1.savefig("FRE_pa_F.pdf")

# %% Figura 2: re i rbar
fig2, ax = plt.subplots()
ax.plot(ri_v, re_v, lw=1.5, label=r"$r_e$")
ax.plot(ri_v, rb_v, lw=1.5, label=r"$\bar{r}$")
ax.set_xlabel(r"$r_i$ [mm]")
ax.set_ylabel(r"$r$ [mm]")
ax.legend(loc="lower right")
ax.grid(True, alpha=0.3)
fig2.tight_layout()
fig2.savefig("FRE_erres.pdf")

plt.show()
