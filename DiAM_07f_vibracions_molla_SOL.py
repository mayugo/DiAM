# -*- coding: utf-8 -*-
"""
DiAM - Disseny d'un ressort helicoïdal en un sistema excitat per la base
Resolució de l'exercici (apartats 1, 3, 4, 5 i 6)
"""
import numpy as np
import matplotlib.pyplot as plt

# =============================================================
# ESPECIFICACIONS DEL CAS
# =============================================================
m0   = 0.75      # kg, massa suspesa
f1   = 20.0      # Hz, freqüència del moviment de la bancada
y0   = 2.0       # mm, amplitud del moviment de la bancada
a    = 8.0       # mm, amplada de la làmina
b    = 2.2       # mm, gruix de la làmina
s    = 140.0     # mm, longitud efectiva a flexió de la làmina
c    = 32.0      # N·s/m, característica de l'esmorteïdor
Xobj = 1.2       # mm, amplitud de vibració objectiu
E    = 210e3     # MPa
G    = 74e3      # MPa
rho  = 7.85e-6   # kg/mm3
# molla
d    = 0.5       # mm, diàmetre del fil
D_d  = 6.0       # índex de la molla escollit, C = D/d
Lm   = 30.0      # mm, longitud de muntatge
F0   = 8.0       # N, força de pretensió
A_DM, B_DM = 1971.0, 322.0       # Sut = A - B ln(d), fil DM
SsaZ, SsmZ = 241.0, 379.0        # MPa, Zimmerli sense granallar
alpha_b = 0.5                    # condició d'extrems per al vinclament

# =============================================================
# FUNCIONS
# =============================================================
def k_lamina(a, b, s, E):
    """Rigidesa de la làmina en voladís [N/m]"""
    I = a*b**3/12
    return 3*E*I/s**3*1e3

def amplitud(keq, c, m0, w, y0):
    """Amplitud absoluta de la massa amb moviment de la base [mm]"""
    wn = np.sqrt(keq/m0)
    Om = w/wn
    z = c/(2*np.sqrt(keq*m0))
    return y0*np.sqrt((1 + (2*z*Om)**2)/((1 - Om**2)**2 + (2*z*Om)**2))

def keq_limit(c, m0, w, H):
    """Rigidesa equivalent que dona X/y0 = H (arrel positiva) [N/m]"""
    bb = 2*w**2*m0*H**2/(1 - H**2)
    cc = w**2*c**2 - w**4*m0**2*H**2/(1 - H**2)
    return (-bb + np.sqrt(bb**2 - 4*cc))/2

# =============================================================
# APARTAT 1) Sistema làmina - massa
# =============================================================
w  = 2*np.pi*f1
kl = k_lamina(a, b, s, E)
Xl = amplitud(kl, 0.0, m0, w, y0)
print(f"kl = {kl:.0f} N/m, wn = {np.sqrt(kl/m0):.2f} rad/s, X = {Xl:.2f} mm")

# =============================================================
# APARTAT 3) Rigidesa límit de la molla
# =============================================================
H = Xobj/y0
k_c0 = keq_limit(0.0, m0, w, H) - kl
k_c  = keq_limit(c,   m0, w, H) - kl
print(f"k (c=0) = {k_c0:.0f} N/m,  k (c={c:.0f}) = {k_c:.0f} N/m")

# =============================================================
# APARTAT 4) Disseny de la molla (amb k de c = 0)
# =============================================================
k  = k_c0/1000                    # N/mm
D  = D_d*d
Na = G*d**4/(8*D**3*k)
L0 = Lm + F0/k
print(f"D = {D:.1f} mm, Na = {Na:.1f}, L0 = {L0:.1f} mm")

# =============================================================
# APARTAT 5) Fatiga, vinclament i freqüència crítica
# =============================================================
Fmax, Fmin = F0 + k*Xobj, F0 - k*Xobj
Fm, Fa = (Fmax + Fmin)/2, (Fmax - Fmin)/2
KB  = (4*D_d + 2)/(4*D_d - 3)
tau = lambda F: KB*8*F*D/(np.pi*d**3)
Sut = A_DM - B_DM*np.log(d); Ssu = 0.67*Sut; Ssy = 0.45*Sut
Sse = SsaZ/(1 - (SsmZ/Ssu)**2)
r   = tau(Fa)/tau(Fm)
Ssa = r**2*Ssu**2/(2*Sse)*(-1 + np.sqrt(1 + (2*Sse/(r*Ssu))**2))
Lcr = np.pi*D/alpha_b*np.sqrt(2*(E - G)/(2*G + E))
mr  = np.pi*D*Na*np.pi*d**2/4*rho
fcr = 0.5*np.sqrt(k*1e3/mr)
print(f"SFe = {Ssy/tau(Fmax):.2f}, SFf = {Ssa/tau(Fa):.2f}, Lcr = {Lcr:.1f} mm, fcr = {fcr:.0f} Hz")

# =============================================================
# APARTAT 6) Implementació: resposta del sistema
# =============================================================
# (a) Amplitud en funció de la rigidesa de la molla
kk = np.linspace(0, 5000, 501)
plt.figure(figsize=(6.4, 4.2))
for cc_, ls, lab in [(0.0, '-', 'c = 0'), (c, '--', f'c = {c:.0f} N·s/m')]:
    plt.plot(kk, amplitud(kl + kk, cc_, m0, w, y0), ls, label=lab)
plt.axhline(Xobj, color='gray', lw=0.8)
plt.plot([k_c0, k_c], [Xobj, Xobj], 'ko')
plt.xlabel('Rigidesa de la molla, $k$ [N/m]')
plt.ylabel('Amplitud de $m_0$, $X$ [mm]')
plt.ylim(0, 3); plt.grid(alpha=0.3); plt.legend()
plt.tight_layout(); plt.savefig('Fig1_DiAM_vibracions_molla.pdf')

# (b) Resposta en freqüència del sistema amb la molla dissenyada
ff = np.linspace(0.5, 40, 800)
keq = kl + k_c0
plt.figure(figsize=(6.4, 4.2))
for cc_, ls, lab in [(0.0, '-', 'c = 0'), (c, '--', f'c = {c:.0f} N·s/m')]:
    plt.plot(ff, amplitud(keq, cc_, m0, 2*np.pi*ff, 1.0), ls, label=lab)
plt.axvline(f1, color='gray', lw=0.8); plt.axhline(H, color='gray', lw=0.8)
plt.xlabel('Freqüència de la bancada, $f$ [Hz]')
plt.ylabel('Transmissibilitat, $X/y_0$ [--]')
plt.ylim(0, 6); plt.grid(alpha=0.3); plt.legend()
plt.tight_layout(); plt.savefig('Fig2_DiAM_vibracions_molla.pdf')
