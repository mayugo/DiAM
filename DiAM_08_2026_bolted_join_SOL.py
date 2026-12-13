# -*- coding: utf-8 -*-
"""
DiAM - Exercici 08 (2026): junta cargolada d'un suport amb 4 perns (M8 i M10, qualitat 8.8, pas normal)
roscats a una bancada rigida.
Resolució de l'exercici (apartats 1 a 5) i figures:
   figures/DiAM_08_con_casos_M8.pdf i _M10.pdf   doble con de pressions dins de la peça per a cada cas
   figures/DiAM_08_diagrama_junta.pdf            repartiment de la càrrega entre pern i peces
"""
import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Polygon

# =============================================================
# DADES DEL PROBLEMA
# =============================================================
# casos: (a, b, c, d) = (alçada de la peça, separació dels perns, amplada, diàmetre del pern) [mm]
# ordre: 1.M8, 1.M10, 2.M8, 2.M10, 3.M8, 3.M10, 4.M8, 4.M10
CASOS = [(30, 30, 30, 8), (30, 30, 30, 10),
         (30, 40, 40, 8), (30, 40, 40, 10),
         (60, 30, 30, 8), (60, 30, 30, 10),
         (60, 40, 40, 8), (60, 40, 40, 10)]
# pern
At_bolts = {8: 36.6, 10: 58.0}      # mm2, àrea resistent At dels perns M8 i M10 de pas normal
Sp    = 580.0                    # MPa, tensió de prova (8.8, d <= 16 mm)
E     = 207e3                    # MPa, mòdul d'elasticitat de l'acer
L_serie = [10, 12, 16, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70, 80, 90, 100,
         110, 120, 130, 140, 150, 160, 180, 200]    # mm, longituds normalitzades (ISO 888)
# junta
K_DW   = 1.5                     # D_w = K_DW·d, diàmetre de contacte del cap
ANGLE  = 30.0                    # graus, semiangle del con de pressions
K_PREC = 0.75                    # F_i = K_PREC·F_p, precàrrega
# hipòtesis de repartiment de la força (apartat 1)
A_RIGIDA = 60                    # mm, a >= A_RIGIDA: hipòtesi 1 (peça rígida a flexió); si no, hipòtesi 2 (palanca)
KAP_1, KAP_2 = 0.25, 0.9         # P/P_T del pern més carregat a cada hipòtesi
# càrregues i factors de seguretat
PT_PROVA = 20e3                  # N, força total P_T de l'apartat 4
SF_MIN   = 1.5                   # factor de seguretat mínim de l'apartat 5
# figures
os.makedirs("figures", exist_ok=True)
YMAX, XMAX = 42.0, 60.0          # kN, escales de força del diagrama de la junta
HTS = {60: 88, 30: 57}           # mm, alçada de la vista dels cons segons a
HW  = (36, 52)                   # mm, semiample de la vista contra c i de la vista dels dos perns
BL, RD = "#1f4e79", "#c0392b"    # colors pern / peces

TG = np.tan(np.radians(ANGLE))

# =============================================================
# FUNCIONS
# =============================================================
def LT_of(Lb, d):
    """longitud roscada L_T; el pern és roscat fins al cap si la canya seria massa curta (ISO 4017)"""
    LT = 2*d + 6 if Lb <= 125 else (2*d + 12 if Lb <= 200 else 2*d + 25)
    return Lb if Lb <= LT + 4 else LT

def tria_Lb(a, d):
    """longitud normalitzada més curta amb una longitud enroscada a la bancada >= d"""
    return min(L for L in L_serie if L >= a + d)

def kcone(t, D, d):
    """rigidesa [N/mm] d'un tronc de con de gruix t i diàmetre menor D (forat de diàmetre d)"""
    return 0.5774*np.pi*E*d/np.log((1.155*t + D - d)*(D + d)/((1.155*t + D + d)*(D - d)))

def km_cons(l, Dw, d):
    """rigidesa de la junta amb el con complet: dos cons iguals de gruix l/2 en sèrie"""
    return kcone(l/2, Dw, d)/2

def km_tallat(l, Dw, d, W):
    """rigidesa de la junta amb el con tallat per l'espai lateral W (con + cilindre d'anell, tipus VDI 2230).
    Només és informatiu: la hipòtesi de l'exercici és el con complet."""
    t = l/2
    zW = (W - Dw)/(2*TG)                 # fondària on el con toca el límit lateral
    if zW >= t:
        return km_cons(l, Dw, d)
    kc = E*np.pi/4*(W**2 - d**2)/(t - zW)
    k1 = 1/(1/kcone(zW, Dw, d) + 1/kc) if zW > 1e-9 else kc
    return k1/2

def P_trenc(Fp, Fi, C):
    """càrrega P del pern que fa arribar F_b a F_p. Si la junta s'obre abans (P_0 < P_L), a partir
    de l'obertura el pern porta tota la càrrega (F_b = P) i trenca quan P = F_p."""
    P0 = Fi/(1 - C); PL = (Fp - Fi)/C
    return PL if PL <= P0 else Fp

def vista(ax, r, dos, hw):
    """dibuixa una vista dels cons de pressions: dos = True, vista dels dos perns; False, vista contra c"""
    d, Dw, a, b, c, l, Dm = r['d'], r['Dw'], r['a'], r['b'], r['c'], r['l'], r['Dmax']
    t = l/2; zb = l + 5
    col = "#c0392b" if r['tallat'] else "#2e7d32"
    wp = 2*b if dos else c                               # amplada de la peça representada
    ax.add_patch(Rectangle((-wp/2, -a), wp, a, fc="#f6d9b8", ec="k", lw=1.1))            # peça
    ax.add_patch(Rectangle((-wp/2, -zb), wp, zb - a, fc="#dddddd", ec="k", lw=0.9))      # bancada
    for x0 in ((-b/2, b/2) if dos else (0.0,)):
        up = [(x0 - Dw/2, 0), (x0 + Dw/2, 0), (x0 + Dm/2, -t), (x0 - Dm/2, -t)]
        lo = [(x0 - Dw/2, -l), (x0 + Dw/2, -l), (x0 + Dm/2, -t), (x0 - Dm/2, -t)]
        for poly in (up, lo):
            ax.add_patch(Polygon(poly, closed=True, fc=col, alpha=0.28, ec=col, lw=1.0))
        ax.add_patch(Rectangle((x0 - d/2, -l - 3), d, l + 3, fc="#b8b8b8", ec="k", lw=0.7))   # pern
        ax.add_patch(Rectangle((x0 - Dw/2, 0), Dw, 4, fc="#9a9a9a", ec="k", lw=0.7))          # cap
    for x in ((-b, 0, b) if dos else (-c/2, c/2)):
        ax.plot([x, x], [-zb, 7], "-.", c=BL, lw=0.9)                                         # límit lateral
    ax.plot([-wp/2, wp/2], [-t, -t], ":", c="k", lw=0.6)                                      # pla mig
    ax.set_xlim(-hw, hw); ax.set_ylim(-HTS[a] + 12, 10)
    ax.set_aspect("equal", adjustable="box")
    ax.tick_params(labelsize=10)
    return col

# =============================================================
# APARTATS 1 a 3) Força que rep cada pern, longitud del pern, rigideses i precàrrega
# =============================================================
cas = []
for a, b, c, d in CASOS:
    At = At_bolts[d]; Ad = np.pi*d**2/4
    # apartat 1: hipòtesi de repartiment
    kap = KAP_1 if a >= A_RIGIDA else KAP_2        # P = kap·P_T (P: força sobre el pern més carregat)
    kf  = E*c*a**3/(4*b**3)                        # rigidesa a flexió de l'ala (voladís de llarg b), informatiu
    # apartat 2: longitud del pern
    Lb = tria_Lb(a, d); LT = LT_of(Lb, d)
    ld = Lb - LT                                   # longitud de la canya dins la junta
    l  = a + d/2                                   # longitud de la junta (el con de sota comença d/2 per sota)
    lt = l - ld                                    # longitud roscada dins la junta
    # apartat 3: rigideses, constant de rigidesa i precàrrega
    Dw = K_DW*d
    kb = 1/(ld/(Ad*E) + lt/(At*E))                 # N/mm, pern (canya i rosca en sèrie)
    km = km_cons(l, Dw, d)                         # N/mm, peces (con complet)
    W  = min(b, c)                                 # espai lateral
    Dmax = Dw + l*TG                               # diàmetre màxim del con al pla mig
    tallat = Dmax > W                              # True: el con complet NO hi cap
    C  = kb/(kb + km)
    Fp = Sp*At; Fi = K_PREC*Fp
    # apartat 4: factors de seguretat per a P_T = PT_PROVA
    P   = kap*PT_PROVA                             # N, força sobre el pern més carregat
    P0  = Fi/(1 - C)                               # P que obre la junta (F_m = 0)
    PL  = P_trenc(Fp, Fi, C)                       # P que trenca el pern
    SF_0 = P0/P; SF_L = PL/P
    # apartat 5: P_T màxima. SF_0 i SF_L són inversament proporcionals a P_T: s'aïlla directament
    PTmax_0 = P0/(kap*SF_MIN); PTmax_L = PL/(kap*SF_MIN)
    PTmax = min(PTmax_0, PTmax_L)
    cas.append(dict(d=d, a=a, b=b, c=c, W=W, At=At, Ad=Ad, Dw=Dw, Lb=Lb, LT=LT, ld=ld, l=l, lt=lt, kb=kb, km=km,
                    km_tallat=km_tallat(l, Dw, d, W), Dmax=Dmax, tallat=tallat, C=C, Fp=Fp, Fi=Fi, kf=kf, kap=kap,
                    SF_0=SF_0, SF_L=SF_L, PTmax_0=PTmax_0, PTmax_L=PTmax_L, PTmax=PTmax))

# resultats per pantalla
print(" cas      a    b    c    W   Lb  LT   ld    l   lt  kb[kN/mm] km[kN/mm] km_tallat   cap?     C   kf/kb  P/P_T")
for i, r in enumerate(cas):
    print(f"{i//2+1}.M{r['d']:<3d} {r['a']:4.0f} {r['b']:4.0f} {r['c']:4.0f} {r['W']:4.0f} {r['Lb']:4d} {r['LT']:3.0f} "
          f"{r['ld']:4.0f} {r['l']:5.1f} {r['lt']:4.0f} {r['kb']/1e3:9.0f} {r['km']/1e3:9.0f} {r['km_tallat']/1e3:9.0f} "
          f"{'no' if r['tallat'] else 'si':>6s} {r['C']:6.3f} {r['kf']/r['kb']:6.1f} {r['kap']:6.2f}")
print(f"\nFactors de seguretat amb P_T = {PT_PROVA/1e3:.0f} kN i P_T màxima amb SF = {SF_MIN}:")
print(" cas      kap     SF_L     SF_0 PTmax_L PTmax_0 PTmax[kN]")
for i, r in enumerate(cas):
    print(f"{i//2+1}.M{r['d']:<3d} {r['kap']:5.2f} {r['SF_L']:8.2f} {r['SF_0']:8.2f} {r['PTmax_L']/1e3:7.1f} {r['PTmax_0']/1e3:7.1f} {r['PTmax']/1e3:9.1f}")
for d in (8, 10):
    r0 = [r for r in cas if r['d'] == d][0]
    print(f"M{d}: Fp = {r0['Fp']/1e3:.2f} kN, Fi = {r0['Fi']/1e3:.2f} kN")

# =============================================================
# FIGURA 1) Doble con dins de la peça (una figura per mida de pern, a pàgina completa)
# 4 files (un cas per fila) x 2 vistes: dels dos perns (centre) i contra l'amplada c (dreta)
# =============================================================
for d in (8, 10):
    sel = [r for r in cas if r['d'] == d]
    fig = plt.figure(figsize=(8.2, 11.4))
    gs = fig.add_gridspec(4, 3, width_ratios=[30, 2*HW[1], 2*HW[0]], height_ratios=[HTS[q['a']] for q in sel],
                          wspace=0.02, hspace=0.30, left=0.01, right=0.98, top=0.97, bottom=0.05)
    for k, r in enumerate(sel):
        axt = fig.add_subplot(gs[k, 0]); axf = fig.add_subplot(gs[k, 1]); axc = fig.add_subplot(gs[k, 2], sharey=axf)
        axt.axis("off")
        axt.text(0.0, 0.97, f"cas {k+1}.M{d}", fontsize=13, fontweight="bold", va="top", transform=axt.transAxes)
        axt.text(0.0, 0.82, f"a = {r['a']:.0f} mm\nb = {r['b']:.0f} mm\nc = {r['c']:.0f} mm\nl = {r['l']:.0f} mm",
                 fontsize=11, va="top", transform=axt.transAxes, linespacing=1.5)
        col = vista(axc, r, False, HW[0]); vista(axf, r, True, HW[1])
        axc.tick_params(labelleft=False)
        axf.set_ylabel("z [mm]", fontsize=11)
        axf.set_title(f"cas {k+1}.M{d}:  $D_{{max}}$ = {r['Dmax']:.1f} mm  ({'no hi cap' if r['tallat'] else 'hi cap'})",
                      fontsize=12, loc="left", pad=3, color=col)
        if k == 3:
            axf.set_xlabel("vista dels dos perns (separació b) [mm]", fontsize=11); axc.set_xlabel("vista contra c [mm]", fontsize=11)
    fig.savefig(f"figures/DiAM_08_con_casos_M{d}.pdf"); fig.savefig(f"figures/DiAM_08_con_casos_M{d}.png", dpi=150)
    plt.close(fig)

# =============================================================
# FIGURA 2) Diagrama de rigideses (esquerra) i de forces (dreta): una figura per geometria, cas k.M8 (dalt) i k.M10 (baix)
# =============================================================
plt.rcParams.update({'font.size': 15})
for g in range(4):                                         # geometries 1 a 4
    DMAX = max(cas[2*g + k]['Fp']/cas[2*g + k]['kb'] for k in (0, 1))*1.5   # mm, mateixa escala de desplaçaments
    fig, axs = plt.subplots(2, 2, figsize=(12, 9))
    for row, nom in enumerate(("M8", "M10")):
        r = cas[2*g + row]
        kb, km, Fi, Fp, C = r['kb'], r['km'], r['Fi'], r['Fp'], r['C']
        P0 = Fi/(1 - C)
        # ---- esquerra: rigideses (desplaçament del pern respecte de l'estat lliure, mm)
        ax = axs[row, 0]
        di = Fi/kb; dp = Fp/kb; ds = di + Fi/km             # precàrrega, F_b = F_p, separació (F_m = 0)
        Fs = kb*ds                                          # F_b a la separació
        ax.plot([0, ds], [0, Fs/1e3], c=BL, lw=2, label="pern  $k_b$")
        ax.plot([ds, dp], [Fs/1e3, Fp/1e3], c=BL, lw=2, ls="--")
        ax.plot([ds, dp], [Fs/1e3, Fp/1e3], "o", c=BL, ms=7)
        ax.plot([di, ds], [Fi/1e3, 0], c=RD, lw=2, label="peces  $k_m$")
        ax.plot([ds, DMAX], [0, 0], c=RD, lw=2, ls="--")    # F_m = 0 a partir d'aquí
        ax.plot([ds], [0], "o", c=RD, ms=7, clip_on=False)
        ax.axhline(Fp/1e3, c="k", ls="--", lw=1); ax.text(0.015*DMAX, Fp/1e3 + 0.5, "$F_p$", fontsize=16, ha="left")
        ax.axhline(Fi/1e3, c="k", ls="--", lw=1); ax.text(0.015*DMAX, Fi/1e3 + 0.5, "$F_i$", fontsize=16, ha="left")
        ax.axvline(ds, c=RD, ls="--", lw=1); ax.axvline(dp, c=BL, ls="--", lw=1)
        ax.plot([di], [Fi/1e3], "o", mfc="w", mec="k", mew=1.5, ms=8, zorder=5)
        ax.text(0.985, 0.04, f"$k_b$ = {kb/1e3:.0f} kN/mm\n$k_m$ = {km/1e3:.0f} kN/mm\nC = {C:.3f}", transform=ax.transAxes,
                fontsize=13, ha="right", va="bottom", linespacing=1.4)
        ax.set_xlabel("desplaçament $\\delta$ [mm]"); ax.set_ylabel("força [kN]")
        ax.text(0.04, 0.95, f"cas {g+1}.{nom}", transform=ax.transAxes, fontsize=15, fontweight="bold", va="top")
        ax.grid(alpha=0.3)
        ax.legend(loc="upper right", bbox_to_anchor=(0.99, 0.99), fontsize=13, ncol=2, columnspacing=1.0, handlelength=1.4)
        ax.set_xlim(0, DMAX); ax.set_ylim(0, YMAX); ax.set_box_aspect(YMAX/XMAX)
        # ---- dreta: forces en funció de la càrrega externa per pern P (mateixa escala en kN als dos eixos)
        ax = axs[row, 1]
        ax.plot([0, YMAX], [0, YMAX], c="0.6", lw=0.7)      # línia fina a 45 graus (F = P)
        ax.plot([0, P0/1e3], [Fi/1e3, P0/1e3], c=BL, lw=2, label="pern  $F_b$")
        ax.plot([P0/1e3, Fp/1e3], [P0/1e3, Fp/1e3], c=BL, lw=2, ls="--")   # separada: el pern porta tota la càrrega
        ax.plot([P0/1e3, Fp/1e3], [P0/1e3, Fp/1e3], "o", c=BL, ms=7)
        ax.plot([0, P0/1e3], [Fi/1e3, 0], c=RD, lw=2, label="peces  $F_m$")
        ax.plot([P0/1e3, XMAX], [0, 0], c=RD, lw=2, ls="--")
        ax.plot([P0/1e3], [0], "o", c=RD, ms=7, clip_on=False)
        ax.axhline(Fp/1e3, c="k", ls="--", lw=1); ax.text(0.98*XMAX, Fp/1e3 + 0.5, "$F_p$", fontsize=16, ha="right")
        ax.axhline(Fi/1e3, c="k", ls="--", lw=1); ax.text(0.98*XMAX, Fi/1e3 + 0.5, "$F_i$", fontsize=16, ha="right")
        ax.text(0.04, 0.95, f"cas {g+1}.{nom}", transform=ax.transAxes, fontsize=15, fontweight="bold", va="top")
        ax.text(0.97, 0.05, f"C = {C:.3f}", transform=ax.transAxes, fontsize=15, ha="right", va="bottom")
        ax.axvline(P0/1e3, c=RD, ls="--", lw=1); ax.axvline(Fp/1e3, c=BL, ls="--", lw=1)
        ax.plot([0], [Fi/1e3], "o", mfc="w", mec="k", mew=1.5, ms=8, zorder=5, clip_on=False)
        ax.set_xlabel("càrrega externa per pern $P$ [kN]"); ax.set_ylabel("força [kN]")
        ax.legend(loc="lower right", bbox_to_anchor=(0.99, 0.15), fontsize=13); ax.grid(alpha=0.3)
        ax.set_xlim(0, XMAX); ax.set_ylim(0, YMAX); ax.set_aspect("equal", adjustable="box")
    fig.tight_layout(); fig.savefig(f"figures/DiAM_08_diagrama_junta_{g+1}.pdf"); fig.savefig(f"figures/DiAM_08_diagrama_junta_{g+1}.png", dpi=150)
    plt.close(fig)
