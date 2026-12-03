"""
¿Cuántas etapas de fractura conviene hacer?

Simulación de la difusión de presión en una roca de muy baja permeabilidad
(tipo Vaca Muerta) alrededor de un pozo horizontal con fracturas transversales.
Se comparan diseños con más o menos etapas en el mismo tramo de pozo: más
etapas suman superficie de contacto, pero las fracturas empiezan a competir
por la misma roca.

Ecuación de difusividad (2D, vista en planta):
    dp/dt = eta * (d2p/dx2 + d2p/dy2),   eta = k / (phi * mu * ct)

Uso:
    python fractura.py
Genera las figuras en ./figuras
"""

from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

# ----------------------------------------------------------------------------
# Propiedades del reservorio (valores representativos, no de un pozo real)
# ----------------------------------------------------------------------------
K = 1.0e-18          # m², permeabilidad efectiva (~1 microdarcy)
PHI = 0.08           # porosidad
MU = 5.0e-4          # Pa·s, viscosidad del petróleo (0,5 cP)
CT = 1.5e-9          # 1/Pa, compresibilidad total
H = 30.0             # m, espesor productivo
P_INI = 55e6         # Pa, presión inicial del reservorio
P_POZO = 20e6        # Pa, presión dentro de las fracturas
ETA = K / (PHI * MU * CT)

# ----------------------------------------------------------------------------
# Dominio: un tramo de 600 m de la rama horizontal
# ----------------------------------------------------------------------------
LARGO = 600.0        # m, a lo largo del pozo (x)
ANCHO = 500.0        # m, perpendicular al pozo (y)
DX = 2.0             # m
NX, NY = int(LARGO / DX), int(ANCHO / DX)
DT = 0.2 * DX**2 / ETA            # paso estable del esquema explícito
DIA = 86400.0
ANIOS = 5

# Diseños: misma semilongitud de fractura, distinto espaciamiento
XF = 100.0           # m, semilongitud de cada fractura
DISENOS = {
    "10 etapas": 10,
    "20 etapas": 20,
    "40 etapas": 40,
}

AQUI = Path(__file__).parent
FIG = AQUI / "figuras"
FIG.mkdir(exist_ok=True)
FONDO = "#0d0d12"
COLORES = ["#4cc9f0", "#f72585", "#ffd166"]


def mascara_fracturas(n_etapas):
    """Celdas ocupadas por las fracturas (presión fija = presión de pozo)."""
    xf = XF
    m = np.zeros((NY, NX), bool)
    espaciado = LARGO / n_etapas
    centro_y = NY // 2
    for j in range(n_etapas):
        ix = int(((j + 0.5) * espaciado) / DX)
        dy = int(xf / DX)
        m[centro_y - dy: centro_y + dy + 1, ix] = True
    return m, xf, espaciado


def simular(n_etapas, n_cuadros=90):
    """Devuelve cuadros de presión, tiempos y volumen producido acumulado."""
    frac, xf, esp = mascara_fracturas(n_etapas)
    p = np.full((NY, NX), P_INI)
    p[frac] = P_POZO

    t_final = ANIOS * 365 * DIA
    n_pasos = int(t_final / DT)
    # Cuadros espaciados en escala logarítmica: los primeros meses importan mucho
    guardar = np.unique(np.geomspace(1, n_pasos, n_cuadros).astype(int))
    cuadros, tiempos, acumulado = [], [], []
    vol_celda = DX * DX * H
    lam = ETA * DT / DX**2

    for paso in range(1, n_pasos + 1):
        # Bordes sin flujo (el tramo se repite a lo largo del pozo)
        pp = np.pad(p, 1, mode="edge")
        lap = pp[2:, 1:-1] + pp[:-2, 1:-1] + pp[1:-1, 2:] + pp[1:-1, :-2] - 4 * p
        p = p + lam * lap
        p[frac] = P_POZO
        if paso in guardar:
            cuadros.append(p.copy())
            tiempos.append(paso * DT / DIA)
            # Volumen producido = descompresión de la roca: phi * ct * V * dp
            # (incluye la roca que ocupan las fracturas, que se drena al instante)
            acumulado.append(PHI * CT * vol_celda * (P_INI - p).sum())
    return np.array(cuadros), np.array(tiempos), np.array(acumulado), xf, esp


def animar(resultados):
    fig = plt.figure(figsize=(9, 8.2), facecolor=FONDO)
    gs = fig.add_gridspec(4, 1, height_ratios=[1, 1, 1, 1.15], hspace=0.45)
    axs = [fig.add_subplot(gs[i]) for i in range(3)]
    axc = fig.add_subplot(gs[3])

    extent = [0, LARGO, -ANCHO / 2, ANCHO / 2]
    imgs = []
    for ax, (nombre, r), c in zip(axs, resultados.items(), COLORES):
        im = ax.imshow(r["p"][0] / 1e6, extent=extent, origin="lower", cmap="magma",
                       vmin=P_POZO / 1e6, vmax=P_INI / 1e6, aspect="auto")
        ax.axhline(0, color="white", lw=0.6, alpha=0.4)
        ax.set_title(f"{nombre}   (una fractura cada {r['esp']:.0f} m)",
                     color=c, fontsize=10, loc="left")
        ax.set_xticks([])
        ax.set_yticks([])
        for s in ax.spines.values():
            s.set_color("#333")
        imgs.append(im)
    cb = fig.colorbar(imgs[0], ax=axs, fraction=0.025, pad=0.01)
    cb.set_label("presión (MPa)", color="white")
    cb.ax.tick_params(colors="#aaa")

    axc.set_facecolor(FONDO)
    lineas, puntos = [], []
    tmax = max(r["t"][-1] for r in resultados.values()) / 365
    vmax = max(r["q"][-1] for r in resultados.values())
    for (nombre, r), c in zip(resultados.items(), COLORES):
        axc.plot(r["t"] / 365, r["q"], color=c, lw=1, alpha=0.25)
        ln, = axc.plot([], [], color=c, lw=2.2)
        pt, = axc.plot([], [], "o", color=c, ms=6)
        lineas.append(ln)
        puntos.append(pt)
    axc.set_xlim(0, tmax)
    axc.set_ylim(0, vmax * 1.08)
    axc.set_xlabel("años", color="white")
    axc.set_ylabel("volumen producido (m³)", color="white", fontsize=9)
    axc.tick_params(colors="#aaa")
    for s in axc.spines.values():
        s.set_color("#333")
    reloj = fig.suptitle("", color="white", fontsize=13, y=0.97)

    n = min(len(r["t"]) for r in resultados.values())

    def actualizar(k):
        for im, r, ln, pt in zip(imgs, resultados.values(), lineas, puntos):
            im.set_data(r["p"][k] / 1e6)
            ln.set_data(r["t"][: k + 1] / 365, r["q"][: k + 1])
            pt.set_data([r["t"][k] / 365], [r["q"][k]])
        d = list(resultados.values())[0]["t"][k]
        txt = f"{d:.0f} días" if d < 365 else f"{d / 365:.1f} años"
        reloj.set_text(f"Drenaje de la roca alrededor de las fracturas  ·  {txt}")
        return imgs + lineas + puntos

    cuadros = list(range(n)) + [n - 1] * 15     # pausa al final
    anim = FuncAnimation(fig, actualizar, frames=cuadros)
    anim.save(FIG / "drenaje.gif", writer=PillowWriter(fps=12), dpi=80)
    plt.close(fig)


def barrido_etapas():
    """Producción a 5 años total y por etapa, según cantidad de etapas."""
    etapas = [5, 10, 15, 20, 30, 40, 60, 80]
    a5a = []
    for n in etapas:
        _, t, q, _, _ = simular(n, n_cuadros=40)
        a5a.append(q[-1])
    a5a = np.array(a5a)
    etapas_arr = np.array(etapas)
    por_etapa = a5a / etapas_arr

    fig, ax = plt.subplots(figsize=(7.5, 4.6), facecolor=FONDO)
    ax.set_facecolor(FONDO)
    ax.plot(etapas, a5a / 1e3, "o-", color="#ffd166", lw=2.2,
            label="producción total del tramo")
    ax.set_xlabel("etapas de fractura en 600 m de pozo", color="white")
    ax.set_ylabel("volumen producido a 5 años (miles de m³)", color="#ffd166")
    ax.tick_params(colors="#aaa")
    ax.set_ylim(0, a5a.max() / 1e3 * 1.15)
    ax2 = ax.twinx()
    ax2.set_facecolor(FONDO)
    ax2.bar(etapas, por_etapa, width=3, color="#f72585", alpha=0.45,
            label="producción por etapa")
    ax2.set_ylabel("m³ por etapa", color="#f72585")
    ax2.tick_params(colors="#aaa")
    ax.set_zorder(ax2.get_zorder() + 1)
    ax.patch.set_visible(False)
    for a in (ax, ax2):
        for s in a.spines.values():
            s.set_color("#333")
    ax.set_title("Más etapas producen más, pero cada etapa nueva rinde menos",
                 color="white", fontsize=11)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, facecolor=FONDO, edgecolor="#333", labelcolor="white",
              loc="center right")
    fig.savefig(FIG / "etapas_vs_produccion.png", dpi=150, bbox_inches="tight",
                facecolor=FONDO)
    plt.close(fig)
    return etapas, a5a, por_etapa


if __name__ == "__main__":
    print(f"Difusividad hidráulica: {ETA:.2e} m²/s   ·   paso de tiempo: {DT / DIA:.2f} días")
    print(f"Radio de investigación a 1 año: {np.sqrt(4 * ETA * 365 * DIA):.0f} m")

    resultados = {}
    for nombre, n in DISENOS.items():
        p, t, q, xf, esp = simular(n)
        resultados[nombre] = dict(p=p, t=t, q=q, xf=xf, esp=esp)
        print(f"{nombre:<32s} 6 meses: {np.interp(182, t, q):8.0f} m³   5 años: {q[-1]:8.0f} m³")

    animar(resultados)
    etapas, a5a, por_etapa = barrido_etapas()
    print("\nEtapas   5 años (m³)   por etapa (m³)")
    for n, a, b in zip(etapas, a5a, por_etapa):
        print(f"{n:6d}  {a:11.0f}  {b:12.0f}")
