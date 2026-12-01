"""
main.py  -  Punto de entrada unico del proyecto.

Uso:
  python main.py
      Genera las instancias (si faltan), ejecuta todos los experimentos y
      dibuja las graficas en results/.

  python main.py --instancia data/inst_n10.json [--algoritmo bb|geo|meta|todos]
      Resuelve una sola instancia y muestra las soluciones no dominadas.
"""
import argparse
import glob
import json
import os
import statistics
import time
import tracemalloc

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import comun
from exact_bb import solve as bb
from geo_heuristic import solve as geo
from metaheuristic import solve as meta

CARPETA = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(CARPETA, "data")
RESULTS = os.path.join(CARPETA, "results")

REPLICAS = 5          # repeticiones de cada experimento
LIMITE_BB = 15.0      # segundos maximos para Branch-and-Bound

# Instancias del experimento: (nombre, destinos, poligonos no-fly, semilla)
INSTANCIAS = [("inst_n10", 10, 4, 101),
              ("inst_n15", 15, 4, 102),
              ("inst_n20", 20, 5, 103),
              ("inst_n25", 25, 5, 104)]

ALGORITMOS = {
    "exact_bb": ("Branch & Bound", lambda ins, s: bb.solve(ins, s, LIMITE_BB)),
    "geo_heuristic": ("Geometrica", lambda ins, s: geo.solve(ins, s)),
    "metaheuristic": ("Recocido simulado", lambda ins, s: meta.solve(ins, s)),
}
COLORES = {"exact_bb": "tab:blue", "geo_heuristic": "tab:green", "metaheuristic": "tab:red"}


# ---------------------------------------------------------------------------
# 1. Generar instancias
# ---------------------------------------------------------------------------
def generar_instancias():
    os.makedirs(DATA, exist_ok=True)
    for nombre, n, pol, semilla in INSTANCIAS:
        ruta = os.path.join(DATA, nombre + ".json")
        if os.path.exists(ruta):
            continue
        with open(ruta, "w", encoding="utf-8") as f:
            json.dump(comun.generar(nombre, n, pol, semilla), f, indent=1)
        print("creada", ruta)


# ---------------------------------------------------------------------------
# 2. Experimentos
# ---------------------------------------------------------------------------
def experimentos():
    """Para cada instancia y algoritmo: 5 replicas (tiempo y frente) y una
    ejecucion extra con tracemalloc para la memoria pico (tracemalloc frena el
    programa, por eso no se mezcla con la medida del tiempo)."""
    resultados = {}
    for nombre, _, _, _ in INSTANCIAS:
        t0 = time.time()
        ins = comun.cargar(os.path.join(DATA, nombre + ".json"))
        t_prep = time.time() - t0
        print(f"\n=== {nombre}: N={ins.n}, poligonos={len(ins.poligonos)} (preprocesado {t_prep:.1f}s)")
        datos = {"n": ins.n, "poligonos": len(ins.poligonos),
                 "tiempo_preprocesado": t_prep, "algoritmos": {}}
        for clave, (_, resolver) in ALGORITMOS.items():
            tiempos, frentes, extras = [], [], []
            for semilla in range(REPLICAS):
                t0 = time.perf_counter()
                res = resolver(ins, semilla)
                tiempos.append(time.perf_counter() - t0)
                frentes.append([[list(o), s] for o, s in res["frente"]])
                extras.append({k: v for k, v in res.items() if k != "frente"})
            tracemalloc.start()
            resolver(ins, 0)
            _, pico = tracemalloc.get_traced_memory()
            tracemalloc.stop()
            datos["algoritmos"][clave] = {
                "tiempos": tiempos, "tiempo_medio": statistics.mean(tiempos),
                "memoria_pico_mb": pico / 1e6, "frentes": frentes, "extras": extras}
            print(f"  {clave:14s} t={statistics.mean(tiempos):7.2f}s  "
                  f"mem={pico / 1e6:6.2f}MB  puntos={len(frentes[0])}")
        resultados[nombre] = datos

    # Hipervolumen y diversidad: se normaliza con los minimos y maximos de la
    # union de todos los frentes de la instancia (igual para todos los algoritmos).
    for datos in resultados.values():
        todos = [[tuple(o) for o, _ in fr]
                 for a in datos["algoritmos"].values() for fr in a["frentes"]]
        mins, maxs = comun.limites(todos)
        union = comun.filtrar_no_dominados([p for fr in todos for p in fr])
        datos["referencia_hv"] = comun.hipervolumen(comun.normalizar(union, mins, maxs))
        datos["referencia_puntos"] = len(union)
        for a in datos["algoritmos"].values():
            a["hv"], a["diversidad"], a["tam_frente"] = [], [], []
            for fr in a["frentes"]:
                norm = comun.normalizar([tuple(o) for o, _ in fr], mins, maxs)
                a["hv"].append(comun.hipervolumen(norm))
                a["diversidad"].append(comun.diversidad(norm))
                a["tam_frente"].append(len(fr))

    os.makedirs(RESULTS, exist_ok=True)
    with open(os.path.join(RESULTS, "resultados.json"), "w", encoding="utf-8") as f:
        json.dump(resultados, f)
    return resultados


# ---------------------------------------------------------------------------
# 3. Graficas
# ---------------------------------------------------------------------------
def guardar(fig, archivo):
    fig.tight_layout()
    fig.savefig(os.path.join(RESULTS, archivo), dpi=150)
    plt.close(fig)


def grafica_lineas(res, clave, ylabel, titulo, archivo, log=False):
    ns = [d["n"] for d in res.values()]
    fig, ax = plt.subplots(figsize=(6, 4))
    for alg, (etiqueta, _) in ALGORITMOS.items():
        valores = [d["algoritmos"][alg][clave] for d in res.values()]
        ax.plot(ns, valores, "o-", color=COLORES[alg], label=etiqueta)
    if log:
        ax.set_yscale("log")
    ax.set_xlabel("Numero de destinos N")
    ax.set_ylabel(ylabel)
    ax.set_title(titulo)
    ax.set_xticks(ns)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()
    guardar(fig, archivo)


def grafica_barras(res, clave, ylabel, titulo, archivo):
    ns = [d["n"] for d in res.values()]
    ancho = 0.25
    fig, ax = plt.subplots(figsize=(7, 4))
    for k, (alg, (etiqueta, _)) in enumerate(ALGORITMOS.items()):
        medias = [statistics.mean(d["algoritmos"][alg][clave]) for d in res.values()]
        desv = [statistics.pstdev(d["algoritmos"][alg][clave]) for d in res.values()]
        pos = [i + (k - 1) * ancho for i in range(len(ns))]
        ax.bar(pos, medias, ancho, yerr=desv, capsize=3, color=COLORES[alg], label=etiqueta)
    ax.set_xticks(range(len(ns)))
    ax.set_xticklabels([f"N={n}" for n in ns])
    ax.set_ylabel(ylabel)
    ax.set_title(titulo)
    ax.legend()
    guardar(fig, archivo)


def grafica_frentes(res):
    fig, ejes = plt.subplots(1, len(res), figsize=(4 * len(res), 3.8))
    for ax, d in zip(ejes, res.values()):
        for alg, (etiqueta, _) in ALGORITMOS.items():
            fr = d["algoritmos"][alg]["frentes"][0]
            ax.scatter([o[0] for o, _ in fr], [o[1] for o, _ in fr], s=18,
                       color=COLORES[alg], alpha=0.75, label=etiqueta)
        ax.set_title(f"N={d['n']}")
        ax.set_xlabel("Distancia")
        ax.set_ylabel("Riesgo")
        ax.grid(True, alpha=0.3)
    ejes[0].legend(fontsize=7)
    guardar(fig, "fig_frentes.png")


def grafica_mapa(res, nombre="inst_n15"):
    """Mapa con zonas no-fly, zonas de riesgo y la ruta mas corta de cada algoritmo."""
    ins = comun.cargar(os.path.join(DATA, nombre + ".json"))
    fig, ax = plt.subplots(figsize=(7, 7))
    for z in ins.zonas_riesgo:
        ax.add_patch(plt.Circle(z["centro"], z["radio"], color="orange", alpha=0.25))
    for pol in ins.poligonos:
        ax.add_patch(plt.Polygon(pol, color="black", alpha=0.6))
    for alg, (etiqueta, _) in ALGORITMOS.items():
        obj, orden = min(res[nombre]["algoritmos"][alg]["frentes"][0], key=lambda p: p[0][0])
        ruta = ins.ruta_completa(orden)
        for a, b in zip(ruta, ruta[1:]):
            camino = ins.caminos[(a, b)]
            ax.plot([p[0] for p in camino], [p[1] for p in camino], color=COLORES[alg], lw=1.5, alpha=0.8)
        ax.plot([], [], color=COLORES[alg],
                label=f"{etiqueta} (dist={obj[0]:.0f}, riesgo={obj[1]:.0f}, rec={obj[2]})")
    ax.scatter([p[0] for p in ins.destinos], [p[1] for p in ins.destinos], c="blue", s=25, zorder=3, label="Destinos")
    ax.scatter([p[0] for p in ins.estaciones], [p[1] for p in ins.estaciones], c="green", marker="s", s=50,
               zorder=3, label="Estaciones de recarga")
    ax.scatter([ins.hub[0]], [ins.hub[1]], c="red", marker="*", s=200, zorder=4, label="Hub")
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.set_aspect("equal")
    ax.set_title("Instancia N=15: ruta de menor distancia de cada algoritmo\n(negro = no-fly, naranja = riesgo)")
    ax.legend(fontsize=7, loc="upper left")
    guardar(fig, "fig_mapa.png")


def graficas(res):
    grafica_lineas(res, "tiempo_medio", "Tiempo medio (s, escala log)",
                   "Tiempo de ejecucion frente a N", "fig_tiempo.png", log=True)
    grafica_lineas(res, "memoria_pico_mb", "Memoria pico (MB)", "Memoria pico frente a N", "fig_memoria.png")
    grafica_barras(res, "hv", "Hipervolumen", "Hipervolumen dominado (mayor = mejor)", "fig_hipervolumen.png")
    grafica_barras(res, "diversidad", "Distancia media",
                   "Diversidad del frente (distancia media entre soluciones)", "fig_diversidad.png")
    grafica_frentes(res)
    grafica_mapa(res)
    print("\nResultados y figuras guardados en", RESULTS)


# ---------------------------------------------------------------------------
# Resolver una sola instancia
# ---------------------------------------------------------------------------
def resolver_una(ruta, algoritmo, semilla):
    ins = comun.cargar(ruta)
    print(f"Instancia {ins.nombre}: {ins.n} destinos, {len(ins.poligonos)} poligonos no-fly, "
          f"bateria {ins.bateria}")
    claves = {"bb": "exact_bb", "geo": "geo_heuristic", "meta": "metaheuristic"}
    elegidos = list(claves.values()) if algoritmo == "todos" else [claves[algoritmo]]
    for clave in elegidos:
        etiqueta, resolver = ALGORITMOS[clave]
        t0 = time.perf_counter()
        res = resolver(ins, semilla)
        print(f"\n--- {etiqueta}: {len(res['frente'])} soluciones no dominadas "
              f"en {time.perf_counter() - t0:.2f} s")
        if "completo" in res:
            print("    (busqueda completa: frente exacto)" if res["completo"]
                  else "    (tiempo limite alcanzado: frente aproximado)")
        print("    distancia   riesgo   recargas   ruta (con paradas de recarga)")
        for obj, orden in sorted(res["frente"]):
            print(f"    {obj[0]:9.1f} {obj[1]:8.1f} {obj[2]:9d}   {ins.ruta_completa(orden)}")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description="Planificacion multiobjetivo de rutas de drones")
    p.add_argument("--instancia", help="archivo .json de una instancia")
    p.add_argument("--algoritmo", default="todos", choices=["bb", "geo", "meta", "todos"])
    p.add_argument("--semilla", type=int, default=0)
    args = p.parse_args()

    if args.instancia:
        resolver_una(args.instancia, args.algoritmo, args.semilla)
    else:
        generar_instancias()
        graficas(experimentos())
