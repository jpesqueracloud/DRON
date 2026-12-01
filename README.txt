PLANIFICACION MULTIOBJETIVO DE RUTAS DE DRONES EN ENTORNOS URBANOS
==================================================================
Actividad 2 - Diseno de algoritmos

Un dron sale del hub central, visita todos los destinos una sola vez y vuelve
al hub (circuito hamiltoniano). Se minimizan a la vez:
  1. la distancia total,
  2. el riesgo acumulado al sobrevolar zonas sensibles,
  3. el numero de paradas de recarga.
Ningun tramo puede cruzar una zona prohibida (poligono no-fly).


ESTRUCTURA
----------
  main.py                  punto de entrada: instancias, experimentos y graficas
  comun.py                 codigo compartido: geometria, instancia y Pareto
  exact_bb/solve.py        Backtracking / Branch-and-Bound con poda por cotas
  geo_heuristic/solve.py   heuristica geometrica (envolvente convexa, vecino
                           mas cercano y 2-opt)
  metaheuristic/solve.py   recocido simulado multiobjetivo
  data/                    dataset: 4 instancias .json (N = 10, 15, 20, 25)
  results/                 resultados.json y graficas fig_*.png
  memoria/                 memoria_tecnica.pdf / .txt y el script que la genera
  requirements.txt         librerias necesarias


INSTALACION
-----------
  Python 3.10 o superior
  pip install -r requirements.txt


EJECUCION (UN SOLO COMANDO)
---------------------------
  python main.py

Genera las instancias si no existen, ejecuta todos los experimentos
(3 algoritmos x 4 instancias x 5 replicas, unos 5 minutos) y guarda los
resultados y las graficas en results/.

Resolver una instancia concreta (cualquier .json con el formato de data/):
  python main.py --instancia data/inst_n10.json
  python main.py --instancia data/inst_n20.json --algoritmo meta --semilla 3
      --algoritmo  bb | geo | meta | todos   (por defecto: todos)

Volver a generar la memoria con los ultimos resultados:
  python memoria/crear_memoria.py


FORMATO DE UNA INSTANCIA (.json)
--------------------------------
  {
    "nombre": "inst_n10",
    "hub": [50, 50],
    "destinos":   [[x, y], ...],
    "estaciones": [[x, y], ...],                 estaciones de recarga
    "poligonos":  [[[x, y], [x, y], ...], ...],   zonas no-fly (poligonos convexos)
    "zonas_riesgo": [{"centro": [x, y], "radio": r, "intensidad": k}, ...],
    "viento": [vx, vy],
    "bateria_max": B
  }


ENLACE AL REPOSITORIO
---------------------
  https://github.com/jpesqueracloud/DRON
