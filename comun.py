"""
comun.py  -  Codigo que comparten los tres algoritmos.

Tiene tres partes:
  1. GEOMETRIA  (tema 7): interseccion de segmentos, punto en poligono,
     envolvente convexa y grafo de visibilidad para esquivar zonas no-fly.
  2. INSTANCIA: lectura/generacion de mapas, pesos <distancia, riesgo, bateria>
     y evaluacion de una ruta.
  3. PARETO: dominancia, archivo de soluciones no dominadas, hipervolumen
     y diversidad.
"""
import json
import math
import random

# ===========================================================================
# 1. GEOMETRIA
# ===========================================================================
# ---------------------------------------------------------------------------
# Orientacion de tres puntos y interseccion de segmentos
# ---------------------------------------------------------------------------
def orientacion(a, b, c):
    """Producto vectorial (b-a) x (c-a).
    > 0 : c esta a la izquierda de a->b   (giro antihorario)
    < 0 : c esta a la derecha             (giro horario)
    = 0 : los tres puntos estan alineados."""
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def segmentos_se_cruzan(p1, p2, q1, q2):
    """True si el segmento p1p2 corta de verdad (cruce propio) al segmento q1q2.
    Se usa el test clasico: p1 y p2 deben quedar a lados distintos de q1q2
    y a la vez q1 y q2 a lados distintos de p1p2.
    Los casos en que solo se tocan en un extremo NO cuentan como cruce."""
    o1 = orientacion(p1, p2, q1)
    o2 = orientacion(p1, p2, q2)
    o3 = orientacion(q1, q2, p1)
    o4 = orientacion(q1, q2, p2)
    return (o1 * o2 < 0) and (o3 * o4 < 0)


def punto_en_poligono(p, poligono):
    """Test del rayo: lanzamos un rayo horizontal hacia la derecha y contamos
    cuantas aristas corta. Si es impar, el punto esta dentro."""
    x, y = p
    dentro = False
    n = len(poligono)
    for i in range(n):
        x1, y1 = poligono[i]
        x2, y2 = poligono[(i + 1) % n]
        if (y1 > y) != (y2 > y):
            x_corte = x1 + (y - y1) * (x2 - x1) / (y2 - y1)
            if x < x_corte:
                dentro = not dentro
    return dentro


def segmento_cruza_poligono(a, b, poligono):
    """True si el segmento ab atraviesa el poligono (zona no-fly)."""
    n = len(poligono)
    for i in range(n):
        if segmentos_se_cruzan(a, b, poligono[i], poligono[(i + 1) % n]):
            return True
    # Caso especial: el segmento queda entero dentro del poligono.
    punto_medio = ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
    return punto_en_poligono(punto_medio, poligono)


def segmento_libre(a, b, poligonos):
    """True si el segmento ab no toca ninguna zona prohibida."""
    for pol in poligonos:
        if segmento_cruza_poligono(a, b, pol):
            return False
    return True


# ---------------------------------------------------------------------------
# Medidas
# ---------------------------------------------------------------------------
def distancia(a, b):
    return math.hypot(a[0] - b[0], a[1] - b[1])


def longitud_en_circulo(a, b, centro, radio):
    """Longitud del segmento ab que queda dentro de un circulo.
    Se resuelve la ecuacion de segundo grado |a + t(b-a) - centro|^2 = r^2."""
    dx, dy = b[0] - a[0], b[1] - a[1]
    fx, fy = a[0] - centro[0], a[1] - centro[1]
    A = dx * dx + dy * dy
    if A == 0:
        return 0.0
    B = 2 * (fx * dx + fy * dy)
    C = fx * fx + fy * fy - radio * radio
    disc = B * B - 4 * A * C
    if disc <= 0:
        return 0.0
    raiz = math.sqrt(disc)
    t1 = max(0.0, (-B - raiz) / (2 * A))
    t2 = min(1.0, (-B + raiz) / (2 * A))
    if t2 <= t1:
        return 0.0
    return (t2 - t1) * math.sqrt(A)


# ---------------------------------------------------------------------------
# Envolvente convexa (algoritmo de la cadena monotona de Andrew)
# ---------------------------------------------------------------------------
def envolvente_convexa(puntos):
    """Devuelve la lista de indices de 'puntos' que forman la envolvente
    convexa, en sentido antihorario."""
    indices = sorted(range(len(puntos)), key=lambda i: puntos[i])
    if len(indices) <= 2:
        return indices

    def construir(secuencia):
        cadena = []
        for i in secuencia:
            while len(cadena) >= 2 and orientacion(
                    puntos[cadena[-2]], puntos[cadena[-1]], puntos[i]) <= 0:
                cadena.pop()
            cadena.append(i)
        return cadena

    inferior = construir(indices)
    superior = construir(reversed(indices))
    return inferior[:-1] + superior[:-1]


# ---------------------------------------------------------------------------
# Grafo de visibilidad
# ---------------------------------------------------------------------------
def inflar_poligono(poligono, margen=0.8):
    """Aleja cada vertice un poco del centro del poligono. Asi los caminos
    que rodean la zona prohibida pasan *cerca* pero no *encima* de la arista."""
    cx = sum(p[0] for p in poligono) / len(poligono)
    cy = sum(p[1] for p in poligono) / len(poligono)
    nuevo = []
    for (x, y) in poligono:
        d = math.hypot(x - cx, y - cy)
        nuevo.append((x + margen * (x - cx) / d, y + margen * (y - cy) / d))
    return nuevo


def camino_minimo_visibilidad(origen, destino, poligonos, esquinas):
    """Camino mas corto de origen a destino que esquiva los poligonos.
    Se construye el grafo de visibilidad (origen, destino y esquinas inflados
    de los poligonos; dos puntos estan unidos si el segmento entre ellos es
    libre) y se aplica Dijkstra.
    Devuelve (longitud, lista_de_puntos) o (inf, None) si no hay camino."""
    nodos = [origen, destino] + list(esquinas)
    n = len(nodos)
    inf = float("inf")
    dist = [inf] * n
    previo = [-1] * n
    visto = [False] * n
    dist[0] = 0.0
    for _ in range(n):
        u = -1
        for i in range(n):
            if not visto[i] and (u == -1 or dist[i] < dist[u]):
                u = i
        if u == -1 or dist[u] == inf:
            break
        visto[u] = True
        if u == 1:
            break
        for v in range(n):
            if visto[v]:
                continue
            d = dist[u] + distancia(nodos[u], nodos[v])
            if d < dist[v] and segmento_libre(nodos[u], nodos[v], poligonos):
                dist[v] = d
                previo[v] = u
    if dist[1] == inf:
        return inf, None
    camino = []
    v = 1
    while v != -1:
        camino.append(nodos[v])
        v = previo[v]
    camino.reverse()
    return dist[1], camino


# ===========================================================================
# 2. INSTANCIA
# ===========================================================================
# Modelo (resumen):
#   * Nodos: 0 = hub central, 1..N = destinos, N+1..N+K = estaciones de recarga.
#   * Para cada pareja (i,j) se calcula el camino mas corto que esquiva las
#     zonas no-fly. Ese camino da el peso w(i,j) = <distancia, riesgo, bateria>.
#     El consumo depende del viento, asi que E[i][j] != E[j][i] (grafo dirigido).
#   * Una ruta es una permutacion de los destinos. Al recorrerla, el dron mete
#     paradas de recarga solo cuando la bateria no llega (ver 'paso').
#   * Objetivos (a minimizar): distancia total, riesgo total, n. de recargas.
class Instancia:
    def __init__(self, datos):
        self.nombre = datos["nombre"]
        self.hub = tuple(datos["hub"])
        self.destinos = [tuple(p) for p in datos["destinos"]]
        self.estaciones = [tuple(p) for p in datos["estaciones"]]
        self.poligonos = [[tuple(p) for p in pol] for pol in datos["poligonos"]]
        self.zonas_riesgo = datos["zonas_riesgo"]
        self.viento = tuple(datos["viento"])
        self.bateria = datos["bateria_max"]

        self.n = len(self.destinos)                       # numero de destinos
        self.puntos = [self.hub] + self.destinos + self.estaciones
        self.total = len(self.puntos)
        # indices de los puntos donde se puede recargar: estaciones y el hub
        self.cargadores = [0] + list(range(self.n + 1, self.total))
        self._construir_matrices()

    # ------------------------------------------------------------------
    def _construir_matrices(self):
        """Calcula D (distancia), R (riesgo) y E (consumo) entre todos los pares."""
        esquinas = []
        for pol in self.poligonos:
            esquinas += inflar_poligono(pol)
        t = self.total
        self.D = [[0.0] * t for _ in range(t)]
        self.R = [[0.0] * t for _ in range(t)]
        self.E = [[0.0] * t for _ in range(t)]
        self.caminos = {}                                 # (i,j) -> lista de puntos
        for i in range(t):
            for j in range(i + 1, t):
                largo, camino = camino_minimo_visibilidad(
                    self.puntos[i], self.puntos[j], self.poligonos, esquinas)
                self.D[i][j] = self.D[j][i] = largo
                self.caminos[(i, j)] = camino
                self.caminos[(j, i)] = list(reversed(camino))
                riesgo = self._riesgo_camino(camino)
                self.R[i][j] = self.R[j][i] = riesgo
                self.E[i][j] = self._consumo_camino(camino)
                self.E[j][i] = self._consumo_camino(list(reversed(camino)))
        # reserva: bateria minima que hay que tener al llegar a un nodo para
        # poder alcanzar despues un cargador
        self.reserva = [min(self.E[j][s] for s in self.cargadores if s != j) if j != 0 else 0.0
                        for j in range(t)]

    def _riesgo_camino(self, camino):
        total = 0.0
        for a, b in zip(camino, camino[1:]):
            for z in self.zonas_riesgo:
                total += z["intensidad"] * longitud_en_circulo(
                    a, b, tuple(z["centro"]), z["radio"])
        return total

    def _consumo_camino(self, camino):
        """Consumo = longitud * factor. Con viento a favor el factor baja a 0.7,
        con viento en contra sube a 1.3."""
        vx, vy = self.viento
        norma_v = math.hypot(vx, vy)
        total = 0.0
        for a, b in zip(camino, camino[1:]):
            largo = distancia(a, b)
            if largo == 0:
                continue
            coseno = ((b[0] - a[0]) * vx + (b[1] - a[1]) * vy) / (largo * norma_v)
            total += largo * (1.0 - 0.3 * coseno)
        return total

    # ------------------------------------------------------------------
    def paso(self, bat, i, j):
        """Vuela del nodo i al nodo j teniendo 'bat' de bateria.
        Si no llega (con reserva para alcanzar luego un cargador) se hace una
        parada de recarga en el cargador que menos distancia anade.
        Devuelve (dist, riesgo, recargas, bateria_nueva, parada) o None si es
        imposible. 'parada' es el indice del cargador usado o -1."""
        reserva_j = self.reserva[j]
        if bat >= self.E[i][j] + reserva_j - 1e-9:
            return (self.D[i][j], self.R[i][j], 0, bat - self.E[i][j], -1)
        mejor = None
        for s in self.cargadores:
            if s == i or s == j:
                continue
            if bat >= self.E[i][s] - 1e-9 and self.bateria >= self.E[s][j] + reserva_j - 1e-9:
                extra = self.D[i][s] + self.D[s][j]
                if mejor is None or extra < mejor[0]:
                    mejor = (extra, s)
        if mejor is None:
            return None
        s = mejor[1]
        return (self.D[i][s] + self.D[s][j], self.R[i][s] + self.R[s][j], 1,
                self.bateria - self.E[s][j], s)

    def evaluar(self, orden):
        """orden = lista con los destinos (1..N) en el orden de visita.
        Devuelve (dist, riesgo, recargas) o None si la ruta no es factible."""
        dist = riesgo = 0.0
        recargas = 0
        bat = self.bateria
        actual = 0
        for j in list(orden) + [0]:
            r = self.paso(bat, actual, j)
            if r is None:
                return None
            dist += r[0]
            riesgo += r[1]
            recargas += r[2]
            bat = r[3]
            actual = j
        return (dist, riesgo, recargas)

    def ruta_completa(self, orden):
        """Lista de nodos recorridos, incluidas las paradas de recarga."""
        ruta = [0]
        bat = self.bateria
        actual = 0
        for j in list(orden) + [0]:
            r = self.paso(bat, actual, j)
            if r[4] != -1:
                ruta.append(r[4])
            ruta.append(j)
            bat = r[3]
            actual = j
        return ruta


# ---------------------------------------------------------------------------
# Lectura y generacion
# ---------------------------------------------------------------------------
def cargar(ruta_json):
    with open(ruta_json, "r", encoding="utf-8") as f:
        return Instancia(json.load(f))


def _poligono_convexo(centro, radio, rng):
    """Poligono convexo irregular de 5-7 vertices alrededor de 'centro'."""
    k = rng.randint(5, 7)
    # un vertice por sector angular, con algo de ruido: asi el poligono es convexo
    angulos = [2 * math.pi * i / k + rng.uniform(-0.25, 0.25) for i in range(k)]
    return [[round(centro[0] + radio * rng.uniform(0.75, 1.0) * math.cos(a), 2),
             round(centro[1] + radio * rng.uniform(0.75, 1.0) * math.sin(a), 2)]
            for a in angulos]


def generar(nombre, n_destinos, n_poligonos, semilla, lado=100.0):
    """Genera una instancia aleatoria reproducible (misma semilla = misma instancia)."""
    rng = random.Random(semilla)
    hub = [lado / 2, lado / 2]
    centros = []                                          # (x, y, radio)
    poligonos = []
    while len(poligonos) < n_poligonos:
        radio = rng.uniform(7, 11)
        c = [rng.uniform(15, lado - 15), rng.uniform(15, lado - 15)]
        if math.dist(c, hub) < radio + 12:
            continue
        if any(math.dist(c, (cx, cy)) < radio + cr + 6 for cx, cy, cr in centros):
            continue
        centros.append((c[0], c[1], radio))
        poligonos.append(_poligono_convexo(c, radio, rng))

    def libre(p, margen=3.0):
        if math.dist(p, hub) < 4:
            return False
        return all(math.dist(p, (cx, cy)) > cr + margen for cx, cy, cr in centros)

    def punto_libre():
        while True:
            p = [round(rng.uniform(4, lado - 4), 2), round(rng.uniform(4, lado - 4), 2)]
            if libre(p):
                return p

    destinos = []
    while len(destinos) < n_destinos:
        p = punto_libre()
        if all(math.dist(p, q) > 5 for q in destinos):
            destinos.append(p)
    estaciones = []
    while len(estaciones) < 4:
        p = punto_libre()
        if all(math.dist(p, q) > 25 for q in estaciones):
            estaciones.append(p)

    zonas = []
    for _ in range(3):
        zonas.append({"centro": [round(rng.uniform(20, lado - 20), 2),
                                 round(rng.uniform(20, lado - 20), 2)],
                      "radio": round(rng.uniform(10, 16), 2),
                      "intensidad": round(rng.uniform(1.0, 3.0), 2)})
    datos = {"nombre": nombre, "semilla": semilla, "hub": hub,
             "destinos": destinos, "estaciones": estaciones,
             "poligonos": poligonos, "zonas_riesgo": zonas,
             "viento": [1.0, 0.4], "bateria_max": 0.0}
    # Primero se calcula con bateria enorme para conocer los consumos maximos
    datos["bateria_max"] = 1e9
    tmp = Instancia(datos)
    mayor = max(tmp.E[i][j] for i in range(tmp.n + 1) for j in range(tmp.n + 1))
    reserva = max(tmp.reserva)
    # Bateria suficiente para cualquier tramo, pero corta para hacer todo el circuito
    datos["bateria_max"] = round(1.05 * (mayor + reserva), 1)
    return datos


# ===========================================================================
# 3. PARETO
# ===========================================================================
EPS = 1e-9


def domina(a, b):
    """True si 'a' domina a 'b': a es igual o mejor en todo y estrictamente
    mejor en algo."""
    mejor_en_alguno = False
    for x, y in zip(a, b):
        if x > y + EPS:
            return False
        if x < y - EPS:
            mejor_en_alguno = True
    return mejor_en_alguno


def es_igual(a, b):
    for x, y in zip(a, b):
        if abs(x - y) > EPS:
            return False
    return True


class Archivo:
    """Guarda solo las soluciones no dominadas que se van encontrando.
    Cada elemento es una pareja (objetivos, solucion)."""

    def __init__(self):
        self.items = []

    def intentar_anadir(self, objetivos, solucion):
        """Devuelve True si la solucion entra en el archivo."""
        for obj, _ in self.items:
            if domina(obj, objetivos) or es_igual(obj, objetivos):
                return False
        self.items = [(o, s) for (o, s) in self.items if not domina(objetivos, o)]
        self.items.append((objetivos, solucion))
        return True

    def esta_dominado(self, cota):
        """True si algun punto del archivo domina o iguala al vector 'cota'.
        (Si la cota inferior de una rama ya esta dominada, la rama no puede
        mejorar el archivo y se poda.)"""
        for obj, _ in self.items:
            if domina(obj, cota) or es_igual(obj, cota):
                return True
        return False

    def objetivos(self):
        return [o for o, _ in self.items]


def filtrar_no_dominados(lista_objetivos):
    """Se queda solo con los vectores no dominados (sin repetidos)."""
    arch = Archivo()
    for o in lista_objetivos:
        arch.intentar_anadir(tuple(o), None)
    return arch.objetivos()


# ---------------------------------------------------------------------------
# Normalizacion, hipervolumen y diversidad
# ---------------------------------------------------------------------------
def limites(lista_de_frentes):
    """Minimo y maximo de cada objetivo sobre la union de varios frentes.
    Sirve para normalizar todos los frentes de una instancia con la misma regla."""
    todos = [p for frente in lista_de_frentes for p in frente]
    minimos = [min(p[k] for p in todos) for k in range(3)]
    maximos = [max(p[k] for p in todos) for k in range(3)]
    return minimos, maximos


def normalizar(frente, minimos, maximos):
    res = []
    for p in frente:
        q = []
        for k in range(3):
            rango = maximos[k] - minimos[k]
            q.append((p[k] - minimos[k]) / rango if rango > 0 else 0.0)
        res.append(tuple(q))
    return res


def _hv_2d(puntos, ref):
    """Area dominada por un conjunto de puntos 2D (minimizacion)."""
    puntos = sorted(puntos)
    area = 0.0
    mejor_y = ref[1]
    for (x, y) in puntos:
        if y < mejor_y:
            area += (ref[0] - x) * (mejor_y - y)
            mejor_y = y
    return area


def hipervolumen(frente_normalizado, ref=(1.1, 1.1, 1.1)):
    """Hipervolumen 3D: volumen del espacio de objetivos dominado por el
    frente y acotado por el punto de referencia 'ref'.
    Metodo: cortamos en capas segun el tercer objetivo; cada capa es un area
    2D multiplicada por su grosor."""
    pts = [p for p in frente_normalizado if all(p[k] < ref[k] for k in range(3))]
    if not pts:
        return 0.0
    pts.sort(key=lambda p: p[2])
    volumen = 0.0
    for k in range(len(pts)):
        z_actual = pts[k][2]
        z_siguiente = pts[k + 1][2] if k + 1 < len(pts) else ref[2]
        grosor = z_siguiente - z_actual
        if grosor <= 0:
            continue
        capa = [(p[0], p[1]) for p in pts[:k + 1]]
        volumen += _hv_2d(capa, ref) * grosor
    return volumen


def diversidad(frente_normalizado):
    """Distancia media entre todas las parejas de soluciones del frente
    (en el espacio normalizado). Cuanto mayor, mas repartido esta el frente."""
    n = len(frente_normalizado)
    if n < 2:
        return 0.0
    suma = 0.0
    parejas = 0
    for i in range(n):
        for j in range(i + 1, n):
            suma += math.dist(frente_normalizado[i], frente_normalizado[j])
            parejas += 1
    return suma / parejas
