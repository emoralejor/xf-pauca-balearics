#!/usr/bin/env python3
"""Utilidades para preparar y comprobar una corrida de ClonalFrameML.

Dos modos:

  reroot  enraiza un arbol newick en un outgroup y escribe el resultado
  check   lee el labelled_tree.newick y el importation_status.txt de
          ClonalFrameML y dice que rama separa un grupo de cepas del resto,
          cuanta recombinacion lleva cada rama y, si se le da un BED, si los
          intervalos del BED estan enriquecidos en alguna rama.

Solo necesita Python 3. Sin dependencias externas.

Ejemplos:
  python3 cfml_tools.py reroot panel28.tree Fillmore panel28_rooted.tree
  python3 cfml_tools.py check cfml_panel28.labelled_tree.newick \
      cfml_panel28.importation_status.txt \
      --grupo IXF31SC2,IAS-XYL1513-4,IAS-XYL1518,IVIA11529,XYL1961 \
      --bed ibiza_fg.bed --largo 2679306
"""
import argparse, copy, random, re, sys
from array import array


# ---------------------------------------------------------------- newick ---
class Nodo:
    __slots__ = ("nombre", "bl", "hijos", "padre")

    def __init__(self):
        self.nombre = None
        self.bl = None
        self.hijos = []
        self.padre = None


def parse_newick(texto):
    s = texto.strip()
    if not s.endswith(";"):
        s += ";"
    i = 0
    etiqueta = re.compile(r"[^,():;]*")

    def nodo():
        nonlocal i
        n = Nodo()
        if s[i] == "(":
            i += 1
            while True:
                h = nodo()
                h.padre = n
                n.hijos.append(h)
                if s[i] == ",":
                    i += 1
                    continue
                if s[i] == ")":
                    i += 1
                    break
                sys.exit(f"ERROR: newick mal formado en la posicion {i}")
        m = etiqueta.match(s, i)
        lab = m.group().strip()
        i = m.end()
        if i < len(s) and s[i] == ":":
            i += 1
            m2 = etiqueta.match(s, i)
            try:
                n.bl = float(m2.group())
            except ValueError:
                n.bl = 0.0
            i = m2.end()
        n.nombre = lab or None
        return n

    raiz = nodo()
    return raiz


def hojas(n):
    return [n.nombre] if not n.hijos else [t for h in n.hijos for t in hojas(h)]


def recorrer(n):
    yield n
    for h in n.hijos:
        yield from recorrer(h)


def escribir_newick(n, soltar_internos=True):
    if not n.hijos:
        s = n.nombre or ""
    else:
        s = "(" + ",".join(escribir_newick(h, soltar_internos) for h in n.hijos) + ")"
        if n.nombre and not soltar_internos:
            s += n.nombre
    if n.bl is not None:
        s += f":{n.bl:.10g}"
    return s


# ---------------------------------------------------------------- reroot ---
def voltear(n, excluir):
    m = Nodo()
    m.nombre = n.nombre
    m.bl = n.bl
    m.hijos = [copy.deepcopy(h) for h in n.hijos if h is not excluir]
    if n.padre is not None:
        m.hijos.append(voltear(n.padre, n))
    for h in m.hijos:
        h.padre = m
    if len(m.hijos) == 1:          # colapsa un nodo de grado 2 (la raiz vieja)
        solo = m.hijos[0]
        if solo.bl is not None and m.bl is not None:
            solo.bl += m.bl
        solo.padre = None
        return solo
    return m


def modo_reroot(a):
    raiz = parse_newick(open(a.arbol).read())
    tips = hojas(raiz)
    print(f"arbol de entrada: {len(tips)} hojas")
    if len(set(tips)) != len(tips):
        sys.exit("ERROR: hay nombres de hoja repetidos")
    if a.outgroup not in tips:
        print("hojas encontradas:", ", ".join(sorted(tips)), file=sys.stderr)
        sys.exit(f"ERROR: el outgroup '{a.outgroup}' no esta en el arbol")

    og = [n for n in recorrer(raiz) if not n.hijos and n.nombre == a.outgroup][0]
    if og.padre is None:
        sys.exit("ERROR: el outgroup ya es la raiz")

    media = (og.bl or 0.0) / 2
    lado_og = copy.deepcopy(og)
    lado_og.bl = media
    lado_og.padre = None
    resto = voltear(og.padre, og)
    resto.bl = media

    nueva = Nodo()
    nueva.hijos = [lado_og, resto]
    for h in nueva.hijos:
        h.padre = nueva

    tips2 = hojas(nueva)
    if sorted(tips2) != sorted(tips):
        sys.exit("ERROR: el reenraizado perdio o duplico hojas")
    print(f"arbol enraizado: {len(tips2)} hojas, raiz entre '{a.outgroup}' "
          f"y los otros {len(tips2)-1}")
    for k, h in enumerate(nueva.hijos, 1):
        hs = hojas(h)
        muestra = ", ".join(sorted(hs)[:4]) + ("..." if len(hs) > 4 else "")
        print(f"  lado {k}: {len(hs)} hojas  ({muestra})")

    open(a.salida, "w").write(escribir_newick(nueva, soltar_internos=True) + ";\n")
    print(f"escrito: {a.salida}")
    print("NOTA: se descartan las etiquetas de nodo interno (soporte de FastTree);")
    print("      ClonalFrameML pone sus propias etiquetas NODE_x.")


# ----------------------------------------------------------------- check ---
def leer_importaciones(ruta, largo):
    por_nodo = {}
    with open(ruta) as fh:
        primera = fh.readline()
        if not primera.lower().startswith("node"):
            fh.seek(0)
        for linea in fh:
            c = linea.split()
            if len(c) < 3:
                continue
            try:
                ini, fin = int(c[1]), int(c[2])
            except ValueError:
                continue
            por_nodo.setdefault(c[0], []).append((ini, fin))
    return por_nodo


def mascara(segmentos, largo):
    m = bytearray(largo)
    for ini, fin in segmentos:
        for i in range(max(0, ini - 1), min(largo, fin)):
            m[i] = 1
    return m


def prefijos(m, largo):
    pre = array("i", bytes(4 * (largo + 1)))
    s = 0
    for i in range(largo):
        pre[i] = s
        s += m[i]
    pre[largo] = s
    return pre


def leer_bed(ruta, cromosoma):
    regiones = []
    for linea in open(ruta):
        if not linea.strip() or linea.startswith(("#", "track", "browser")):
            continue
        c = linea.split()
        if len(c) < 3:
            continue
        if cromosoma and c[0] != cromosoma:
            continue
        regiones.append((int(c[1]), int(c[2])))
    return regiones


def modo_check(a):
    raiz = parse_newick(open(a.arbol).read())
    todas = set(hojas(raiz))
    print(f"arbol: {len(todas)} hojas")

    def clave(ts):
        ts = frozenset(ts)
        return min((tuple(sorted(ts)), tuple(sorted(todas - ts))))

    # rama -> biparticion (varios nombres pueden compartir biparticion si la
    # raiz vieja era un nodo de grado 2)
    bip = {}
    for n in recorrer(raiz):
        if n is raiz or n.nombre is None:
            continue
        bip.setdefault(clave(hojas(n)), []).append(n.nombre)

    por_nodo = leer_importaciones(a.importaciones, a.largo)
    L = a.largo

    # --- la rama que separa el grupo ---
    if a.grupo:
        grupo = [g.strip() for g in a.grupo.split(",") if g.strip()]
        faltan = [g for g in grupo if g not in todas]
        if faltan:
            print(f"AVISO: no estan en el arbol: {', '.join(faltan)}")
        grupo = [g for g in grupo if g in todas]
        k = clave(grupo)
        nombres = bip.get(k)
        print()
        if nombres:
            print(f"el grupo ({len(grupo)} cepas) ES monofiletico")
            print(f"  rama que lo separa del resto: {' / '.join(nombres)}")
        else:
            print(f"el grupo ({len(grupo)} cepas) NO es monofiletico en este arbol")
            print("  no hay una sola rama que lo separe; revisa el enraizado")

    # --- tabla por rama ---
    filas = []
    for k, nombres in bip.items():
        n_seg = bp = 0
        for nm in nombres:
            for ini, fin in por_nodo.get(nm, []):
                n_seg += 1
                bp += fin - ini + 1
        menor = min(len(k), len(todas) - len(k))
        filas.append(("/".join(nombres), menor, n_seg, bp, k))

    print()
    print("recombinacion por rama (ordenado por pb importados)")
    print("  'menor' = cuantas cepas quedan del lado pequeno de la biparticion")
    print(f"{'rama':<22}{'menor':>6}{'segmentos':>11}{'pb':>12}{'% crom':>9}")
    ordenadas = sorted(filas, key=lambda r: -r[3])
    for nm, nh, n_seg, bp, _k in ordenadas:
        print(f"{nm:<22}{nh:>6}{n_seg:>11}{bp:>12,}{100*bp/L:>8.2f}%")
    if a.detalle:
        print()
        print(f"composicion del lado menor de las {a.detalle} ramas con mas pb")
        for nm, nh, n_seg, bp, k in ordenadas[:a.detalle]:
            lado = k if len(k) <= len(todas) - len(k) else tuple(sorted(todas - set(k)))
            print(f"  {nm}: {', '.join(lado)}")

    # --- enriquecimiento del BED ---
    if not a.bed:
        return
    regiones = leer_bed(a.bed, a.cromosoma)
    if not regiones:
        sys.exit(f"ERROR: el BED no tiene regiones para '{a.cromosoma}'")
    total = sum(f - i for i, f in regiones)
    print()
    print(f"enriquecimiento de {len(regiones)} regiones del BED "
          f"({total:,} pb) por rama, {a.permutaciones:,} permutaciones")
    print(f"{'rama':<22}{'% crom':>8}{'obs pb':>9}{'% BED':>8}{'veces':>8}{'p':>10}")
    res = []
    for k, nombres in bip.items():
        segs = [s for nm in nombres for s in por_nodo.get(nm, [])]
        if not segs:
            continue
        m = mascara(segs, L)
        cub = sum(m)
        pre = prefijos(m, L)
        sol = lambda ini, lg: pre[min(L, ini + lg)] - pre[max(0, ini)]
        obs = sum(sol(i, f - i) for i, f in regiones)
        esp = total * cub / L
        random.seed(a.semilla)
        largos = [f - i for i, f in regiones]
        iguales = 0
        for _ in range(a.permutaciones):
            t = sum(sol(random.randint(0, L - lg), lg) for lg in largos)
            if t >= obs:
                iguales += 1
        p = (iguales + 1) / (a.permutaciones + 1)
        res.append(("/".join(nombres), 100 * cub / L, obs, 100 * obs / total,
                    obs / esp if esp else float("nan"), p))
    for nm, pc, obs, pb, veces, p in sorted(res, key=lambda r: r[5]):
        print(f"{nm:<22}{pc:>7.2f}%{obs:>9,}{pb:>7.1f}%{veces:>8.2f}{p:>10.4f}")
    print()
    print(f"NOTA: p = {1/(a.permutaciones+1):.4f} es el suelo del test "
          "(ninguna permutacion alcanzo lo observado), no un valor exacto.")


# ------------------------------------------------------------------ main ---
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="modo", required=True)

    r = sub.add_parser("reroot", help="enraiza un arbol en un outgroup")
    r.add_argument("arbol")
    r.add_argument("outgroup")
    r.add_argument("salida")
    r.set_defaults(fn=modo_reroot)

    c = sub.add_parser("check", help="comprueba una salida de ClonalFrameML")
    c.add_argument("arbol", help="*.labelled_tree.newick")
    c.add_argument("importaciones", help="*.importation_status.txt")
    c.add_argument("--grupo", default="",
                   help="cepas separadas por comas cuya rama quieres identificar")
    c.add_argument("--bed", default="")
    c.add_argument("--cromosoma", default="AE003849.1")
    c.add_argument("--largo", type=int, default=2679306)
    c.add_argument("--permutaciones", type=int, default=10000)
    c.add_argument("--semilla", type=int, default=1)
    c.add_argument("--detalle", type=int, default=5,
                   help="cuantas ramas desglosar por composicion (0 = ninguna)")
    c.set_defaults(fn=modo_check)

    a = ap.parse_args()
    a.fn(a)


main()
