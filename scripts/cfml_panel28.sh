#!/usr/bin/env bash
# ----------------------------------------------------------------------------
# ClonalFrameML sobre el mismo panel de 28 genomas que uso fastGEAR,
# enraizado en Fillmore (subsp. multiplex), con comprobaciones en cada paso.
#
#   bash cfml_panel28.sh [alineamiento] [outgroup] [prefijo] [bed]
#
# Por defecto:  aln_fastgear.fa  Fillmore  cfml_panel28  ibiza_fg.bed
#
# Necesita en el PATH: FastTree, ClonalFrameML, python3
# Necesita en este directorio: cfml_tools.py
#
# Para correr solo las comprobaciones previas, sin lanzar ClonalFrameML:
#   CFML_SALTAR=1 bash cfml_panel28.sh
# ----------------------------------------------------------------------------
set -euo pipefail

ALN=${1:-aln_fastgear.fa}
OUTGROUP=${2:-Fillmore}
PREFIJO=${3:-cfml_panel28}
BED=${4:-ibiza_fg.bed}
IBIZA="IXF31SC2,IAS-XYL1513-4,IAS-XYL1518,IVIA11529,XYL1961"
CROMOSOMA=AE003849.1

paso()  { printf '\n\033[1m=== %s ===\033[0m\n' "$1"; }
ok()    { printf '  ok   %s\n' "$1"; }
aviso() { printf '  AVISO  %s\n' "$1"; }
fallo() { printf '\n  FALLO: %s\n\n' "$1" >&2; exit 1; }

# ---------------------------------------------------------------------------
paso "0. herramientas y archivos"
for h in FastTree ClonalFrameML python3; do
  command -v "$h" >/dev/null 2>&1 || fallo "no encuentro '$h' en el PATH"
  printf '  %-14s %s\n' "$h" "$(command -v "$h")"
done
[ -f cfml_tools.py ] || fallo "falta cfml_tools.py en $(pwd)"
[ -f "$ALN" ]        || fallo "no existe el alineamiento '$ALN'"
[ -f "$BED" ]        || aviso "no existe '$BED'; el paso 7 omitira el enriquecimiento"
ok "cfml_tools.py y $ALN presentes"

# ---------------------------------------------------------------------------
paso "1. el alineamiento"
N=$(grep -c '^>' "$ALN")
printf '  secuencias: %s\n' "$N"
printf '  nombres:\n'
grep '^>' "$ALN" | sed 's/^>/    /'

python3 - "$ALN" <<'PY' || fallo "el alineamiento no es rectangular"
import sys
largos = {}
nom = None; n = 0
for l in open(sys.argv[1]):
    if l.startswith('>'):
        if nom is not None: largos.setdefault(n, []).append(nom)
        nom = l[1:].split()[0]; n = 0
    else:
        n += len(l.strip())
if nom is not None: largos.setdefault(n, []).append(nom)
if len(largos) != 1:
    print("  longitudes distintas entre secuencias:")
    for k, v in sorted(largos.items()):
        print(f"    {k:,} pb : {len(v)} secuencias  ({', '.join(v[:4])})")
    sys.exit(1)
print(f"  longitud alineada: {list(largos)[0]:,} pb, todas iguales")
PY
ok "alineamiento rectangular"

# ---------------------------------------------------------------------------
paso "2. outgroup y grupo de interes"
grep -q "^>${OUTGROUP}\([[:space:]]\|$\)" "$ALN" \
  || fallo "'$OUTGROUP' no esta en $ALN (mira los nombres de arriba)"
ok "$OUTGROUP presente"
faltan=""
for c in ${IBIZA//,/ }; do
  grep -q "^>${c}\([[:space:]]\|$\)" "$ALN" || faltan="$faltan $c"
done
[ -z "$faltan" ] || fallo "faltan cepas de Ibiza en el alineamiento:$faltan"
ok "las 5 cepas de Ibiza presentes"

# ---------------------------------------------------------------------------
paso "3. arbol de maxima verosimilitud"
if [ -s "${PREFIJO}.tree" ]; then
  ok "${PREFIJO}.tree ya existe, no lo rehago (borralo para forzar)"
else
  echo "  FastTree sobre $N secuencias, esto tarda un rato..."
  FastTree -nt -gtr "$ALN" > "${PREFIJO}.tree"
fi
H=$(python3 -c "
import re,sys
s=open('${PREFIJO}.tree').read()
print(len(re.findall(r'[(,]\s*([^(),:;]+)\s*:', s)))")
printf '  hojas en el arbol: %s\n' "$H"
[ "$H" = "$N" ] || fallo "el arbol tiene $H hojas y el alineamiento $N secuencias"
ok "el arbol cubre todas las secuencias"

# ---------------------------------------------------------------------------
paso "4. enraizar en $OUTGROUP"
python3 cfml_tools.py reroot "${PREFIJO}.tree" "$OUTGROUP" "${PREFIJO}_rooted.tree"
ok "escrito ${PREFIJO}_rooted.tree"

# ---------------------------------------------------------------------------
if [ "${CFML_SALTAR:-0}" = "1" ]; then
  paso "5-7. omitidos (CFML_SALTAR=1)"
  echo "  Para lanzar la corrida:  bash $0 $ALN $OUTGROUP $PREFIJO $BED"
  exit 0
fi

paso "5. ClonalFrameML"
echo "  ATENCION: con $N genomas esto puede tardar horas."
echo "  Si prefieres dejarlo en segundo plano, corta aqui con Ctrl-C y lanza:"
echo "    nohup ClonalFrameML ${PREFIJO}_rooted.tree $ALN $PREFIJO > ${PREFIJO}.log 2>&1 &"
echo
inicio=$(date +%s)
ClonalFrameML "${PREFIJO}_rooted.tree" "$ALN" "$PREFIJO" 2>&1 | tee "${PREFIJO}.log"
printf '  tiempo: %s s\n' "$(( $(date +%s) - inicio ))"

# ---------------------------------------------------------------------------
paso "6. salidas de ClonalFrameML"
for f in "${PREFIJO}.labelled_tree.newick" "${PREFIJO}.importation_status.txt" \
         "${PREFIJO}.em.txt"; do
  [ -s "$f" ] || fallo "falta o esta vacio: $f"
  printf '  %-45s %s\n' "$f" "$(wc -l < "$f") lineas"
done
echo
echo "  parametros estimados:"
head -4 "${PREFIJO}.em.txt" | sed 's/^/    /'

# ---------------------------------------------------------------------------
paso "7. donde quedo la raiz y donde esta la senal"
ARG=(check "${PREFIJO}.labelled_tree.newick" "${PREFIJO}.importation_status.txt"
     --grupo "$IBIZA" --cromosoma "$CROMOSOMA")
if [ -f "$BED" ]; then ARG+=(--bed "$BED"); fi
python3 cfml_tools.py "${ARG[@]}" | tee "${PREFIJO}.comprobacion.txt"

paso "listo"
cat <<EOF
  Lo que hay que mirar en el paso 7:

  1. Que el grupo de Ibiza salga como monofiletico, y con que rama.
     Si sale NO monofiletico, el enraizado no ha hecho su trabajo.
  2. En la tabla de enriquecimiento, si la rama de Ibiza encabeza la lista.
     Si la encabeza, los dos metodos coinciden en la misma rama y la
     introgresion queda confirmada por via independiente.
     Si sigue encabezando una rama de los outgroups de pauca, la polaridad
     no la resuelve ClonalFrameML ni con este enraizado.

  Guardado en ${PREFIJO}.comprobacion.txt
EOF
