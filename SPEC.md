# SPEC — Aerodinámica de autos v1.1.0 (RE-RENDER, esqueleto maestro)

## Contexto

Re-render de `aerodinamica-autos` v1.0.0 a v1.1.0.
La v1.0.0 NO cumple el esqueleto maestro (guía de marca §2.3),
verificado en fotogramas leídos 2026-12-09 (vídeo
`aerodinamica-autos-9x16.mp4`, md5 `4eade1b2581e31b7ad558ea749c2090e`):

- Dura **53,0 s** (debe quedar en 45,0 s exactos).
- **SIN audio**: ffprobe muestra solo la pista h264; `render_video.py`
  dice «Sin audio» y `tarjeta_suscripcion.py` crea un segmento
  «sin audio». El audio es obligatorio.
- **Sin música**: no hay ninguna pista en el repo ni en el vídeo
  (tampoco «Heroic Age»); el texto de publicación marca PENDIENTE
  de música/licencia. El re-render lleva música propia CC0
  sintetizada (variante ambiente armónico suave, fluidos) y el pie
  se corrige a «Música: propia, CC0 1.0».
- Cabecera **sin logo v2 gráfico ni «REOX LAB»** durante la
  simulación: la banda vino superior solo lleva la pregunta y la
  velocidad. El pie negro lleva el lema y «Modelado con OpenFOAM»
  en la franja inferior (y≈1870, bajo la UI de las apps): la
  pastilla de herramienta debe ir bajo la cabecera (y ≈ 130–200).
- **Sin núcleo técnico**: a t=22 y t=39 se ve la misma lámina de
  los 4 autos; no hay fragmento de código a 20–24 s.
- **Sin veredicto en pantalla**: el Cd por auto está en cada
  franja, pero no hay lámina de veredicto (reflujo 56 % frente a
  91–93 %, escalado v²) que responda la pregunta inicial.
- Tarjeta final (t=51,5) sobre fondo **carbón**, no vino;
  «Suscríbete» sin ¡!; `@reoxlab` en blanco, no dorado; lema en
  gris fino. Debe ser el diseño vino único.
- Cifras en pantalla con **punto decimal** (Cd 1.47): la guía
  exige coma decimal (1,47).
- Sin leyenda de crédito al autor original en los fotogramas
  (nada de «Inspirado en…» ni «de [autor]»): mantenerlo así. La
  referencia al reel original queda SOLO en README/docs internos,
  nunca en el vídeo ni en el texto de publicación.
- Lo que SÍ está bien y se conserva: gancho con la pregunta y la
  simulación en movimiento desde t=0; las 4 franjas con líneas de
  corriente reales y campo de color; los números medidos.

La CFD y los números medidos NO cambian. El texto de publicación
se conserva tal cual salvo el pie de música (ver arriba).
**Agendado jue 21 ene 2027 19:00 CST en las 5 redes.**

Repo: `/home/rixuko/aerodinamica-autos` (rama `dev`, remoto
`origin` Gitea `fpena/aerodinamica-autos`). OpenFOAM 13
(simpleFoam estacionario, k-ω SST). Entorno Skynet: el venv de
render de Skynet en `/home/rixuko/venvs/reoxlab-render` y las
rutas `/home/rixuko/` de esa máquina. Logo v2:
`/home/rixuko/logo-v2.png` (verificar en Skynet; la ruta
`logotipo-horizontal-v2-blanco.png` citada en SPECs anteriores
NO existe en Skynet). Fuente Montserrat instalada en Skynet
(verificar ruta; en Magi era `~/.fonts/Montserrat-Variable.ttf`).

## PROHIBIDO re-correr el CFD

Los 12 casos (4 perfiles × 3 velocidades: 80, 121 y 161 km/h)
YA están simulados y medidos. **NO se regeneran los casos ni se
relanzan las corridas de OpenFOAM.** El re-render es SOLO un
re-corte del vídeo a partir de los campos y el resumen que ya
existen (`resultados/campos/*.npz`, `resultados/streamlines/*.npz`,
`resultados/cd.csv`). Si `resultados/` no está en el clon, avisar:
no inventar campos ni números.

## Entrega

- Vídeo: `out/aerodinamica-autos-9x16-v110.mp4`, **45,0 s
  exactos**, 1080×1920, 30 fps, h264, **con pista de audio real**
  (música propia CC0 sintetizada, sin voz genérica, sin narración).
- Español en pantalla, unidades SI (km/h, m/s), **coma decimal**
  en todas las cifras, **una cifra por plano**.
- Sin leyenda de crédito al autor original en el vídeo.
- Toda función nueva o tocada lleva comentario/docstring en español.
- Tests en verde (pytest del proyecto, con los tests nuevos).
- Commit en `dev` + push a `origin/dev`. Informe con HEAD, tests,
  md5 del vídeo y números medidos.

## Esqueleto maestro (45 s, guía §2.3)

Capas fijas: logo v2 (gráfico, no solo texto) en cabecera desde el
fotograma 0 junto a `REOX LAB`; pastilla «Modelado con OpenFOAM»
bajo la cabecera (y ≈ 130–200); simulación a cuadro completo 9:16
(las 4 franjas llenan el cuadro, sin aire vacío); música propia
CC0; zonas seguras libres. Crédito de herramienta fijo:
«Modelado con OpenFOAM» visible (regla 2026-12-03).

1. **0–3 s — Gancho:** los 4 autos YA en movimiento desde el
   fotograma 0 (líneas de corriente animadas sobre el campo de
   color), con la pregunta en grande encima (1 línea): «¿Qué auto
   corta mejor el aire?». Cero código. Nada de portada estática.
2. **3–10 s — Referencia:** se señala la región de interés (la
   estela detrás de cada auto) y la condición que se va a variar
   (viento de 80 a 161 km/h); una cifra por plano (80 km/h).
3. **10–20 s — Cambio:** el viento sube de 80 a 161 km/h con el
   mismo encuadre; se ve la estela crecer y el Cd mantenerse.
4. **20–24 s — Núcleo técnico:** sobre la simulación, fragmento
   FIJO de 1–6 líneas clave, letra grande. En CFD son líneas
   clave del diccionario + malla + parámetros reales (guía §2.3):
   usar líneas reales del caso OpenFOAM (p. ej. solver
   `simpleFoam`, k-ω SST, malla y velocidades) y mostrar la malla.
   El archivo completo queda en el repo y enlazado en la
   descripción.
5. **24–36 s — Contraste:** los 4 autos con la misma escala de
   color a 161 km/h; se señala dónde divergen (la estela del GT3
   es la más limpia: reflujo 56 % frente a 91–93 % en los sedanes).
6. **36–42 s — Veredicto:** se responde la pregunta inicial con
   los números MEDIDOS: el Porsche 911 GT3 corta el aire mucho
   mejor: Cd (2D) **0,79** frente a **1,42–1,47** en los sedanes;
   reflujo **56 %** frente a **91–93 %**; al duplicar la velocidad
   (80 → 161 km/h) la fuerza de arrastre se multiplica por **4**
   (crece con el cuadrado de la velocidad). Advertir en una línea
   que son geometrías simplificadas, no CAD reales, y Cd 2D.
7. **42–45 s — Tarjeta final (3 s, diseño único):** fondo vino
   `#80001E`, «¡Suscríbete!» en dorado, lema «Ciencia y tecnología
   sin humo» en blanco, `@reoxlab` en dorado. Solo al final.

## Números (NO cambian; de `resultados/cd.csv`)

| Auto | Cd 80 km/h | Cd 121 km/h | Cd 161 km/h | Cd medio | Reflujo a 161 km/h |
|---|---|---|---|---|---|
| Chevrolet Malibu | 1,471 | 1,469 | 1,469 | 1,470 | 0,933 |
| Toyota Corolla | 1,470 | 1,465 | 1,464 | 1,466 | 0,909 |
| Nissan Altima | 1,418 | 1,416 | 1,412 | 1,415 | 0,912 |
| Porsche 911 GT3 | 0,793 | 0,790 | 0,788 | 0,790 | 0,564 |

Escalado v²: al duplicar la velocidad la fuerza se multiplica por
~4 (p. ej. Malibu: 66,2 N a 80 km/h → 264,3 N a 161 km/h). Cd casi
constante con la velocidad en cada auto (variación < 0,5 %).
Ojo: son Cd 2D, no los Cd 3D de las fichas; lo que se sostiene es
la comparación entre los cuatro autos con el mismo método.

## Qué quitar respecto a v1.0.0

- La duración 53,0 s (ahora 45,0 s exactos).
- La ausencia de audio (ahora pista de audio real con música CC0).
- La cabecera sin logo v2 ni «REOX LAB» durante la simulación.
- La pastilla de herramienta en el pie inferior (ahora bajo la
  cabecera).
- La tarjeta final en carbón con «Suscríbete» sin ¡! y @reoxlab
  en blanco (ahora el diseño vino único).
- El punto decimal en pantalla (ahora coma decimal).

## Render

Reutilizar `video/render_video.py` adaptando duraciones y escenas
al esqueleto de arriba (los campos no cambian; la interpolación
entre los 3 campos resueltos por auto sigue documentada en
`docs/modelo.md` como mezcla entre estados estacionarios, no un
transitorio). Añadir la música CC0 sintetizada (replicar y
adaptar `soundtrack()` de `pong-ia/render.py`: variante ambiente
armónico suave para fluidos) y mezclarla con ffmpeg (AAC).
Añadir/actualizar tests: duración 45,0 s; 1080×1920; 30 fps;
pista de audio presente; primer fotograma con simulación en
movimiento (no portada); núcleo técnico con fragmento de código
a 20–24 s; veredicto con Cd 0,79 a 36–42 s; tarjeta final vino
solo en los últimos 3 s.

## Verificación antes de entregar

- `ffprobe`: 1080×1920, 30 fps, 45,0 s, pista de audio presente.
- Fotogramas leídos: t≈0 (gancho en movimiento), t≈22 (núcleo
  técnico), t≈39 (veredicto), t≈43,5 (tarjeta).
- `md5sum` del vídeo anotado en el informe.
- `git log --oneline -3` y `git status` limpio tras el push;
  HEAD = origin/dev.
- Crons (SOLO tras verificar y con indicación expresa del
  coordinador): actualizar la ruta del vídeo y la duración en los
  3 crons (IG/Threads `publish-aerodinamica-autos-ig-threads`,
  FB/YT `schedule-aerodinamica-autos-fb-yt-dec24`, X
  `schedule-aerodinamica-autos-x-dec24`). OJO: los 3 llevan una
  guarda que exige el archivo de 53,0 s y música resuelta, y se
  niegan a programar/publicar si no se cumple: al pasar a la
  v1.1.0 (45,0 s, música CC0) hay que actualizar la guarda en los
  3, no solo la ruta, o no dispararán nada.
