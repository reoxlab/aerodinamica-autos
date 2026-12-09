# Modelo: aerodinámica de autos (Reox Lab)

## El problema

El reel de referencia ([@spectrometry.mp4, DgeomKLug9F](https://www.instagram.com/reel/DgeomKLug9F/),
publicado 2026-12-02, 1,144 likes) compara el flujo de aire alrededor de
cuatro autos — Chevrolet Malibu, Toyota Corolla, Nissan Altima y
Porsche 911 GT3 — mientras el viento sube de 50 a 100 MPH. Este
proyecto reproduce esa comparación con CFD real (OpenFOAM 13) y
líneas de corriente trazadas integrando el campo de velocidad
resuelto, no dibujadas a mano.

## Veredicto (de nuestras corridas)

**El Porsche 911 GT3 tiene el flujo más limpio de los cuatro.**
A 161 km/h su reflujo en la estela es 0.564 (los sedanes:
0.909–0.933) y su Cd 2D medio es 0.790 (los sedanes: 1.415–1.470).
Los tres sedanes desprenden una burbuja de recirculación enorme
detrás del auto; el GT3, más bajo (1.28 m) y con alerón trasero,
mantiene el flujo pegado y su estela es mucho menor. El
orden entre los sedanes es estrecho: Altima (1.415) algo mejor
que Corolla (1.466) y Malibu (1.470). Al duplicar la velocidad
(de 80 a 161 km/h) la fuerza de arrastre se multiplica por ~4
en los cuatro autos (Malibu 66.2 → 264.3 N; GT3 31.1 → 123.4 N),
como predice el escalado v² con Cd casi constante (variación
< 0.5 % por auto entre 80 y 161 km/h).

Advertencia honesta: son Cd 2D, inflados por el 2D y el bloqueo
del túnel (24 %); no son los Cd 3D de las fichas del fabricante
(~0.27–0.30). Lo que se sostiene es la comparación entre los
cuatro autos con el mismo método, no el valor absoluto.

## Método

**Modelado con OpenFOAM** (OpenFOAM 13; el crédito aparece también
en pantalla durante el vídeo).

OpenFOAM 13, solver `simpleFoam` (incompresible, estacionario),
modelo de turbulencia RAS k-ω SST, aire newtoniano con
ν = 1.48e-5 m²/s (15 °C) y ρ = 1.225 kg/m³. Dominio 2D (plano x-y,
rebanada delgada 3D de 0.1 m de espesor): x en [-5, 13] m con el
morro en x = 0, y en [0, 6] m. La rebanada es 3D porque
snappyHexMesh rechaza parches `empty` (su relajación tras el snap
exige malla 3D): delante y detrás son parches `patch` con
condición `slip`, así que el flujo es invariante en z (cuasi-2D).
Malla base blockMesh de 300 × 100 × 1 (6 cm) y
snappyHexMesh con refinamiento nivel 2 en la superficie del auto
(1.5 cm) y nivel 1 en la caja que cubre el auto y su estela
(3 cm), sin capas límite: en las paredes se usan
funciones de pared (`kqRWallFunction`, `omegaWallFunction`,
`nutkWallFunction`). 1500 iteraciones por caso, residuos a 1e-5.
El Cd de cada caso es el promedio de las 3 últimas escrituras
de forces.dat (iteraciones 1300, 1400 y 1500), más estable que
un solo paso frente a la oscilación residual de SIMPLE: la
estela de un cuerpo romo desprende vórtices y el estacionario
no converge a un punto fijo, sino que oscila alrededor de una
media; la cola promediada es el estimador honesto.

El túnel se dimensionó para limitar el bloqueo: con el techo a
6 m, el auto (1.47 m) bloquea el 24 % de la altura. Un túnel de
3 m (49 % de bloqueo, primer intento) daba Cd absurdos (~3)
por la aceleración forzada sobre el techo; con 6 m los valores
vuelven a un rango plausible. El bloqueo restante se declara
como límite: el Cd 2D sigue algo inflado respecto al aire libre.

Condiciones de contorno: entrada con velocidad fija U_inf y
k, ω de intensidad turbulenta 1 % (k = 1.5·(I·U)²,
ω = √k/(Cμ^0.25·L) con L = 0.10 m); salida a presión cero;
suelo y carrocería noSlip; techo slip.

## Ecuaciones

Arrastre por unidad de profundidad (la rebanada tiene 0.1 m):

```
q = ½·ρ·U_inf²            (presión dinámica, Pa)
Fx' = Fx_rebanada / 0.1   (fuerza por metro de profundidad, N/m)
Cd  = Fx' / (q · H)       (H = altura frontal de la carrocería, m)
```

El área frontal de referencia es H × 1 m de ancho: es un Cd 2D,
comparable entre los cuatro autos porque todos usan la misma
definición, pero NO es directamente el Cd 3D de la ficha del
fabricante (que incluye ruedas, bajos, espejos y el ancho real).
Escalado: con Cd constante, Fx ∝ U²; al duplicar la velocidad
(de 80 a 161 km/h) la fuerza se multiplica por ~4.

## Líneas de corriente (orden expresa del proyecto)

Se integran sobre el campo de velocidad real muestreado en
rejilla regular (paso 0.05 m), con el integrador documentado aquí:

- **Muestreo:** cada celda contribuye al nodo más cercano; los
  nodos de fluido sin celdas (la rejilla es más fina que la
  malla en algunas zonas) se rellenan con el promedio de sus
  vecinos con datos, hasta 8 pasadas. Los nodos dentro del
  sólido nunca se rellenan: quedan a velocidad cero, así que las
  líneas se detienen al tocar la carrocería.

- **Integrador:** Runge-Kutta clásico de 4º orden (RK4) en
  longitud de arco, dx/ds = U/|U|, vectorizado sobre todas las
  semillas a la vez (NumPy).
- **Paso:** ds = 0.02 m (menor que el paso de la rejilla, 0.05 m).
- **Interpolación:** bilineal del campo (Ux, Uy) en cada punto.
- **Parada:** rapidez local < 2 % de U_inf (aire parado o sólido),
  salida de la rejilla, o 1,200 pasos (24 m de línea).
- **Semillas:** 22 aguas arriba (x = -3.3 m, y de 0.15 a 2.90 m)
  integradas hacia adelante, más 8 en la estela (x = L + 0.4 m,
  y de 0.15 a 1.30 m) integradas en ambos sentidos. La fila de la
  estela es necesaria: una línea que solo viene de aguas arriba
  rodea la burbuja de recirculación sin entrar en ella, así que
  sin esas semillas los vórtices no se verían.
- **Longitud mínima:** se descartan las líneas de menos de 0.5 m
  (choques casi inmediatos contra el muro).
- **Corte en el sólido:** tras el trazado, cada línea se parte
  en sus tramos fuera de la carrocería y del alerón
  (`quitar_solido`): si una línea entra en el sólido se corta en
  el borde y se reanuda al salir, así que ninguna línea guardada
  cruza el auto. El corte geométrico es necesario porque el
  criterio de parada por campo no basta junto al muro: una línea
  de estela del GT3 integrada hacia atrás rozaba el techo ~2 mm
  por dentro (la velocidad interpolada junto al muro seguía
  sobre el umbral) y dejaba 4-6 vértices dentro del sólido.
- **Recorte a la ventana:** al dibujar, cada línea se recorta al
  rectángulo de visualización (x en [-1.2, 6.35] m, y en
  [0, 2.8] m) antes de pasar a píxeles. Las líneas altas suben
  hasta ~3.9 m aguas abajo por el desplazamiento del flujo sobre
  el auto; sin el recorte, los tramos por encima de 2.8 m se
  dibujaban en la franja de arriba —que se pinta después y por
  tanto por encima de la silueta ya dibujada— y se veían como
  líneas doradas y blancas cruzando la carrocería y las ruedas
  de los tres sedanes (defecto de v0.1.0; el GT3, franja inferior,
  no lo mostraba porque nada se dibuja debajo de él). El flujo
  bajo el auto (canal inferior, y < 0.14 m) queda dentro de la
  ventana y se conserva.

El vídeo anima un cometa brillante que avanza por cada línea a
una rapidez proporcional al viento: es animación del trazo, no
un campo transitorio. El campo de color de fondo es |U|/U_inf
del campo resuelto (o de la mezcla lineal entre los dos campos
resueltos vecinos, véase abajo).

## Barrido reducido (justificación)

El barrido completo (4 autos × 5 velocidades) no se corre: son
12 corridas estacionarias (4 autos × 3 velocidades: 50, 75 y
100 MPH = 80, 121 y 161 km/h). El Cd es casi independiente de
la velocidad en este régimen (medido: variación < 0.5 % por auto
entre 80 y 161 km/h; el test exige < 25 %), así que 3 puntos bastan
para el escalado ~v² y
para interpolar el campo en el vídeo. El vídeo muestra 9 pasos
de velocidad (cada ~10 km/h) obtenidos por mezcla lineal de los
campos resueltos vecinos: es una interpolación entre estados
estacionarios, no una simulación transitoria, y se declara como tal.

## Geometrías (simplificadas, no CAD reales)

Perfiles laterales 2D construidos a partir de longitudes y alturas
redondeadas de las fichas públicas de cada modelo (ver
`src/aerodinamica/geometria.py`, dict COCHES). El borde superior
sigue morro-capó-parabrisas-techo-medallón-cajuela-trasera en
segmentos rectos; el borde inferior va a la altura libre al suelo
con dos huecos rectangulares (pasos de rueda) en las posiciones de
los ejes. El GT3 es más bajo (1.28 m frente a ~1.45 m), con
menor altura libre (0.10 m) y alerón trasero unido a la cajuela
por una aleta central.

| Auto | Longitud (m) | Altura (m) | Libre al suelo (m) | Batalla (m) |
|---|---|---|---|---|
| Chevrolet Malibu | 4.92 | 1.47 | 0.14 | 2.83 |
| Toyota Corolla | 4.63 | 1.44 | 0.14 | 2.70 |
| Nissan Altima | 4.90 | 1.45 | 0.14 | 2.82 |
| Porsche 911 GT3 | 4.57 | 1.28 | 0.10 | 2.46 |

No se modelan retrovisores, manijas, bajos, ruedas separadas ni
detalles de la carrocería. Las ruedas del vídeo son solo dibujo
(círculos oscuros en los huecos del polígono).

## Supuestos y límites

- **2D:** el flujo es lateral puro; no hay flujo alrededor de los
  laterales del auto ni estela tridimensional. Los vórtices que se
  ven son de la estela 2D.
- **Estacionario:** la estela real a estos Reynolds es
  transitoria (desprendimiento de vórtices); el RANS estacionario
  da la estela media. Las líneas de corriente son las del campo
  medio, no instantáneas.
- **Sin capas límite resueltas:** con funciones de pared y celdas
  de 1.25 cm junto al muro, el Cd tiene un sesgo sistemático
  (típicamente se sobrestima el arrastre viscoso). Los valores
  absolutos son aproximados; la comparación entre autos — misma
  malla, mismo método — es lo que se sostiene.
- **Sin ruedas girando ni suelo móvil:** el suelo es fijo y las
  ruedas no giran; el flujo bajo el auto es aproximado.
- **Reynolds:** con L ≈ 4.6–4.9 m y U = 22–45 m/s,
  Re ≈ 7e6–1.4e7 (totalmente turbulento).
- **MPH solo en documentación:** en pantalla todo está en km/h
  y m/s; MPH aparece solo aquí y en el README como referencia de
  la fuente original.

## Indicador de estela (reflujo)

Para cada caso se mide la fracción de la ventana de estela
(x en [L, L+2] m, y en [0.05, 1.20] m) con Ux < 0: es el tamaño
relativo de la burbuja de recirculación detrás del auto. Un valor
mayor indica una estela más grande y sucia. Se guarda en
`resultados/cd.csv` (columna `reflujo`).

## Revisión Hydrogen (2026-12-03, antes del barrido)

Revisión por lectura con Hydrogen (agy-rixuko) del método, los
diccionarios y el código, con veredicto inicial NO APTO y 6
hallazgos; todos corregidos antes del barrido definitivo:

1. **Parches del GT3:** el STL lleva dos sólidos (`car`, `wing`)
   y `snappyHexMeshDict` no declaraba `regions`, así que snappy
   creaba los parches `car_car`/`car_wing` y `simpleFoam`
   abortaba («Cannot find patchField entry for car_car»,
   verificado en el log). Corregido: `regions { car { name car; }
   wing { name wing; } }`.
2. **Columnas de forces.dat:** el lector sumaba `px + vy` en
   lugar de `px + vx` (los vectores tienen 3 componentes, no 4).
   Corregido y cubierto con test de regresión.
3. **STL:** vértice duplicado en el polígono (arista de longitud
   cero) y tapas trianguladas por abanico desde el centroide,
   que en el alerón en T cae fuera del polígono. Corregido:
   sin vértice duplicado y triangulación por recorte de orejas.
4. **RK4:** si una subetapa caía en sólido, la línea avanzaba
   un paso completo por re-normalización. Corregido: la línea se
   detiene sin avanzar.
5. **Muestreo:** las celdas fuera de la rejilla se apilaban en
   los nodos frontera (`np.clip`); ahora se descartan, y los
   nodos del sólido se fuerzan a cero tras el muestreo.
6. **Uz 3D:** el refinamiento isotrópico de snappy crea varias
   celdas en z y `Uz` se resuelve (no es un 2D puro). Se acepta
   como límite declarado: el flujo es cuasi-2D y la fuerza se
   integra sobre la rebanada completa.

## Herramientas (créditos de simulación y cálculo)

- **OpenFOAM 13** — simulación CFD (solver `simpleFoam`, k-ω SST,
  malla con `blockMesh` + `snappyHexMesh`). Crédito visible en
  pantalla durante el vídeo («Modelado con OpenFOAM»).
- **Python + NumPy** — muestreo del campo en rejilla, interpolación
  entre velocidades e integración RK4 de las líneas de corriente
  (procesado y cálculo; la simulación en sí es OpenFOAM, por eso
  en pantalla solo se acredita «Modelado con OpenFOAM»).
- **PIL + ffmpeg** — render del vídeo 1080×1920 a 30 fps (45,0 s) con música propia CC0 1.0 sintetizada (AAC).
- **pytest** — tests de geometría, Cd, líneas de corriente y vídeo.
- **Matplotlib** — figuras de diagnóstico (no aparecen en el vídeo).

## Archivos

- `scripts/generar_casos.py` — escribe los 12 casos OpenFOAM.
- `scripts/correr_openfoam.sh` — malla + resuelve cada caso.
- `scripts/exportar_campo.py` — campos U a rejilla regular (.npz).
- `scripts/calcular_cd.py` — Cd y reflujo a `resultados/cd.csv`.
- `scripts/trazar_streamlines.py` — líneas de los 9 pasos por auto.
- `video/render_video.py` — vídeo 1080x1920 con PIL + ffmpeg
  (45,0 s exactos: 7 escenas del esqueleto maestro + música CC0).
- `video/tarjeta_suscripcion.py` — tarjeta final vino `#80001E`
  («¡Suscríbete!», @reoxlab, lema); integrada directamente en
  `render_video.py` en v1.1.0.
- `tests/` — geometría, Cd/escalado, líneas y vídeo (pytest).
