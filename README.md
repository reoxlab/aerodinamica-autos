# Aerodinámica de autos — Reox Lab

¿Qué auto corta mejor el aire? Cuatro perfiles laterales 2D en un
túnel de viento virtual, con el viento subiendo de 80 a 161 km/h
(50–100 MPH en el reel original). El escenario es el reel de
[@spectrometry.mp4, DgeomKLug9F](https://www.instagram.com/reel/DgeomKLug9F/)
(publicado 2026-12-02, 1,144 likes).

Vídeo vertical 9:16 en español: `out/aerodinamica-autos-9x16-v110.mp4`
(renderizado con PIL + ffmpeg en Skynet, véase
`video/render_video.py`). Dura **45,0 s exactos** (30 fps, h264,
con pista de audio AAC de música propia CC0 1.0 sintetizada)
siguiendo el esqueleto maestro v1.1.0: logo v2 y pastilla
«Modelado con OpenFOAM» bajo cabecera, gancho en movimiento desde
t=0, referencia a 80 km/h, rampa 80→161 km/h, núcleo técnico con
líneas reales de OpenFOAM y esquema de malla, contraste a 161 km/h,
veredicto medido y tarjeta final vino `#80001E` (42–45 s).

**Modelado con OpenFOAM** (OpenFOAM 13; el crédito aparece también
en pantalla durante el vídeo en la pastilla fija bajo cabecera).

## Veredicto (de nuestras corridas)

**El Porsche 911 GT3 corta el aire mucho mejor que los tres
sedanes.** A 161 km/h su estela es la más limpia (reflujo 0.56
frente a 0.91–0.93 en los sedanes) y su Cd 2D es casi la mitad
(0.79 frente a 1.42–1.47). Los tres sedanes desprenden una
burbuja de recirculación enorme detrás; el GT3, más bajo y con
alerón, mantiene el flujo pegado mucho más tiempo. Al duplicar
la velocidad (de 80 a 161 km/h) la fuerza de arrastre se
multiplica por ~4 en los cuatro autos, como predice el
escalado v².

## El método, en una línea

OpenFOAM 13, `simpleFoam` estacionario, k-ω SST, 4 perfiles
simplificados (no CAD reales) × 3 velocidades (80, 121 y 161 km/h).
Líneas de corriente reales: RK4 sobre el campo de velocidad
resuelto (ds = 0.02 m, parada a < 2 % de U_inf; semillas aguas
arriba y en la estela). Cd por unidad de profundidad con el área
frontal H × 1 m. Todo el método, las ecuaciones, los supuestos y
los límites están en `docs/modelo.md`.

## Resultados

Cd 2D por unidad de profundidad (área frontal H × 1 m) y reflujo
(fracción de la ventana de estela con Ux < 0), de
`resultados/cd.csv`. El Cd es casi constante con la velocidad en
cada auto (variación < 0.5 % entre 80 y 161 km/h): el escalado
v² se cumple — al duplicar la velocidad la fuerza se multiplica
por ~4 (p. ej. Malibu: 66.2 N a 80 km/h → 264.3 N a 161 km/h).

| Auto | Cd 80 km/h | Cd 121 km/h | Cd 161 km/h | Cd medio | Reflujo a 161 km/h |
|---|---|---|---|---|---|
| Chevrolet Malibu | 1.471 | 1.469 | 1.469 | 1.470 | 0.933 |
| Toyota Corolla | 1.470 | 1.465 | 1.464 | 1.466 | 0.909 |
| Nissan Altima | 1.418 | 1.416 | 1.412 | 1.415 | 0.912 |
| Porsche 911 GT3 | 0.793 | 0.790 | 0.788 | 0.790 | 0.564 |

Ojo: son Cd 2D, no los Cd 3D de las fichas (véase «Límites
declarados»): el valor absoluto está inflado por el 2D y el
bloqueo del túnel; lo que se sostiene es la comparación entre
los cuatro autos con el mismo método.

## Cómo reproducirlo

```bash
python3 scripts/generar_casos.py     # escribe los 12 casos
./scripts/correr_openfoam.sh         # malla + simpleFoam (OpenFOAM 13)
python3 scripts/exportar_campo.py    # campos a rejilla regular
python3 scripts/calcular_cd.py       # Cd y reflujo -> resultados/cd.csv
python3 scripts/trazar_streamlines.py
python3 video/render_video.py        # out/aerodinamica-autos-9x16-v110.mp4 (45 s + audio CC0)
python3 -m pytest tests/ -q
```

## Límites declarados

2D, estacionario (estela media, no desprendimiento transitorio),
sin capas límite resueltas (funciones de pared), suelo fijo y
ruedas paradas, geometrías simplificadas. El Cd es un Cd 2D
comparable entre los cuatro autos, no el Cd 3D de la ficha del
fabricante. Detalle completo en `docs/modelo.md`.
