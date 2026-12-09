# Prerregistro: valor de la información por objetivo (VoI) — UHI v6.1, IJA

**Cerrado:** 1 de diciembre de 2026, 11:47 (America/El_Salvador, CST).  
**Propósito:** un análisis de valor de la información *por objetivo*, anunciado *antes* de correr el código, que cubra la laguna que el propio manuscrito deja explícita (UC4 es global; el cálculo por planeta se aplazó). No sustituye el Sobol ni el caso demostración instrumental (`demo_ija`). No se inventan mediciones, umbrales ni citas.

Este archivo se escribe **antes** de instalar dependencias, de capturar realizaciones o de calcular ningún ΔP o Δrango. No se modifica después de calcular su SHA-256. El informe irá en `RESULTADOS_VOI.md` y citará esa huella.

**Restricciones que se respetan:** se trabaja solo en `/workspace/proyectos/uhi/debilidades_ija/`; no se tocan versiones congeladas (`uhi_release_v5.2`, `uhi_run`, v1–v4, `lab_v04`) ni el clon de solo lectura de v6.1.1; no se ejecutan `refcheck`, `genbib.py` ni `mkverif.py`; no se usa el PC de Effy; no se edita `ija_v1`; no se sube ni se hace push de nada; no se re-puntúa a posteriori (si un experimento falla o el tiempo es inviable, se informa; no se recortan draws, objetivos ni umbrales ya fijados aquí).

---

## 1. Pregunta, fijada de antemano

En las listas **rocosas** de UHI v6.1 a **5σ**, para cada planeta del top 10 nominal de JWST y del top 10 nominal de ELT/PCS: si se midiera, de una en una, una magnitud que el manuscrito ya señala como palanca (un radio donde hoy no hay radio medido; una masa verdadera donde hoy solo hay \(M\sin i\) o una masa de relación masa–radio; una edad estelar donde el catálogo no tiene edad), ¿cuánto cambiarían, en esperanza, la probabilidad de pertenecer al top 10 de *su* lista de instalación, \(P(\mathrm{top}\,10)\), y el rango por realización en esa lista?

El manuscrito (implicaciones de UC4) dice que la costa XUV mueve las listas rocosas en conjunto, y que «the third input, the transition mass used when only a minimum mass is known, points to a second lever: radii or true masses for the nearby non-transiting planets that dominate the ELT list». También dice que la pregunta por objetivo «requires a separate value-of-information calculation on the existing realisations and is deferred». Este análisis es esa cuenta, sobre realizaciones de la configuración oficial, no un nuevo Sobol ni un recálculo de las listas publicadas.

---

## 2. Código, umbral, draws y semilla

- **Código:** el clon de solo lectura ya presente en `/workspace/proyectos/uhi/demo_ija/uhi-habitability-index/`, etiqueta **v6.1.1**, commit que se anotará al arrancar (el de la demostración IJA fue `8095b5beb8ffc731ca7b3fd287eeaa40a5c23610`). No se modifica ese árbol. Los envoltorios, tests y salidas viven solo en `debilidades_ija/`.
- **Configuración:** variante `main` (producción, arreglos de v6.1 encendidos, no `--legacy`).
- **Umbral:** \(k = 5\). **Draws:** \(n = 10{,}000\). **Semilla del modelo:** `42`. **Catálogo:** `pscomppars_2026-11-18.csv`, MD5 `f2f70b24e67a9054940267e8081c81e8`.
- **Rama y listas:** solo la rama **rocosa**. Listas JWST y ELT por separado (`transiting == 1` / `0`) *antes* de ranquear cada realización, como en `analysis/topN_membership_v61.py` (se copia la *definición* de rango; no se llama ese script tal cual, porque afirma identidad bit a bit contra los CSV publicados y no aplica a matrices reponderadas). Planetas con puntuación nula en una realización reciben, como en `finalize` oficial, el rango \(n_{\mathrm{pos}}+1\). \(P(\mathrm{top}\,10)\) es la fracción de realizaciones en las que el planeta sobrevive y queda entre los diez primeros de *su* instalación.
- **No** se restringe el catálogo con `names=` al generar la línea base: el propio `run_v6` avisa que eso altera el generador principal. Se corre el catálogo completo una vez, se guardan las realizaciones, y solo entonces se actualiza un objetivo por vez.

---

## 3. Objetivos

Los diez planetas rocosos de cada lista a 5σ, en el orden nominal del manuscrito (Tablas JWST y ELT; el caso `demo_ija` reprodujo el mismo conjunto y el mismo orden):

- **JWST (tránsito):** TRAPPIST-1 e, Kepler-442 b, TRAPPIST-1 f, TRAPPIST-1 d, TOI-1452 b, Gliese 12 b, Kepler-452 b, Kepler-1544 b, Kepler-1649 c, TRAPPIST-1 g.
- **ELT/PCS (no tránsito):** GJ 273 b, Wolf 1061 c, GJ 1061 d, Proxima Cen b, GJ 3378 b, Ross 128 b, GJ 251 b, GJ 682 b, GJ 433 d, Gl 725 B c.

No se añaden ni se quitan planetas después de ver resultados. Si un nombre no coincidiera exactamente con el de la instantánea, se detiene y se informa; no se «adivina» el identificador.

---

## 4. Mediciones aplicables (regla de inclusión, fija)

Cada medición se aplica **solo** si el objetivo cumple la condición, leída en la fila de la instantánea / metadatos que ya exporta el código oficial (`radius_measured`, `mass_mode` / `mass_source`, `age_known` = 1 si `st_age` es finito). No se inventa una medición para quien ya la tiene.

| Clave | Qué se mide | Se aplica si | Motivación en el manuscrito o en el código oficial |
| --- | --- | --- | --- |
| `radius` | Radio planetario | `radius_measured` es falso | Palanca que el manuscrito nombra para los no tránsitos del ELT («radii or true masses for the nearby non-transiting planets»). En la ruta `prior`, el radio rocoso de cada draw es una estimación (Otegi et al. 2019, opción por defecto), no un dato. |
| `mass` | Masa verdadera | `mass_source` / `mass_mode` es `msini` o `mr` (no `measured`) | El manuscrito señala la masa de transición y las masas verdaderas cuando solo hay masa mínima. `mr` es masa de relación masa–radio (Otegi), no una masa medida. |
| `age` | Edad de la estrella anfitriona | `age_known == 0` (no hay `st_age` finito en la instantánea) | La fluencia XUV acumulada, que alimenta la costa, usa la edad. Si falta, el código oficial sortea `U(1, 10)` Gyr (comentario en `simulate_planet_v6`: «Unmeasured age U(1,10) Gyr … missing-data assumptions»). Una edad medida sustituye ese prior ancho. No se plantea aquí una medida directa de fluencia XUV distinta de la edad: no está operativa como campo de catálogo en el código. |

Combinaciones (radio y masa a la vez, etc.) **no** se corren. Una medición por experimento, un objetivo por experimento.

La aplicabilidad se *tabula* a partir de la instantánea **después** de este cierre, en la corrida, sin cambiar la regla. No se excluye un objetivo aplicable porque el efecto «parezca pequeño» a priori.

---

## 5. Modelo de la medición y precisión (sin citar un instrumento nuevo)

No se introduce la precisión de un instrumento que el manuscrito no cita. Se usan las **incertidumbres fraccionales de reserva** que el propio código oficial aplica ya a las cantidades medidas del catálogo (`simulate_planet_v6`, muestreo `split_normal`):

| Medición | Incertidumbre 1σ prerregistrada | Origen en el código (no es un número inventado) |
| --- | --- | --- |
| Radio | 10 % del valor verdadero de esa realización, con suelo 0.1 \(R_\oplus\) | Reserva de radio medido: `split_normal(..., 0.10, 0.1, None)` cuando `radius_measured` es verdadero. |
| Masa verdadera | 20 % del valor verdadero, con suelo 0.01 \(M_\oplus\) | Reserva de masa medida / \(M\sin i\): `split_normal(..., 0.20, 0.01, None)`. |
| Edad | 30 % del valor verdadero, recortada al intervalo de edad del código (0.01–13.8 Gyr) | Reserva de edad conocida: `split_normal(..., 0.3, 0.01, 13.8)`. |

**Valor verdadero en la realización \(k\)** (rama rocosa, que es la de las listas que se estudian):

- Radio: `rpR` (radio que entra en la puntuación de la rama rocosa en ese draw).
- Masa: `mpR`.
- Edad: el `age` sorteado en ese draw.

**Resultado simulado** de la medición, para cada desenlace \(s\):

\[
x_{\mathrm{obs}} = x_{\mathrm{true}} + \sigma(x_{\mathrm{true}})\,\varepsilon, \quad \varepsilon\sim\mathcal{N}(0,1),
\]

con \(\sigma\) según la tabla, y \(x_{\mathrm{obs}}\) recortado a los mismos suelos y techos que usa el muestreo oficial (radio \(\ge 0.1\,R_\oplus\), masa \(\ge 0.01\,M_\oplus\), edad en \([0.01, 13.8]\) Gyr).

Tras observar \(x_{\mathrm{obs}}\), se **re-simula solo ese planeta** con la fila de catálogo actualizada, restaurando el estado del generador principal que tenía el planeta en la corrida base (así las puntuaciones de los *demás* planetas en cada índice de draw siguen siendo las de la línea base; medir A no debe re-barajar el azar de B):

- Radio: `radius_measured = True`, `pl_rade = x_obs`, errores simétricos iguales a \(\sigma(x_{\mathrm{obs}})\). Eso puede cambiar la *ruta de evidencia* (`prior` → `radio` o `densidad` si ya hay masa), que es parte honesta del valor de medir un radio, no un reponderado ingenuo.
- Masa: `mass_mode = measured`, `pl_bmasse = x_obs`, errores \(\sigma(x_{\mathrm{obs}})\).
- Edad: `st_age = x_obs`, errores \(\sigma(x_{\mathrm{obs}})\), de modo que deja de usarse `U(1, 10)`.

No se toca ningún otro campo ni ningún otro planeta.

---

## 6. Número de desenlaces, semilla de la medición y métricas

- **Número de desenlaces por par objetivo–medición:** \(N_{\mathrm{obs}} = 200\). Se sortean 200 índices de realización (con reemplazo) de los 10 000 draws base, cada uno como «mundo verdadero», y se simula una medición. 200 se fija ahora para que el diseño quepa en esta máquina (una re-simulación de un planeta es del orden de decenas de milisegundos; \(\sim 20\times 3\times 200\) queda muy por debajo de una hora, más la corrida base de unos minutos). No se bajará \(N_{\mathrm{obs}}\) después. Si aun así el tiempo resulta inviable, se **detiene** esa parte y se informa; no se recorta el diseño.
- **Semilla del sorteo de desenlaces y del ruido de medición:** `43` (distinta de la semilla del modelo, 42). Un solo `Generator` de NumPy iniciado en 43, consumido en un orden fijo: objetivos en el orden de la sección 3 (primero los diez JWST, luego los diez ELT); dentro de cada objetivo, mediciones en el orden `radius`, `mass`, `age` (las que apliquen); dentro de cada medición, los 200 desenlaces.
- **Métricas, para cada desenlace y luego en esperanza sobre los 200:**
  - \(\Delta P(\mathrm{top}\,10) = P(\mathrm{top}\,10\mid x_{\mathrm{obs}}) - P(\mathrm{top}\,10)_{\mathrm{base}}\), con \(P(\mathrm{top}\,10)\) **específica de instalación** (definición de la sección 2).
  - \(\Delta r\): diferencia del **rango mediano por realización** en esa lista (el `rank_med` de `finalize`, pero calculado solo dentro de la instalación). Un Δ negativo es una subida de prioridad, como en `demo_ija`.
  - Se informan también \(E[\Delta P]\), \(E[\lvert\Delta P\rvert]\), \(E[\Delta r]\), \(E[\lvert\Delta r\rvert]`, la desviación estándar muestral de \(\Delta P\) y \(\Delta r\), y la fracción de desenlaces con \(\lvert\Delta P\rvert \ge 0.05\), \(\lvert\Delta r\rvert \ge 2\), o que entran o salen del top 10 (el rango mediano posterior cruza el umbral 10: estaba \(\le 10\) y pasa a \(>10\), o al revés).
- La línea base de cada planeta se toma de la misma matriz de draws capturada, con la definición de rango por instalación, **antes** de cualquier medición. Se comprobará que el top 10 nominal y el orden por `UHI_rank` coinciden con las tablas del manuscrito, y que \(P_{\mathrm{alive}}\) coincide con el CSV oficial (tolerancia numérica: diferencia máxima \(10^{-12}\) en \(P_{\mathrm{alive}}\) y el mismo conjunto y orden del top 10). Si esa comprobación falla, se detiene el VoI y se informa; no se «corrige» la lista.

---

## 7. Regla de decisión, fijada de antemano

Una medición se declara **relevante para la decisión** sobre ese objetivo si se cumple **al menos una** de:

1. \(E[\lvert\Delta P(\mathrm{top}\,10)\rvert] \ge 0.05\), o
2. \(E[\lvert\Delta r\rvert] \ge 2\).

Los umbrales son los del caso demostración IJA para un cambio sustancial (\(\lvert\Delta P(\mathrm{top}\,10)\rvert \ge 0.05\) o \(\lvert\Delta\mathrm{rank}\rvert \ge 2\)), aplicados ahora a la *esperanza* sobre desenlaces de una medición futura. No se moverán después de ver los números. Una medición puede no ser relevante: ese es un resultado válido y se reportará como tal.

Esta regla no autoriza a cambiar las listas publicadas ni a re-puntuar objetivos. El VoI describe qué medición, si se hiciera, movería más la prioridad de un planeta ya nombrado.

---

## 8. Qué se guarda y qué no se hace

- Se guarda la línea base (puntuaciones rocosas por draw de los planetas con \(P_{\mathrm{alive}}>0\), banderas de tránsito, y, para los 20 objetivos, `rpR`, `mpR`, `age`, ruta de evidencia, y el estado del generador principal al entrar en ese planeta).
- Tablas por par objetivo–medición y una figura (por ejemplo, \(E[\lvert\Delta P(\mathrm{top}\,10)\rvert]\) o \(E[\lvert\Delta r\rvert]\) por objetivo y tipo de medición).
- No se corre la rama Hycean como producto, ni VoI a 3σ, ni un factorial de mediciones, ni un análisis de valor de la información *global* (eso ya es el Sobol).
- Comentarios en el código (qué y por qué). Tests de fidelidad *antes* de interpretar resultados: identidad de la línea base con las tablas publicadas; la regla de aplicabilidad sobre una tabla ficticia; un caso de juguete en el que un re-simulado con el mismo estado de RNG reproduce la puntuación base.

