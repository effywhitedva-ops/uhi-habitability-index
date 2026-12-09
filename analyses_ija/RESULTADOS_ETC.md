# Resultados: comparación del modelo de observabilidad JWST con PandExo

Fecha de este informe: 1 de diciembre de 2026, zona America/El_Salvador (CST, UTC−6).

Este documento resume, en lenguaje llano, la comparación prerregistrada en `PRERREGISTRO_ETC.md`. No modifica el código oficial, las liberaciones congeladas ni el manuscrito en `ija_v1`. El prerregistro se selló **antes** de instalar PandExo o Pandeia y antes de calcular cualquier SNR o correlación.

## Prerregistro y elección de la calculadora

- Archivo: `PRERREGISTRO_ETC.md`
- Cierre declarado: 1 de diciembre de 2026, 11:47 CST (America/El_Salvador).
- SHA-256 (verificado de nuevo al escribir este informe): `c660ff805050b47a227d395729ef4d6c23fb16b8a3e7ee244e18090162110367`

Se intentó **PandExo** en primer lugar, como estaba escrito: es el envoltorio comunitario de tránsitos sobre el motor oficial Pandeia del STScI. Se instaló y se pudo ejecutar en esta caja, así que **no se pasó a la API desnuda de Pandeia** ni se detuvo la parte. No se construyó un ETC casero.

Versiones, comprobadas con `pandeia.engine.pandeia_version()` y con los metadatos de los paquetes:

| Pieza | Versión / ruta |
|---|---|
| `pandexo.engine` | 2026.7.2 (venv propio `.venv_pandexo`, no el de UHI) |
| `pandeia.engine` | 2026.7 |
| Datos de instrumento (`pandeia_refdata`) | 2026.7, `etc_data/pandeia_data-2026.7-jwst` |
| PSFs (`PSF_DIR`) | 2026.7 (el tarball oficial `pandeia_psfs-2026.7-jwst` se descomprime en un directorio aún llamado `pandeia_psfs-2026.7rc1-jwst`; el archivo `VERSION_PSF` dice 2026.7, y el motor lo confirma) |
| Synphot (`PYSYN_CDBS`) | Atlas «everything» v16 + Phoenix v3 (Synphot 5) + Vega CALSPEC `alpha_lyr_stis_011.fits`, fusionados en `etc_data/synphot/grp/redcat/trds` |

El modo, fijado de antemano y justificado por el suelo de 20 ppm de UHI (Greene et al. 2016, comentario «20 ppm NIRISS SOSS» en `V3["floor_ppm"]`), es **NIRISS SOSS, transmisión, orden 1**. No se añadió NIRSpec PRISM después de ver los números.

Ajustes del ETC, iguales para los diez planetas, tomados de la plantilla y del test de NIRISS que trae el propio paquete (la plantilla deja `sat_level` nulo y no puede correr): `sat_level=100` %, `sat_unit=%`, `R=None` (píxeles nativos; el binado a 10 cajas lo hacemos nosotros), `baseline=1` con `baseline_unit=frac` (tiempo igual dentro y fuera de tránsito, valor de `exo_input.json`), `noise_floor=0` (no se suma el suelo de 20 ppm de UHI al lado ETC), espectro planetario constante, estrella Phoenix normalizada a la magnitud J de la instantánea (`ref_wave=1.25`). El diccionario de instrumento es el default `NIRISS SOSS` (`clear`, `soss`, `gr700xd`, `substrip96`, `nisrapid`, `ngroup="optimize"`). Ese «optimize» es el valor por defecto del paquete, no un retoque por planeta: el motor eligió 30 grupos en nueve objetivos y 5 en Gliese 12 b (la estrella más brillante de la lista, \(J=8{,}619\)). Se anota; no se rehízo la corrida para igualar los grupos.

La instantánea no trae `st_logg`. El modelo Phoenix lo necesita, así que se calculó \(\log g\) (cgs) a partir de `st_mass` y `st_rad` de la misma instantánea, con las constantes oficiales \(G\), \(M_\odot\) y \(R_\odot\). No es una magnitud imputada de otra banda ni un valor inventado.

Banda científica del orden 1, según `get_thruput('NIRISS SOSS', niriss=1)` de la herramienta instalada: **0,83–2,81 μm**. En esa banda hay 2040 canales nativos con incertidumbre finita en los diez planetas, 0 canales saturados, y las 10 cajas logarítmicas tienen datos (111, 125, 142, 160, 180, 205, 230, 261, 294 y 332 canales).

## Objetivos, cantidad y regla

Los diez del top 10 rocoso JWST a 5σ del manuscrito, en ese orden, con valores puntuales de `pscomppars_2026-11-18.csv` (MD5 `f2f70b24e67a9054940267e8081c81e8`). Número de tránsitos, igual en UHI y en el ETC:

\[
n_{\mathrm{tr}}=\max\bigl(1,\min(10,\mathrm{round}(365.25/P_{\mathrm{orb}}))\bigr).
\]

Se compara el SNR de una característica de **dos alturas de escala** (\(n_H=2\)), media aritmética de \(\mu=28\) y \(\mu=44\). En UHI entra el suelo de 20 ppm (es parte del modelo publicado). En el ETC, \(\sigma_i\) es solo el ruido de PandExo, combinado en 10 cajas de igual ancho en \(\log\lambda\) por media ponderada por inversa de la varianza, y

\[
\mathrm{SNR}_{\mathrm{ETC}}=\sqrt{\sum_{i=1}^{10}\mathrm{SNR}_i^2}.
\]

Regla, fijada de antemano: **acuerdo** si y solo si los diez SNR son finitos y el Spearman \(\rho\ge 0.70\); **desacuerdo** si los diez existen y \(\rho<0.70\); sin etiqueta si falta alguno. El umbral no se cambió después de ver \(\rho\). La identidad de escala y la coincidencia de la decisión «SNR \(\ge 5\)» son diagnósticos, no parte de la regla.

## Tiempos de ejecución (esta caja)

| Paso | Tiempo |
|---|---|
| SNR de UHI en el punto de la instantánea (ya calculado antes de esta corrida ETC) | segundos (determinista, sin Monte Carlo) |
| Rango de longitudes de onda del orden 1 | 0,089 s |
| Diez cálculos PandExo NIRISS SOSS | **141,1 s** (~2,4 min; ~14 s por planeta) |

No hubo que recortar la lista ni detener la parte por instalación o por tiempo.

## Resultados clave (honestos)

Los diez \(\mathrm{SNR}_{\mathrm{ETC}}\) son finitos. El coeficiente de Spearman entre \(\mathrm{SNR}_{\mathrm{UHI}}\) y \(\mathrm{SNR}_{\mathrm{ETC}}\) es

\[
\rho = 0{,}8788 \ge 0{,}70.
\]

Por la regla prerregistrada se declara **acuerdo**. Eso es una asociación monótona de rangos, **no** una identidad de escala, y el prerregistro ya lo advertía.

- La mediana de \(\mathrm{SNR}_{\mathrm{UHI}}/\mathrm{SNR}_{\mathrm{ETC}}\) es **0,641**: UHI, en el punto de la instantánea, da en general un SNR más bajo que PandExo.
- El caso más discrepante en escala es **Gliese 12 b** (la estrella más brillante, \(J=8{,}619\)): \(\mathrm{SNR}_{\mathrm{UHI}}=0{,}774\) frente a \(\mathrm{SNR}_{\mathrm{ETC}}=5{,}741\) (cociente 0,135). En UHI queda séptimo; en el ETC, tercero, por encima de TRAPPIST-1 f y g. El suelo de 20 ppm de UHI, que no se añade al ETC, comprime a los objetivos cercanos y brillantes.
- TOI-1452 b también queda claramente por debajo de la identidad (0,842 frente a 2,863; cociente 0,294).
- Los cuatro TRAPPIST-1 conservan el orden interno (d, e, f, g) en ambos lados, con cocientes entre 0,56 y 0,66.
- Los Kepler lejanos coinciden en ser débiles en ambos modelos (SNR \(\lesssim 0{,}2\), salvo Kepler-1649 c, ~0,67–0,81). En Kepler-1649 c y Kepler-442 b el cociente es un poco mayor que 1 (UHI algo por encima del ETC).
- Diagnóstico «SNR \(\ge 5\)», **no** parte de la regla: solo coincide en **5 de 10** planetas. Ningún objetivo alcanza 5 en el SNR de UHI en este punto (el máximo es TRAPPIST-1 d, 4,962). El ETC sí supera 5 en los cuatro TRAPPIST-1 y en Gliese 12 b. Los cinco restantes quedan por debajo de 5 en ambos.
- El SNR de «luz blanca» anotado como diagnóstico coincide, hasta los dígitos guardados, con \(\mathrm{SNR}_{\mathrm{ETC}}\). No es un segundo número independiente: con la combinación por inversa de la varianza, \(A/\sigma_{\mathrm{blanco}} = \sqrt{\sum_i (A/\sigma_i)^2}\).

La tabla está en `tablas/etc_comparacion.csv`. La figura `figuras/fig_etc.png` (y `.pdf`) muestra \(\mathrm{SNR}_{\mathrm{ETC}}\) frente a \(\mathrm{SNR}_{\mathrm{UHI}}\), con la identidad y el umbral 5 de diagnóstico.

### Tabla (valores de la corrida sellada)

| Objetivo | \(n_{\mathrm{tr}}\) | \(J\) | \(\mathrm{SNR}_{\mathrm{UHI}}\) | \(\mathrm{SNR}_{\mathrm{ETC}}\) | Cociente | UHI \(\ge 5\) | ETC \(\ge 5\) |
|---|---:|---:|---:|---:|---:|---|---|
| TRAPPIST-1 e | 10 | 11,354 | 3,885 | 6,259 | 0,621 | no | sí |
| Kepler-442 b | 3 | 13,233 | 0,129 | 0,118 | 1,098 | no | no |
| TRAPPIST-1 f | 10 | 11,354 | 3,322 | 5,715 | 0,581 | no | sí |
| TRAPPIST-1 d | 10 | 11,354 | 4,962 | 7,502 | 0,662 | no | sí |
| TOI-1452 b | 10 | 10,604 | 0,842 | 2,863 | 0,294 | no | no |
| Gliese 12 b | 10 | 8,619 | 0,774 | 5,741 | 0,135 | no | sí |
| Kepler-452 b | 1 | 12,263 | 0,054 | 0,072 | 0,754 | no | no |
| Kepler-1544 b | 2 | 12,480 | 0,137 | 0,175 | 0,779 | no | no |
| Kepler-1649 c | 10 | 13,379 | 0,809 | 0,666 | 1,216 | no | no |
| TRAPPIST-1 g | 10 | 11,354 | 2,996 | 5,374 | 0,557 | no | sí |

## Lectura en palabras

La regla prerregistrada de rangos se cumple: UHI y PandExo ordenan de forma parecida quién es más observable y quién lo es menos. Al mismo tiempo, **los valores absolutos no coinciden**, y una decisión del tipo «¿llega esta característica a 5σ en este número de tránsitos?» **no** coincidiría en la mitad de la lista. El desacuerdo de escala es el que el manuscrito ya anticipaba al decir que los modelos de observabilidad son deliberadamente simples y no sustituyen a una calculadora de tiempo de exposición: el suelo de 20 ppm y la curva de ruido analítica de UHI son más pesimistas, sobre todo en estrellas cercanas y brillantes como Gliese 12. El acuerdo por rangos no autoriza a tratar el SNR de UHI como un SNR de ETC, ni a re-puntuar las listas.

## Desviaciones respecto del prerregistro

1. **Modo NIRISS SOSS en lugar del ejemplo NIRSpec PRISM** que mencionaba el encargo. Quedó justificado y fijado *en el prerregistro*, antes de instalar o calcular, por el anclaje del suelo de UHI a Greene et al. (2016) / NIRISS SOSS. No es un cambio posterior a ver números.
2. **\(\log g\) a partir de masa y radio** de la instantánea, porque el CSV no trae `st_logg` y Phoenix lo exige. Conversión con constantes oficiales, documentada aquí; no se imputó una magnitud de otra banda.
3. **`sat_level=100 %`** tomado del test de NIRISS incluido en PandExo, porque la plantilla vacía deja el campo nulo. Mismo valor para los diez.
4. El tarball oficial de PSFs 2026.7 se descomprime con un nombre de carpeta `…2026.7rc1…`; la versión que reporta el motor es 2026.7.
5. Pandeia 2026.7 emite avisos de API (`crs` sustituido por `cosmic_rays_on`, etc.) porque PandExo 2026.7.2 aún envía las claves antiguas. Los cálculos terminaron bien; no se retocó el modo.
6. El SNR de luz blanca diagnóstico no es un campo que devuelva la herramienta: se deriva de las mismas \(\sigma\) nativas y, con el binado elegido, coincide con \(\mathrm{SNR}_{\mathrm{ETC}}\).
7. No se alteró el clon v6.1.1 ni `ija_v1`. No se ejecutaron `refcheck`, `genbib.py` ni `mkverif.py`. No se subió ni se hizo push de nada.

## Rutas

- Prerregistro y sello: `PRERREGISTRO_ETC.md`, `PRERREGISTRO_ETC.sha256`
- Tabla de comparación: `tablas/etc_comparacion.csv`
- SNR de UHI (punto de la instantánea): `tablas/etc_uhi_snr.csv`
- Salida cruda de PandExo (por planeta): `tablas/etc_pandexo_crudo.csv`, espectros nativos en `runs/etc_native/`
- Figura: `figuras/fig_etc.png`, `figuras/fig_etc.pdf`
- Resumen de la corrida: `runs/etc_summary.json`, `runs/etc_compare.log`
- Borrador en inglés: `drafts/manuscript_paragraphs_en.md` (el árbol `ija_v1` no se ha editado)
