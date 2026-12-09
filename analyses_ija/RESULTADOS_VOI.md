# Resultados: valor de la información (VoI)

Fecha de este informe: 1 de diciembre de 2026, zona America/El_Salvador (CST, UTC−6).

Este documento resume, en lenguaje llano, el análisis de valor de la información prerregistrado en `PRERREGISTRO_VOI.md`. No modifica el código oficial ni las liberaciones congeladas. El prerregistro se selló **antes** de ejecutar el análisis.

## Prerregistro

- Archivo: `PRERREGISTRO_VOI.md`
- Cierre declarado: 1 de diciembre de 2026, 11:47 CST (America/El_Salvador).
- SHA-256 (verificado de nuevo al escribir este informe): `ca92dd6f21b273748808c6b6d0339f164fc2957759b4a114efa29e4ff99096bf`

La regla de decisión, fijada de antemano, declara **relevante para la decisión** un par (objetivo, medición) si

\[
E\bigl[|\Delta P(\mathrm{top}\,10)|\bigr] \ge 0.05
\quad\text{o}\quad
E\bigl[|\Delta r|\bigr] \ge 2,
\]

donde \(\Delta r\) es el cambio en el rango mediano por sorteo (valores negativos de \(\Delta r\) mejoran la prioridad) y la esperanza se toma sobre \(N_\mathrm{obs}=200\) desenlaces de medición, con semilla de ruido 43, distinta de la semilla del modelo (42). Las incertidumbres posteriores a la medición son las mismas fracciones oficiales de `split_normal` (radio 10 % con suelo 0,1 \(R_\oplus\); masa 20 % con suelo 0,01 \(M_\oplus\); edad 30 %, recortada a 0,01–13,8 Gyr). Solo se aplican mediciones pertinentes: radio si `radius_measured` es falso; masa verdadera si `mass_source` está en `{msini, mr}`; edad si `age_known==0`.

## Qué se midió, en qué objetivos

Tras aplicar la regla de aplicabilidad a las banderas oficiales (sin cambiarla):

| Instalación | Radio | Masa verdadera | Edad estelar |
|---|---|---|---|
| JWST (top 10 rocoso a 5σ) | 0 (todos tienen radio medido) | 4 (Kepler-442 b, Kepler-452 b, Kepler-1544 b, Kepler-1649 c) | 2 (TOI-1452 b, Kepler-1649 c) |
| ELT/PCS (top 10 rocoso a 5σ) | 10 (todos) | 9 (todos excepto GJ 1061 d, que ya tiene masa medida) | 6 (GJ 273 b, Wolf 1061 c, Proxima Cen b, GJ 3378 b, GJ 682 b, GJ 433 d) |

Total: **31 pares**. Las listas nominales coinciden, en conjunto y en orden, con el manuscrito. Las \(P(\mathrm{top}\,10)\) y los rangos medianos de referencia son específicos de instalación (no los valores agrupados de `uhi_v6_rocky_main_5s.csv`) y coinciden bit a bit con `tables/v6.1_topN_membership_targets.csv` del clon oficial (máxima diferencia 0 en las 28 filas rocosas a 5σ de esa tabla).

## Tiempos de ejecución (esta caja, no el PC de Effy)

| Paso | Tiempo |
|---|---|
| Captura de la línea base oficial (10 000 sorteos, semilla 42), con estados de RNG y vectores de puntuación | 162,0 s |
| Prueba de restauración del RNG (20 objetivos, fila sin cambiar): máxima \(\lvert\Delta\mathrm{score}\rvert = 0\) | < 1 min (incluida en la preparación) |
| Bucle de VoI (31 pares × 200 desenlaces) | 494,0 s (~8,2 min) |

Hubo un primer intento del bucle que se detuvo a los ~4 min, **antes de escribir resultados**, porque el ranqueador ordenaba también miles de planetas con puntuación idénticamente nula. Se reinició el mismo diseño (semilla 43, \(N_\mathrm{obs}=200\), misma regla) con un ranqueador equivalente que omite esas filas nulas, salvo el objetivo. No se reutilizó ninguna cifra del intento interrumpido. Véase la sección de desviaciones.

## Resultados clave (sin rescoring a posteriori)

De los 31 pares, **18 son relevantes para la decisión**. Los 18 pertenecen a la lista ELT/PCS: los 10 radios y 8 de las 9 masas. **Ninguno** de los 6 pares JWST (masa o edad) lo es, ni ninguno de los 6 pares de edad en ELT.

- JWST, masa (4 pares): \(E[|\Delta P|]\) entre 0,017 y 0,027; \(E[|\Delta r|]\) entre 0,10 y 0,48. Todos por debajo de ambos umbrales.
- JWST, edad (2 pares): \(E[|\Delta P|]\) = 0,024 (TOI-1452 b) y 0,015 (Kepler-1649 c); \(E[|\Delta r|]\) ≤ 0,33.
- ELT, radio (10/10 relevantes): \(E[|\Delta P|]\) entre 0,087 (Gl 725 B c) y 0,192 (Wolf 1061 c). El mayor desplazamiento de rango esperado es GJ 273 b, con \(E[|\Delta r|]=4,94\) y una fracción 0,510 de desenlaces en los que el planeta entra o sale del top 10.
- ELT, masa (8/9 relevantes): el único par no relevante es la masa de Proxima Cen b (\(E[|\Delta P|]=0,034\), \(E[|\Delta r|]=1,00\)). El mayor \(E[|\Delta P|]\) del estudio es la masa de GJ 682 b (0,216). La masa de Wolf 1061 c tiene \(E[|\Delta r|]=4,76\) y fracción de entrada/salida 0,605.
- ELT, edad (0/6 relevantes): \(E[|\Delta P|]\) entre 0,002 y 0,014; el mayor \(E[|\Delta r|]\) es 1,16 (GJ 273 b), aún por debajo de 2.

El signo de \(E[\Delta r]\) no es uniforme: una medición de radio o masa puede empeorar o mejorar la prioridad esperada. La regla usa el valor absoluto, que es lo que se prerregistró. En varios radios líderes de ELT, \(E[\Delta r]\) es positivo (el rango mediano tiende a empeorar) porque una fracción no despreciable de desenlaces saca al planeta del top 10; eso no anula el valor de la información, solo indica que el resultado no está asegurado en un solo sentido.

La tabla completa está en `tablas/voi_por_objetivo.csv`. La figura `figuras/fig_voi.png` (y `.pdf`) muestra \(E[|\Delta P(\mathrm{top}\,10)|]\) por objetivo y tipo de medición; la línea discontinua es el umbral 0,05; los círculos con anillo negro son los pares relevantes (también pueden serlo solo por \(E[|\Delta r|]\); en esta corrida, todos los pares relevantes cruzan además el umbral de \(P\)).

### Tabla compacta (valores de la corrida sellada)

Los números se copian de `tablas/voi_por_objetivo.csv` (sin re-puntuar). \(P_0\) y \(r_0\) son la línea base de la instalación.

**JWST**

| Objetivo | Medición | \(P_0\) | \(r_0\) | \(E[\Delta P]\) | \(E[|\Delta P|]\) | \(E[\Delta r]\) | \(E[|\Delta r|]\) | Relevante |
|---|---|---:|---:|---:|---:|---:|---:|---|
| Kepler-442 b | masa | 0,5143 | 10 | −0,0180 | 0,0200 | 0,48 | 0,48 | no |
| TOI-1452 b | edad | 0,3834 | 14 | −0,0100 | 0,0237 | −0,27 | 0,33 | no |
| Kepler-452 b | masa | 0,3075 | 15 | −0,0218 | 0,0268 | 0,35 | 0,35 | no |
| Kepler-1544 b | masa | 0,2936 | 16 | −0,0141 | 0,0197 | 0,10 | 0,10 | no |
| Kepler-1649 c | masa | 0,3870 | 13 | 0,0019 | 0,0166 | −0,28 | 0,33 | no |
| Kepler-1649 c | edad | 0,3870 | 13 | −0,0112 | 0,0152 | −0,08 | 0,16 | no |

**ELT/PCS**

| Objetivo | Medición | \(P_0\) | \(r_0\) | \(E[\Delta P]\) | \(E[|\Delta P|]\) | \(E[\Delta r]\) | \(E[|\Delta r|]\) | Relevante |
|---|---|---:|---:|---:|---:|---:|---:|---|
| GJ 273 b | radio | 0,5483 | 6 | −0,0930 | 0,1868 | 3,47 | 4,94 | sí |
| GJ 273 b | masa | 0,5483 | 6 | 0,0098 | 0,1656 | 1,44 | 3,46 | sí |
| GJ 273 b | edad | 0,5483 | 6 | −0,0047 | 0,0047 | 0,36 | 1,16 | no |
| Wolf 1061 c | radio | 0,4805 | 11 | −0,0926 | 0,1925 | 0,10 | 4,32 | sí |
| Wolf 1061 c | masa | 0,4805 | 11 | 0,0240 | 0,1831 | −2,39 | 4,76 | sí |
| Wolf 1061 c | edad | 0,4805 | 11 | −0,0054 | 0,0054 | 0,27 | 0,27 | no |
| GJ 1061 d | radio | 0,5412 | 8 | −0,1296 | 0,1353 | 3,66 | 3,68 | sí |
| Proxima Cen b | radio | 0,5432 | 8 | −0,1152 | 0,1164 | 3,38 | 3,53 | sí |
| Proxima Cen b | masa | 0,5432 | 8 | 0,0055 | 0,0340 | −0,13 | 1,00 | no |
| Proxima Cen b | edad | 0,5432 | 8 | −0,0011 | 0,0037 | 0,05 | 0,05 | no |
| GJ 3378 b | radio | 0,4277 | 12 | −0,0921 | 0,1296 | 0,99 | 1,81 | sí |
| GJ 3378 b | masa | 0,4277 | 12 | −0,0062 | 0,0979 | −0,37 | 1,73 | sí |
| GJ 3378 b | edad | 0,4277 | 12 | −0,0137 | 0,0137 | 0,19 | 0,19 | no |
| Ross 128 b | radio | 0,5339 | 9 | −0,0990 | 0,1752 | 2,14 | 3,29 | sí |
| Ross 128 b | masa | 0,5339 | 9 | 0,0104 | 0,0898 | 0,41 | 1,42 | sí |
| GJ 251 b | radio | 0,3394 | 14 | −0,0516 | 0,1448 | −0,32 | 1,71 | sí |
| GJ 251 b | masa | 0,3394 | 14 | 0,0210 | 0,1498 | −1,50 | 2,41 | sí |
| GJ 682 b | radio | 0,2800 | 15 | −0,0844 | 0,1761 | −0,49 | 1,57 | sí |
| GJ 682 b | masa | 0,2800 | 15 | 0,0085 | 0,2158 | −2,09 | 2,87 | sí |
| GJ 682 b | edad | 0,2800 | 15 | −0,0031 | 0,0031 | 0,00 | 0,00 | no |
| GJ 433 d | radio | 0,1879 | 15 | 0,0221 | 0,1293 | −0,15 | 1,05 | sí |
| GJ 433 d | masa | 0,1879 | 15 | 0,0117 | 0,1082 | 0,04 | 0,81 | sí |
| GJ 433 d | edad | 0,1879 | 15 | 0,0013 | 0,0023 | 0,00 | 0,00 | no |
| Gl 725 B c | radio | 0,1889 | 15 | −0,0581 | 0,0866 | 0,68 | 0,69 | sí |
| Gl 725 B c | masa | 0,1889 | 15 | 0,0117 | 0,0729 | 0,24 | 0,38 | sí |

## Lectura en palabras

En la lista JWST, donde los radios ya están medidos, una masa verdadera al 20 % o una edad al 30 % **no mueve** de forma relevante (según la regla fijada) la probabilidad de estar en el top 10 ni el rango mediano. En la lista ELT/PCS, donde ningún objetivo del top 10 tiene radio medido en el sentido oficial del código, **medir el radio es informativo para los diez**, y medir la masa verdadera lo es para ocho de nueve. Una edad estelar en el intervalo oficial \(U(1,10)\) Gyr, sustituida por una medición al 30 %, no cruza los umbrales en ninguno de los seis casos aplicables. El resultado no recomienda “medir todo”: recomienda priorizar radios (y, en menor grado, masas) en la lista no tránsitos, no edades, y no esperar un reordenamiento relevante de la lista JWST a partir de esas dos mediciones con las precisiones oficiales aquí usadas.

## Desviaciones respecto del prerregistro

1. **Reinicio por velocidad del ranqueador.** El primer arranque del bucle se interrumpió porque `ranks_from_matrix` ordenaba la matriz completa de la instalación, incluidos miles de planetas con puntuación cero en todos los sorteos (la captura había guardado el vector incluso cuando \(P_\mathrm{alive}=0\)). Tras optimizar el ranqueador para ordenar solo las filas que alguna vez son positivas más el objetivo —la definición de rango no cambia: un planeta siempre nulo no puede ocupar el top 10—, se relanzó el mismo diseño. No hubo rescoring a posteriori ni cambio de semilla, de \(N_\mathrm{obs}\) ni de umbrales. Las pruebas unitarias de `tests/test_voi_rules.py` (9/9) se volvieron a pasar después del cambio.
2. **Precisión de los instrumentos.** El prerregistro ya fijó que no se inventarían precisiones de instrumentos; se usan las fracciones oficiales de `split_normal`. Eso se cumplió.
3. No se alteró el clon v6.1.1 ni ninguna liberación congelada. No se ejecutaron `refcheck`, `genbib.py` ni `mkverif.py`.

## Rutas

- Prerregistro y sello: `PRERREGISTRO_VOI.md`, `PRERREGISTRO_VOI.sha256`
- Tabla: `tablas/voi_por_objetivo.csv`
- Línea base por instalación: `tablas/baseline_facility_ranks.csv`
- Figura: `figuras/fig_voi.png`, `figuras/fig_voi.pdf`
- Resumen de la corrida: `runs/voi_summary.json`, `runs/voi_run.log`
- Captura: `runs/capture_baseline.log`, `runs/baseline_validation.json`, `runs/rng_restore_test.txt`
- Borrador en inglés para el manuscrito: `drafts/manuscript_paragraphs_en.md` (el árbol `ija_v1` no se ha editado)
