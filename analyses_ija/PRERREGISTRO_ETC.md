# Prerregistro: comparación del modelo de observabilidad JWST de UHI con una calculadora de tiempo de exposición — UHI v6.1, IJA

**Cerrado:** 1 de diciembre de 2026, 11:47 (America/El_Salvador, CST).  
**Propósito:** una comparación, anunciada *antes* de correr el código, entre el término de observabilidad de UHI para tránsitos JWST y una calculadora de tiempo de exposición real. El manuscrito lo pide de forma explícita: «These observability models are deliberately simple and are no substitute for an exposure-time calculation» (Limitaciones). No se inventan umbrales, modos ni citas.

Este archivo se escribe **antes** de instalar PandExo, Pandeia u otra calculadora, y antes de calcular cualquier SNR o correlación. No se modifica después de calcular su SHA-256. El informe irá en `RESULTADOS_ETC.md` y citará esa huella.

**Restricciones que se respetan:** se trabaja solo en `/workspace/proyectos/uhi/debilidades_ija/`; no se tocan versiones congeladas ni el clon de solo lectura de v6.1.1; no se ejecutan `refcheck`, `genbib.py` ni `mkverif.py`; no se usa el PC de Effy; no se edita `ija_v1`; no se sube ni se hace push de nada; si la herramienta no se puede instalar en esta máquina o el tiempo de corrida es inviable, **se detiene esta parte y se informa**; no se recorta la lista de objetivos, no se cambia el modo ni el umbral de acuerdo, y no se sustituye la calculadora por un «ETC» casero.

---

## 1. Pregunta, fijada de antemano

Para los diez planetas del top 10 rocoso JWST a 5σ del manuscrito, ¿está de acuerdo el SNR de transmisión que produce el modelo de observabilidad de UHI v6.1 con el SNR de una característica de transmisión de la misma altura, calculado con una calculadora de tiempo de exposición de JWST, bajo un modo, un número de tránsitos y una regla de acuerdo fijados aquí?

«De acuerdo» se define solo por la regla de la sección 6. Si UHI y la calculadora discrepan, ese desacuerdo se reporta tal cual; no se reajusta el suelo de 20 ppm ni ningún otro parámetro de UHI para mejorar la correlación.

---

## 2. Elección de la calculadora (justificación, en este orden)

1. **PandExo** (envoltorio comunitario de tránsitos y eclipses sobre el motor oficial Pandeia del STScI). Es la herramienta pensada para exactamente este tipo de comparación (espectroscopía de tránsito JWST) y evite reinventar la curva de ruido. Se intentará primero.
2. Si PandExo no se puede instalar o no se pueden obtener sus datos de referencia en esta máquina (sin usar el PC de Effy): el motor **Pandeia** oficial (JWST ETC), con la misma configuración de instrumento de la sección 4, programada a mano sobre su API.
3. Si tampoco Pandeia se puede instalar o sus datos no caben o no se pueden descargar aquí: **se para** y se escribe en `RESULTADOS_ETC.md` qué se intentó y qué falló. No se usará otra calculadora no prerregistrada, ni un modelo analítico propio hecho pasar por ETC, ni se recortará el conjunto de planetas para «que quepa».

La versión exacta del paquete y de los datos de referencia se anotará al instalar. Esta máquina tiene del orden de 100 GB libres y varios GB de RAM disponibles en el momento de cerrar este archivo; si la descarga o la memoria resultan insuficientes, aplica la regla 3.

---

## 3. Objetivos

Los diez planetas de la tabla JWST rocosa a 5σ del manuscrito, en ese orden:

TRAPPIST-1 e, Kepler-442 b, TRAPPIST-1 f, TRAPPIST-1 d, TOI-1452 b, Gliese 12 b, Kepler-452 b, Kepler-1544 b, Kepler-1649 c, TRAPPIST-1 g.

Se usan **valores puntuales de la instantánea** `pscomppars_2026-11-18.csv` (MD5 `f2f70b24e67a9054940267e8081c81e8`): radio, masa, periodo, radio y temperatura estelares, magnitud J/K, distancia. No se promedia el ETC sobre los 10 000 draws (sería un diseño distinto e, si el ETC es lento, inviable). Si a un planeta le falta un dato imprescindible para el ETC (por ejemplo la magnitud en la banda que pide el modo), se detiene y se informa; no se imputa una magnitud de otra banda sin haberlo dicho aquí. La instantánea, inspeccionada solo para *diseñar* esta regla, trae `sy_jmag` y `sy_kmag` para los diez; NIRISS/SOSS se alimenta en la práctica con la magnitud en una banda próxima (J), que esos diez tienen.

---

## 4. Modo de instrumento, número de tránsitos y cantidad comparada

### 4.1 Modo

**NIRISS, submodo SOSS, tránsito en transmisión, orden 1.**

Justificación, tomada del propio manuscrito y del código oficial, no de una moda posterior: el suelo sistemático de UHI es «20 ppm per spectral channel, the value adopted by Greene et al. (2016) for NIRISS», y el comentario en `V3["floor_ppm"]` dice explícitamente «Greene et al. 2016: 20 ppm NIRISS SOSS». Comparar contra otro instrumento (por ejemplo NIRSpec PRISM) sería lícito como análisis extra, pero **no se hace aquí**: el suelo de UHI está anclado a NIRISS/SOSS, y mezclar instrumentos confundiría un desacuerdo del *modelo* con un cambio de hardware. No se añade un segundo modo después de ver los números.

El resto de ajustes del ETC que haya que fijar para que la herramienta corra (saturación, estrategia de lectura, subarray, tiempo de rampa) se tomarán de los **valores por defecto de PandExo/Pandeia para NIRISS SOSS en tránsito**, anotados en el informe, no optimizados por planeta. Si un valor por defecto hace fallar un objetivo (p. ej. saturación), se registra el fallo de ese objetivo y se sigue con los demás; no se retoca el modo para «salvar» la correlación. Si fallan tantos que no queda un coeficiente de Spearman bien definido para los diez, se informa y no se improvisa un subconjunto elegido a posteriori: se reportará el Spearman solo si los diez tienen SNR, y si no, se listarán los que fallaron y se parará la regla de acuerdo (no se declara acuerdo ni desacuerdo con un subconjunto post hoc).

### 4.2 Número de tránsitos

El modelo UHI usa \(n_{\mathrm{tr}} = \min(365.25/P, n_{\mathrm{tr,cap}})\) con \(n_{\mathrm{tr,cap}} = 10\) (código: `V3["ntr_cap"]=10.0`; «maximum number of transits for S_obs»). El ETC normalmente pide un entero. Se fija, **igual para UHI y para el ETC** en esta comparación:

\[
n_{\mathrm{tr}} = \max\bigl(1,\,\min(10,\, \mathrm{round}(365.25/P_{\mathrm{orb}}))\bigr),
\]

con \(P_{\mathrm{orb}}\) el periodo de la instantánea, en días. Así los planetas de periodo corto (p. ej. TRAPPIST-1) quedan en el tope de 10 tránsitos del código, y los de periodo largo (p. ej. Kepler-452 b, cuya razón \(365.25/P\) es menor que 1) reciben **un** tránsito, el mínimo entero factible. Se anotará \(n_{\mathrm{tr}}\) de cada planeta en la tabla.

### 4.3 Cantidad comparada

No se compara la probabilidad de detección \(S_{\mathrm{obs}}\) (se satura cerca de 1 y comprime el rango). Se compara el **SNR de una característica de transmisión de dos alturas de escala**, que es lo que el modelo de UHI construye (`n_H = 2`, supuesto explícito en `V3` y en el manuscrito).

**Lado UHI (un número por planeta, determinista):** se evalúa la fórmula oficial de `obs_v6` para el SNR de transmisión (`snr_tr`) en los valores puntuales de la instantánea, con:

- \(n_{\mathrm{tr}}\) de la sección 4.2 (no el real no entero \(\min(365.25/P, 10)\), para igualar al ETC);
- \(z_1=z_2=z_3=0\) (sin el error log-normal de modelo);
- factor de nubes \(c_l = 1\) (sin atenuación extra; `u_cl` no interviene);
- \(\mu = 28\) y \(\mu = 44\,m_{\mathrm{H}}\), y se toma la **media aritmética** de los dos `snr_tr`, porque el código de la rama rocosa sortea ambas con igual probabilidad («equal 28/44 mixture»).
- Masa: la de la instantánea (`pl_bmasse`) si existe; si faltara, se detiene (los diez del top 10 JWST tienen masa o una masa de relación en el CSV oficial; se usará `pl_bmasse` de la instantánea).
- Radio, \(R_\star\), \(T_{\mathrm{eff}}\), periodo, \(J\) y \(K\): instantánea. La duración del tránsito en UHI sigue la fórmula ya presente en `obs_v6` (`t14_h` a partir del periodo y \(R_\star/a\)).
- El suelo de 20 ppm promediado en 10 canales **sí entra** en el `snr_tr` de UHI: es parte del modelo publicado, no se apaga para esta prueba.

**Lado ETC (un número por planeta):** con el mismo \(n_{\mathrm{tr}}\), el mismo sistema y NIRISS SOSS orden 1, se obtiene la incertidumbre de profundidad de tránsito en función de la longitud de onda. Sobre el intervalo científico del orden 1 de SOSS (el que documente la herramienta instalada; se anotará), se parten **10 cajas** de igual ancho en \(\log\lambda\) (el `n_bins = 10` de UHI). En cada caja \(i\) el SNR de una característica de **dos alturas de escala** es

\[
\mathrm{SNR}_i = \frac{A}{\sigma_i}, \qquad A = 2\,H\cdot 2 R_p / R_\star^{2} = n_H \cdot 2 H R_p / R_\star^{2}
\]

con \(n_H=2\), \(H = k_B T_{\mathrm{eq}} / (\mu m_H g)\), \(g = GM_p/R_p^2\), \(T_{\mathrm{eq}}\) de la instantánea si existe (`pl_eqt`); si faltara, la \(T_{\mathrm{eq,0}}\) de `obs_v6` (\(T_{\mathrm{eff}}\sqrt{R_\star/(a)}\,0.25^{1/4}\)). \(\sigma_i\) es la incertidumbre de profundidad en esa caja, **solo con el ruido del ETC** (no se suma encima el suelo de 20 ppm de UHI: mezclarlo haría parecer un acuerdo que en parte habríamos impuesto). \(\mu\) se trata igual que en UHI: se calcula el SNR combinado con \(\mu=28\) y con \(\mu=44\) y se promedia.

SNR combinado de las 10 cajas, prerregistrado como la raiz de la suma de cuadrados, como si las cajas fueran independientes (el mismo espíritu que el promedio del suelo en UHI sobre `n_bins` independientes):

\[
\mathrm{SNR}_{\mathrm{ETC}} = \sqrt{\sum_{i=1}^{10} \mathrm{SNR}_i^{2}}.
\]

(Diagnóstico, no entra en la regla de acuerdo: también se anotará el SNR de luz blanca que devuelva la herramienta, si lo tiene, para que un lector vea la escala cruda.)

Las constantes físicas (\(k_B\), \(G\), \(m_H\), radios en SI) se tomarán de las mismas que usa el código oficial de UHI, para no introducir una conversión distinta.

---

## 5. Código UHI de referencia

Mismo clon de solo lectura v6.1.1 que el VoI. Se llama a la fórmula de `obs_v6` (o a una reimplementación de prueba que se verifica, con un test, contra `obs_v6` en un vector de ejemplo). No se modifica el clon. No se corre de nuevo el Monte Carlo completo para esta comparación: el SNR de UHI es el evaluado en el punto de la instantánea, como está dicho arriba.

---

## 6. Criterio de acuerdo, fijado de antemano

Sea \(\rho\) el coeficiente de Spearman (rango) entre los diez \(\mathrm{SNR}_{\mathrm{UHI}}\) y los diez \(\mathrm{SNR}_{\mathrm{ETC}}\), en el orden de la sección 3.

- Se declara **acuerdo** si y solo si \(\rho \ge 0.70\) **y** los diez planetas tienen ambos SNR finitos.
- Se declara **desacuerdo** si los diez SNR existen y \(\rho < 0.70\).
- Si falta algún SNR, **no se aplica** esta etiqueta (véase la sección 4.1); se describe qué falló.

El umbral 0.70 se fija ahora: indica una asociación monótona clara, no una identidad de escala. Aunque haya acuerdo por rangos, pueden diferir los valores absolutos; se reportarán ambos vectores, la pendiente descriptiva (mediana de \(\mathrm{SNR}_{\mathrm{UHI}}/\mathrm{SNR}_{\mathrm{ETC}}\)) y si las decisiones «SNR \(\ge 5\)» coinciden planeta a planeta (diagnóstico, no parte de la regla). No se cambiará 0.70 después de ver \(\rho\).

---

## 7. Figura, tabla y lo que no se hace

- Una tabla con, por planeta: parámetros de la instantánea usados, \(n_{\mathrm{tr}}\), \(\mathrm{SNR}_{\mathrm{UHI}}\), \(\mathrm{SNR}_{\mathrm{ETC}}\), cociente, y si ambos superan o no 5.
- Una figura: \(\mathrm{SNR}_{\mathrm{ETC}}\) frente a \(\mathrm{SNR}_{\mathrm{UHI}}\), con la identidad y el nombre de cada planeta.
- No se compara emisión ni el modelo ELT/PCS (no hay un ETC prerregistrado para PCS). No se varía el suelo de UHI. No se añade NIRSpec a posteriori. No se usa esta comparación para re-puntuar las listas.

