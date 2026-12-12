# Laboratorio 4 - Sistema frontal de junio de 2023 en el Maule

**Integrantes:** Paloma Norambuena y Jeremy Orellana

**Asignatura:** Computacion Numerica (INF321)

**Seccion:** S2

## Introducción

Trabajamos con los datos de lluvia acumulada de Talca y caudal medio diario del río Maule del enunciado (ERA5 y GloFAS). Mostramos los resultados con cuatro decimales y redondeamos solo al final.

## Pregunta 1 - Recuperar el dato perdido

### 1.1 Tabla de diferencias divididas

Los nodos son 39, 42, 45, 51 y 54 h. No están separados todos por la misma distancia, por ejemplo entre 45 y 51 hay 6 h. Por eso usamos la fórmula general:

$$f[x_i,\ldots,x_{i+j}]=\frac{f[x_{i+1},\ldots,x_{i+j}]-f[x_i,\ldots,x_{i+j-1}]}{x_{i+j}-x_i}.$$

**Diferencia dividida de primer orden:**

$$
\begin{aligned}
f[39,42]&=\frac{77.1-74.4}{42-39}\\
&=\frac{2.7}{3}\\
&=0.9000\ \text{mm/h}
\end{aligned}
$$

**Diferencia dividida de segundo orden:**

$$
\begin{aligned}
f[39,42,45]&=\frac{\frac{78.4-77.1}{3}-0.9}{45-39}\\
&=\frac{\frac{1.3}{3}-0.9}{6}\\
&=-0.0778\ \text{mm/h}^2
\end{aligned}
$$

| t (h) | P(t) (mm) | Orden 1 (mm/h) | Orden 2 (mm/h²) | Orden 3 (mm/h³) | Orden 4 (mm/h⁴) |
|---:|---:|---:|---:|---:|---:|
|39|74.4000|0.9000|-0.0778|0.0213|-0.0024|
|42|77.1000|0.4333|0.1778|-0.0145| |
|45|78.4000|2.0333|0.0037| | |
|51|90.6000|2.0667| | | |
|54|96.8000| | | | |

Para el último orden dividimos la diferencia de los dos valores de orden 3 por 54 - 39.

### 1.2 Polinomio de Newton y estimación

La distancia a 39 es 9 h y a 54 es 6 h. Elegimos Newton regresivo porque 48 está más cerca del extremo derecho. Como los nodos no son equiespaciados, usamos diferencias divididas en orden inverso, no la fórmula de diferencias finitas con paso fijo.

$$N(t)=96.8+\frac{31}{15}(t-54)+\frac{1}{270}(t-54)(t-51)-\frac{47}{3240}(t-54)(t-51)(t-45)-\frac{29}{12150}(t-54)(t-51)(t-45)(t-42).$$

Reemplazando t = 48:

$$N(48)=96.8+\frac{31}{15}(-6)+\frac{1}{270}(-6)(-3)-\frac{47}{3240}(-6)(-3)(3)-\frac{29}{12150}(-6)(-3)(3)(6)=82.9100\text{ mm}.$$

Con Newton progresivo obtenemos:

$$N(t)=74.4+0.9(t-39)-\frac{7}{90}(t-39)(t-42)+\frac{23}{1080}(t-39)(t-42)(t-45)-\frac{29}{12150}(t-39)(t-42)(t-45)(t-51).$$

Obtenemos los mismos 82.9100 mm porque el polinomio interpolante es único. Es interpolación porque 48 está dentro de [39,54].

### 1.3 Error estimado con un nodo adicional

Agregamos t = 57 h con P(57) = 102.2 mm. La tabla ampliada es:

| t (h) | P(t) (mm) | Orden 1 (mm/h) | Orden 2 (mm/h²) | Orden 3 (mm/h³) | Orden 4 (mm/h⁴) | Orden 5 (mm/h⁵) |
|---:|---:|---:|---:|---:|---:|---:|
|39|74.4000|0.9000|-0.0778|0.0213|-0.0024|0.0002|
|42|77.1000|0.4333|0.1778|-0.0145|0.0007| |
|45|78.4000|2.0333|0.0037|-0.0040| | |
|51|90.6000|2.0667|-0.0444| | | |
|54|96.8000|1.8000| | | | |
|57|102.2000| | | | | |

El valor de orden 5 sin redondear es 1/5832 mm/h⁵. Usamos el término siguiente del polinomio como estimación del error con signo:

$$E_{est}(48)=f[39,42,45,51,54,57](48-39)(48-42)(48-45)(48-51)(48-54).$$

$$E_{est}(48)=\frac{1}{5832}(9)(6)(3)(-3)(-6)=+0.5000\text{ mm}.$$

Este valor estima el error, pero no garantiza una cota.

### 1.4 Error real y comparación

El enunciado indica que el dato recuperado es 82.4 mm. Tomamos como error con signo el valor real menos el estimado, igual que en el término de corrección anterior.

- Error real con signo: 82.4 - 82.91 = -0.5100 mm.
- Error absoluto: |82.4 - 82.91| = 0.5100 mm.
- Error relativo: 0.51 / 82.4 = 0.0062 (sin unidad), o (0.51 / 82.4) × 100 = 0.6189 %.

Vemos que los errores difieren en magnitud por 0.0100 mm, pero tienen signos opuestos. Newton sobreestima la lluvia y la corrección la aumentaría. La fórmula del error supone una quinta derivada continua, algo que no podemos asegurar con datos discretos de lluvia que cambia de intensidad bruscamente.

Gráfico: [Interpolación de Newton](results/p1_newton.png).

## Pregunta 2 - Peak de la crecida

Usamos el tiempo en días desde el 22 de junio de 2023 a las 00:00 GMT.

### 2.1 Sistema de Vandermonde

Con los nodos 0, 1, 2 y 3 se tiene $P_3(t)=a_3t^3+a_2t^2+a_1t+a_0$.

$$\begin{pmatrix}0&0&0&1\\1&1&1&1\\8&4&2&1\\27&9&3&1\end{pmatrix}\begin{pmatrix}a_3\\a_2\\a_1\\a_0\end{pmatrix}=\begin{pmatrix}1072.99\\3442.50\\5481.77\\5210.95\end{pmatrix}.$$

De la primera fila, a₀ = 1072.9900. Restando este valor a las otras ecuaciones quedan:

- a₃ + a₂ + a₁ = 2369.5100
- 8a₃ + 4a₂ + 2a₁ = 4408.7800
- 27a₃ + 9a₂ + 3a₁ = 4137.9600

Restando dos veces la primera ecuación a la segunda, y tres veces la primera a la tercera, quedan 6a₃ + 2a₂ = -330.2400 y 24a₃ + 6a₂ = -2970.5700. Al restar tres veces la primera de estas a la segunda se obtiene 6a₃ = -1979.8500. Por sustitución a₃ = -329.9750, a₂ = 824.8050 y a₁ = 1874.6800.

$$P_3(t)=-329.9750t^3+824.8050t^2+1874.6800t+1072.9900.$$

Obtenemos el caudal en m³/s mediante eliminación de Gauss.

### 2.2 Forma de Lagrange

$$L(t)=\sum_{i=0}^3 Q(t_i)\prod_{j\ne i}\frac{t-t_j}{t_i-t_j}.$$

Reemplazando los cuatro nodos:

$$L(t)=1072.99\frac{(t-1)(t-2)(t-3)}{-6}+3442.50\frac{t(t-2)(t-3)}{2}+5481.77\frac{t(t-1)(t-3)}{-2}+5210.95\frac{t(t-1)(t-2)}{6}.$$

Para t = 2.5 las bases son 0.0625, -0.3125, 0.9375 y 0.3125. Entonces:

$$L(2.5)=1072.99(0.0625)+3442.50(-0.3125)+5481.77(0.9375)+5210.95(0.3125)=5758.8619\text{ m³/s}.$$

$$P_3(2.5)=-329.975(2.5)^3+824.805(2.5)^2+1874.68(2.5)+1072.99=5758.8619\text{ m³/s}.$$

Ambas formas entregan el mismo valor, como corresponde al mismo polinomio interpolante.

### 2.3 Máximo del polinomio de grado 3

$$P'_3(t)=-989.9250t^2+1649.6100t+1874.6800.$$

Igualamos a cero y usamos la fórmula general:

$$t=\frac{-1649.61\pm\sqrt{1649.61^2-4(-989.925)(1874.68)}}{2(-989.925)}.$$

Las raíces son -0.7755 y 2.4419 días. La primera queda fuera de [0,3] y no es el máximo buscado. La segunda está dentro del intervalo y $P''_3(t)=-1979.85t+1649.61$ da aproximadamente -3185.0249 (m³/s)/día², por lo que es un máximo.

$$P_3(t^*)=-329.975(t^*)^3+824.805(t^*)^2+1874.68t^*+1072.99=5764.2986\text{ m³/s}.$$

Con t* sin redondear, la parte decimal de los días multiplicada por 24 entrega 10.6061 h aproximadamente. El máximo estimado es el **24 de junio de 2023 a las 10:36 GMT**. Es una hora estimada, no medida directamente.

### 2.4 Comparación con grado 2

Para los nodos 1, 2 y 3 planteamos el sistema:

$$\begin{pmatrix}1&1&1\\4&2&1\\9&3&1\end{pmatrix}\begin{pmatrix}a\\b\\c\end{pmatrix}=\begin{pmatrix}3442.50\\5481.77\\5210.95\end{pmatrix}.$$

Al restar ecuaciones consecutivas obtenemos 3a+b=2039.2700 y 5a+b=-270.8200. Luego a=-1155.0450, b=5504.4050 y c=-906.8600.

$$P_2(t)=-1155.0450t^2+5504.4050t-906.8600.$$

$$P'_2(t)=-2310.0900t+5504.4050=0\Rightarrow t^*=5504.4050/2310.0900=2.3828\text{ días}.$$

Como la segunda derivada es -2310.0900 (m³/s)/día², se trata de un máximo. Al reemplazar la raíz sin redondear en P₂ obtenemos 5650.9958 m³/s.

| Grado | t* (días) | Caudal máximo (m³/s) | Fecha y hora aproximada GMT |
|---:|---:|---:|---|
|3|2.4419|5764.2986|24/06/2023 10:36|
|2|2.3828|5650.9958|24/06/2023 09:11|

El grado 3 da un máximo 113.3027 m³/s mayor y 1.4197 h más tarde (diferencias calculadas antes de redondear). Los dos son interpolaciones porque los máximos están dentro de sus intervalos [0,3] y [1,3]. 

Gráfico: [Comparación de máximos](results/p2_peaks.png).

## Pregunta 3 - Tasas de variación

### 3.1 Intensidad de lluvia con h = 3 h

La fórmula central de tres puntos es:

$$P'(t)\approx\frac{P(t+h)-P(t-h)}{2h}.$$

Con h = 3 h, el denominador es 6 h.

| t (h) | Reemplazo (mm/h) | P'(t) (mm/h) |
|---:|---|---:|
|6|(23.6 - 1.4)/6|3.7000|
|18|(53.0 - 36.7)/6|2.7167|
|30|(70.7 - 55.8)/6|2.4833|
|54|(102.2 - 90.6)/6|1.9333|
|78|(149.7 - 122.7)/6|4.5000|

La intensidad mayor entre los puntos pedidos ocurre en t = 78 h, el 25 de junio a las 06:00, con 4.5000 mm/h.

### 3.2 Intensidad con h = 1 h

Con P(77) = 141.5 y P(79) = 148.7:

$$P'(78)\approx(148.7-141.5)/(2\times1)=3.6000\text{ mm/h}.$$

La diferencia es 4.5000 - 3.6000 = 0.9000 mm/h. Consideramos mejor el paso de 1 h porque usa una ventana de 2 horas en vez de 6. El error es de orden O(h²) si la función es suave, pero con datos de lluvia no podemos garantizar la exactitud.

### 3.3 Volumen por hora sobre Talca

El área de Talca es 232 km² = 232000000 m². La intensidad máxima de 4.5000 mm/h equivale a 0.0045 m/h.

$$V/h=4.5\times0.001\times232000000=1044000.0000\text{ m³/h}.$$

Este sería el volumen por hora si la intensidad fuera igual en toda la comuna, lo que es una simplificación.

### 3.4 Variación del caudal

Aplicamos la misma fórmula con h = 1 día:

$$Q'(t)\approx\frac{Q(t+1)-Q(t-1)}{2}.$$

| t (días) | Reemplazo ((m³/s)/día) | Q'(t) ((m³/s)/día) |
|---:|---|---:|
|1|(5481.77 - 1072.99)/2|2204.3900|
|2|(5210.95 - 3442.50)/2|884.2250|
|3|(3530.83 - 5481.77)/2|-975.4700|
|4|(2414.46 - 5210.95)/2|-1398.2450|
|5|(1980.53 - 3530.83)/2|-775.1500|
|6|(1658.59 - 2414.46)/2|-377.9350|
|7|(1457.81 - 1980.53)/2|-261.3600|

La subida más rápida de los días evaluados ocurre en t = 1 (23 de junio), con 2204.3900 (m³/s)/día. La bajada más rápida ocurre en t = 4 (26 de junio), con -1398.2450 (m³/s)/día. El signo cambia entre t = 2 y 3, es decir, entre el 24 y el 25 de junio. Esto coincide con el intervalo donde se estimaron los máximos de P2 y P3 en la pregunta 2.

Gráficos: [Intensidad](results/p3_intensidad.png) y [Derivada del caudal](results/p3_caudal_derivado.png).

## Pregunta 4 - Integración por tramos

Usamos los 13 nodos de t = 0 a t = 12. Como el caudal está en m³/s, convertimos el paso de 1 día a h = 86400 s. Dividimos cada resultado por 1000000 para expresarlo en Mm³. Calculamos los totales antes de redondear los aportes.

### 4.1 Trapecio

$$V_i=\frac{h}{2}(Q_i+Q_{i+1}).$$

En Mm³, cada suma ponderada de la tabla se multiplica por (86400/2) / 1000000.

| Bloque (días) | Suma ponderada (m³/s) | Volumen (Mm³) |
|---|---|---:|
|[0,1]|1072.99 + 3442.50|195.0692|
|[1,2]|3442.50 + 5481.77|385.5285|
|[2,3]|5481.77 + 5210.95|461.9255|
|[3,4]|5210.95 + 3530.83|377.6449|
|[4,5]|3530.83 + 2414.46|256.8365|
|[5,6]|2414.46 + 1980.53|189.8636|
|[6,7]|1980.53 + 1658.59|157.2100|
|[7,8]|1658.59 + 1457.81|134.6285|
|[8,9]|1457.81 + 1329.45|120.4096|
|[9,10]|1329.45 + 1376.21|116.8845|
|[10,11]|1376.21 + 1533.62|125.7047|
|[11,12]|1533.62 + 1488.36|130.5495|

Sumando los bloques obtenemos **2652.2549 Mm³**. Aproximamos cada tramo mediante una recta.

### 4.2 Simpson 1/3

$$V_i=\frac{h}{3}(Q_i+4Q_{i+1}+Q_{i+2}).$$

En Mm³, cada suma ponderada de la tabla se multiplica por (86400/3) / 1000000.

| Bloque (días) | Suma ponderada (m³/s) | Volumen (Mm³) |
|---|---|---:|
|[0,2]|1072.99 + 4 × 3442.50 + 5481.77|585.3531|
|[2,4]|5481.77 + 4 × 5210.95 + 3530.83|859.8643|
|[4,6]|3530.83 + 4 × 2414.46 + 1980.53|436.8730|
|[6,8]|1980.53 + 4 × 1658.59 + 1457.81|290.0938|
|[8,10]|1457.81 + 4 × 1329.45 + 1376.21|234.7724|
|[10,12]|1376.21 + 4 × 1533.62 + 1488.36|259.1726|

Sumando los bloques obtenemos **2666.1292 Mm³**. Aproximamos cada bloque de dos tramos mediante un polinomio cuadrático.

### 4.3 Simpson 3/8

$$V_i=\frac{3h}{8}(Q_i+3Q_{i+1}+3Q_{i+2}+Q_{i+3}).$$

En Mm³, cada suma ponderada de la tabla se multiplica por (3*86400/8) / 1000000.

| Bloque (días) | Suma ponderada (m³/s) | Volumen (Mm³) |
|---|---|---:|
|[0,3]|1072.99 + 3 × 3442.50 + 3 × 5481.77 + 5210.95|1071.0387|
|[3,6]|5210.95 + 3 × 3530.83 + 3 × 2414.46 + 1980.53|810.8861|
|[6,9]|1980.53 + 3 × 1658.59 + 3 × 1457.81 + 1329.45|410.1574|
|[9,12]|1329.45 + 3 × 1376.21 + 3 × 1533.62 + 1488.36|374.1325|

Sumando los bloques obtenemos **2666.2148 Mm³**. Usamos bloques de tres tramos y una interpolación cúbica.

### 4.4 Newton-Cotes n=4

$$V_i=\frac{2h}{45}(7Q_i+32Q_{i+1}+12Q_{i+2}+32Q_{i+3}+7Q_{i+4}).$$

En Mm³, cada suma ponderada de la tabla se multiplica por (2*86400/45) / 1000000.

| Bloque (días) | Suma ponderada (m³/s) | Volumen (Mm³) |
|---|---|---:|
|[0,4]|7 × 1072.99 + 32 × 3442.50 + 12 × 5481.77 + 32 × 5210.95 + 7 × 3530.83|1439.6866|
|[4,8]|7 × 3530.83 + 32 × 2414.46 + 12 × 1980.53 + 32 × 1658.59 + 7 × 1457.81|725.8538|
|[8,12]|7 × 1457.81 + 32 × 1329.45 + 12 × 1376.21 + 32 × 1533.62 + 7 × 1488.36|494.4228|

Sumando los bloques obtenemos **2659.9633 Mm³**. Usamos cinco nodos en cada bloque de cuatro tramos.

### 4.5 Exceso de agua y comparación con Colbún

| Método | Volumen total (Mm³) |
|---|---:|
|Trapecio|2652.2549|
|Simpson 1/3|2666.1292|
|Simpson 3/8|2666.2148|
|Newton-Cotes n = 4|2659.9633|

Sin temporal consideramos un caudal constante de 268.15 m³/s durante 12 días.

$$V_{base}=268.15\times12\times86400/1000000=278.0179\text{ Mm³}.$$

$$V_{exceso}=V_{Simpson}-V_{base}=2666.1292-278.0179=2388.1113\text{ Mm³}.$$

$$\text{Porcentaje}=\frac{2388.1113}{1544}\times100=154.6704\%.$$

El exceso equivale a más de una vez y media la capacidad de Colbún.

Gráfico: [Volúmenes por método](results/p4_volumenes.png).

## Pregunta 5 - Volumen de lluvia y análisis crítico

### 5.1 Volumen total de lluvia

P(96) = 155.8 mm y P(0) = 0 mm. El área es 232 km² = 232000000 m². Convertimos la lluvia a metros antes de multiplicar por el área.

$$V=(155.8-0)\times0.001\times232000000=36145600.0000\text{ m³}.$$

$$\text{Piscinas}=36145600/2500=14458.2400\text{ piscinas}.$$

Es el volumen aproximado sobre toda Talca, suponiendo que el registro representa a toda la comuna.

### 5.2 Lluvia diaria con el dato estimado y el real

La lluvia de un día se obtiene restando la acumulación inicial a la final. El 23 de junio corresponde a [24,48] h y el 24 de junio a [48,72] h.

| Día | Con P(48) estimado (mm) | Con P(48) real (mm) | Real menos estimado (mm) |
|---|---:|---:|---:|
|23 junio|82.91 - 54.6 = 28.3100|82.4 - 54.6 = 27.8000|-0.5100|
|24 junio|114.8 - 82.91 = 31.8900|114.8 - 82.4 = 32.4000|+0.5100|

El dato real reduce la lluvia del 23 en 0.5100 mm y aumenta la del 24 en 0.5100 mm. La suma de los dos días no cambia, es 60.2000 mm en ambos casos.

### 5.3 Teorema Fundamental del Cálculo

Si i(t) = P'(t), al integrar la intensidad de lluvia se recupera el cambio en la lluvia acumulada:

$$\int_0^{96}i(t)\,dt=P(96)-P(0)=155.8-0=155.8000\text{ mm}.$$

Por el Teorema Fundamental del Cálculo, integrar la derivada recupera el cambio acumulado si la función es suficientemente regular. En P3 derivamos la lluvia para hallar intensidad y en P4 integramos el caudal para hallar volumen.

### 5.4 Método más confiable

Elegiríamos Simpson 1/3, con 2666.1292 Mm³.  
Trapecio tiene error global O(h²), Simpson O(h⁴) y Newton-Cotes n=4 O(h⁶), si la función es suave.  
Los dos Simpson difieren solo en 0.0856 Mm³.  
Como los datos son promedios diarios, un mayor orden no garantiza mayor exactitud.  
Sin más datos no podemos asegurar cuál método se acerca más al volumen real.

Gráfico: [Lluvia por día](results/p5_lluvia_diaria.png).

## Fuentes

- Enunciado Laboratorio 4 (alumnos), páginas 5 a 8: datos de ERA5 y GloFAS obtenidos de Open-Meteo, área comunal según BCN y capacidad del embalse según DGA. Se transcribieron los datos del enunciado, no se descargaron registros nuevos.
- Tema N° 4, Interpolación Numérica; clase de interpolación polinomial.
- Tema N° 5, Diferenciación e Integración; clases 10 y 11, Unidad IV.

## Prompts utilizados.

Ejemplos de consultas sobre la escritura de símbolos y expresiones matemáticas en LaTeX y la creación de enlaces a gráficos en Markdown, organizados según el orden de aparición en el informe. Estas consultas son propuestas de registro, no una transcripción de conversaciones anteriores.

| N° | Pregunta e inciso | Herramienta y modelo | Prompt textual | Qué usó de la respuesta | Cómo lo verificó |
|---:|---|---|---|---|---|
| 1 | 1.1 | ChatGPT (modelo no especificado) | estoy escribiendo la formula de diferencias divididas en markdown, como hago para poner la i abajo de la x y tambien los tres puntitos entre los valores? quiero que i+j quede completo abajo de la x. | `x_i`, `x_{i+j}` y `\ldots` para los índices y puntos suspensivos. | Verificación propuesta: Comprobar que los índices y puntos suspensivos se visualicen correctamente en la fórmula. |
| 2 | 1.2 | ChatGPT (modelo no especificado) | para el polinomio de newton tengo que escribir 31/15, pero quiero que el 31 quede arriba y el 15 abajo con una raya en medio, como se escribe eso en latex? | `\frac{31}{15}` para representar la fracción. | Verificación propuesta: Comprobar que el numerador y el denominador se visualicen correctamente. |
| 3 | 1.3 | ChatGPT (modelo no especificado) | en la parte del error estimado quiero escribir E con la palabra est en chiquito abajo y despues el (48) a la altura normal, como lo hago en markdown? | `E_{est}(48)` para el subíndice. | Verificación propuesta: Comprobar que «est» quede como subíndice y (48) a la altura normal. |
| 4 | 1.4 | ChatGPT (modelo no especificado) | estoy escribiendo el calculo del error absoluto y necesito poner una raya vertical a cada lado de la resta 82.4-82.91, como lo escribo en latex? | Barras de valor absoluto mediante `\left\lvert` y `\right\rvert`. | Verificación propuesta: Comprobar que la resta quede entre barras de valor absoluto. |
| 5 | 1.4 y gráficos de P2 a P5 | ChatGPT (modelo no especificado) | tengo los graficos que genere con python guardados en la carpeta results y quiero poner en el informe el nombre del grafico para que al hacer clic se abra la imagen, sin que aparezca directamente en el informe. como puedo hacer eso en markdown desde visual studio code? | Sintaxis `[texto](ruta_del_archivo)` para enlazar los gráficos. | Verificación propuesta: Abrir los enlaces en la vista previa de Markdown y comprobar sus rutas. |
| 6 | 2.1 | ChatGPT (modelo no especificado) | tengo que escribir un polinomio de grado 3 en el informe, como hago para que el 2 y el 3 queden arriba de la t y no al lado como numeros normales? | `t^3` y `t^2` para las potencias. | Verificación propuesta: Comprobar que los exponentes queden sobre la variable. |
| 7 | 2.1 y 2.4 | ChatGPT (modelo no especificado) | para mostrar el sistema de ecuaciones de vandermonde necesito ordenar los numeros en filas y columnas dentro de unos parentesis grandes, como hago una matriz asi en markdown? | `\begin{pmatrix}...\end{pmatrix}`, `&` y `\\` para las matrices. | Verificación propuesta: Comprobar la disposición de filas, columnas y paréntesis. |
| 8 | 2.2 | ChatGPT (modelo no especificado) | en la formula de lagrange aparece un simbolo parecido a una E grande con i=0 abajo y 3 arriba, y otro parecido a una pi mayuscula con j distinto de i abajo, como escribo esos simbolos en latex? | `\sum_{i=0}^3`, `\prod_{j\ne i}` y `\ne` para la sumatoria y productoria. | Verificación propuesta: Comprobar la visualización de los símbolos y sus índices. |
| 9 | 2.3 | ChatGPT (modelo no especificado) | para mostrar las derivadas del polinomio necesito poner una comilla arriba de la P para la primera derivada y dos para la segunda, pero mantener el 3 abajo, como se escribe? | `P'_3(t)` y `P''_3(t)` para las derivadas. | Verificación propuesta: Comprobar las primas y el subíndice en ambas derivadas. |
| 10 | 2.3 | ChatGPT (modelo no especificado) | estoy escribiendo la formula para encontrar las raices del polinomio y necesito el signo de mas y menos juntos y una raiz cuadrada que cubra todo el calculo, como los pongo en latex? | `\pm` y `\sqrt{expresión}` para los símbolos de la fórmula general. | Verificación propuesta: Comprobar que la raíz cubra toda la expresión correspondiente. |
| 11 | 2.3 y 2.4 | ChatGPT (modelo no especificado) | en el calculo del maximo quiero poner un asterisco arriba de la t y una flecha doble hacia la derecha para pasar de una ecuacion al resultado, como hago esos dos simbolos? | `t^*` y `\Rightarrow` para el máximo y la implicación. | Verificación propuesta: Comprobar la posición del asterisco y la visualización de la flecha. |
| 12 | 3.1 y 3.2 | ChatGPT (modelo no especificado) | en la formula para calcular la intensidad de lluvia no quiero poner un igual normal porque es una aproximacion, como escribo el igual que tiene las dos rayitas onduladas? | `\approx` para el signo de aproximación. | Verificación propuesta: Comprobar que aparezca el símbolo de aproximación. |
| 13 | 3.2 y 3.3 | ChatGPT (modelo no especificado) | para el calculo del volumen quiero usar el signo de multiplicar que parece una cruz en vez del asterisco y escribir metros cubicos con el 3 arriba de la m, como lo hago en latex? | `\times` para la multiplicación y notación de metros cúbicos con exponente 3. | Verificación propuesta: Comprobar el signo de multiplicación y la notación de las unidades. |
| 14 | 4.1 a 4.4 | ChatGPT (modelo no especificado) | en las formulas de trapecio y simpson tengo varias Q con cosas como i+1 e i+2 abajo, como hago para que toda esa parte quede en chiquito debajo de la Q y no solo la i? | `Q_i`, `Q_{i+1}`, `Q_{i+2}`, `Q_{i+3}` y `Q_{i+4}` para los subíndices. | Verificación propuesta: Comprobar que cada índice completo quede debajo de Q. |
| 15 | 4.5 | ChatGPT (modelo no especificado) | estoy escribiendo el calculo del porcentaje en una formula de markdown pero no se muestra el signo % al final del resultado, como tengo que escribirlo para que aparezca? | `\%` para el porcentaje. | Verificación propuesta: Comprobar que el signo de porcentaje aparezca en la fórmula. |
| 16 | 5.3 | ChatGPT (modelo no especificado) | para la parte del teorema fundamental del calculo necesito escribir una integral con un 0 abajo, un 96 arriba y despues i(t) dt, como se escribe todo eso en latex? | `\int_0^{96}i(t)\,dt` para la integral definida. | Verificación propuesta: Comprobar los límites de integración y el diferencial. |
| 17 | 5.4 | ChatGPT (modelo no especificado) | en la comparacion de los metodos de integracion tengo que escribir el orden del error como una O con h al cuadrado, a la cuarta y a la sexta dentro del parentesis, como hago para que las potencias se vean bien en markdown? | `O(h^2)`, `O(h^4)` y `O(h^6)` para los órdenes del error. | Verificación propuesta: Comprobar la notación de las potencias en la comparación. |
