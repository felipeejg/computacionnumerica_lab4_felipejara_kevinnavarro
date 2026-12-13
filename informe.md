# Laboratorio 4 de Cálculo Numérico
## Sistema frontal de junio de 2023 en el Maule

**Kevin Navarro y Felipe Jara · Sección 2**

Para la lluvia, $t$ se mide en horas desde las 00:00 del 22 de junio de 2023. Para el caudal, $t$ se mide en días desde las 00:00 GMT de la misma fecha. La serie de lluvia proviene del reanálisis ERA5 y los caudales medios diarios, del modelo GloFAS. Las fechas del registro de lluvia se conservan tal como aparecen en la pauta. Los cálculos se hacen con la precisión disponible y los resultados se presentan con cuatro decimales. Una diferencia dividida pequeña se muestra con cuatro decimales en la mantisa para conservar su información. $`1\ \mathrm{Mm^3}=10^6\ \mathrm{m^3}`$.

## Pregunta 1 — Recuperar el dato perdido

### P1.1 — Tabla de diferencias divididas

Se usan los cinco nodos $x_0=39$, $x_1=42$, $x_2=45$, $x_3=51$ y $x_4=54$, todos en horas. Los saltos son $3$, $3$, $6$ y $`3\ \mathrm h`$. La recurrencia divide cada resta por la separación real de los extremos, así que funciona aunque los nodos tengan distintas separaciones.

```math
f[x_i]=P(x_i),\qquad
f[x_i,\ldots,x_{i+k}]
=\frac{f[x_{i+1},\ldots,x_{i+k}]-f[x_i,\ldots,x_{i+k-1}]}{x_{i+k}-x_i}.
```

| Nodo (h) | $P(x_i)$ (mm) | Orden 1 (mm/h) | Orden 2 (mm/h²) | Orden 3 (mm/h³) | Orden 4 (mm/h⁴) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 39 | 74,4000 | 0,9000 | −0,0778 | 0,0213 | −2,3868 × 10⁻³ |
| 42 | 77,1000 | 0,4333 | 0,1778 | −0,0145 | |
| 45 | 78,4000 | 2,0333 | 3,7037 × 10⁻³ | | |
| 51 | 90,6000 | 2,0667 | | | |
| 54 | 96,8000 | | | | |

Cada fila parte en el nodo indicado. Por ejemplo, las primeras diferencias de cada orden se obtienen con estas sustituciones, donde $`\approx`$ indica que se muestran entradas redondeadas.

```math
\begin{aligned}
f[39,42]&=\frac{77{,}1000-74{,}4000}{42-39}\ \mathrm{mm/h}
=0{,}9000\ \mathrm{mm/h},\\
f[39,42,45]&\approx\frac{0{,}4333-0{,}9000}{45-39}\ \mathrm{mm/h^2}
\approx-0{,}0778\ \mathrm{mm/h^2},\\
f[39,42,45,51]&\approx\frac{0{,}1778-(-0{,}0778)}{51-39}\ \mathrm{mm/h^3}
\approx0{,}0213\ \mathrm{mm/h^3},\\
f[39,42,45,51,54]&=\frac{(-47/3240)-(23/1080)}{54-39}\ \mathrm{mm/h^4}
=-\frac{29}{12150}\ \mathrm{mm/h^4}\approx-2{,}3868\times10^{-3}\ \mathrm{mm/h^4}.
\end{aligned}
```

El salto de $45$ a $`51\ \mathrm h`$ tiene el doble de duración que los saltos contiguos. Por ejemplo, la pendiente de ese par usa $`(90{,}6000-78{,}4000)\ \mathrm{mm}/(6\ \mathrm h)=2{,}0333\ \mathrm{mm/h}`$.

### P1.2 — Newton regresivo y estimación de $P(48)$

Interpretamos el segundo extremo del enunciado como $x_4$. La distancia a $`x_0=39\ \mathrm h`$ es $`9{,}0000\ \mathrm h`$ y la distancia a $`x_4=54\ \mathrm h`$ es $`6{,}0000\ \mathrm h`$. Por eso comienzo en $`54\ \mathrm h`$ y tomo los nodos hacia atrás en el orden $54,51,45,42,39$. El valor buscado queda dentro del intervalo de nodos, por lo que es una interpolación.

En la expresión siguiente, $t$ es el valor numérico en horas y $N(t)$ está en mm. Los coeficientes son las diferencias divididas que terminan en $`54\ \mathrm h`$, en unidades de $`\mathrm{mm/h^k}`$ para el orden $k$. Se escriben como fracciones exactas para evitar acumular redondeos.

```math
\begin{aligned}
N(t)={}&96{,}8000+\frac{31}{15}(t-54)
+\frac{1}{270}(t-54)(t-51)\\
&-\frac{47}{3240}(t-54)(t-51)(t-45)
-\frac{29}{12150}(t-54)(t-51)(t-45)(t-42).
\end{aligned}
```

```math
\begin{aligned}
N(48)&=\left[96{,}8000+\frac{31}{15}(-6)+\frac{1}{270}(-6)(-3)
-\frac{47}{3240}(-6)(-3)(3)-\frac{29}{12150}(-6)(-3)(3)(6)\right]\ \mathrm{mm}\\
&=\boxed{82{,}9100\ \mathrm{mm}}.
\end{aligned}
```

La forma progresiva empieza en $`39\ \mathrm h`$. Como ambas formas tienen grado a lo sumo cuatro y coinciden en los cinco nodos distintos, su diferencia es un polinomio de grado a lo sumo cuatro con cinco raíces. Por tanto, representan el mismo polinomio. El script también obtiene $`82{,}9100\ \mathrm{mm}`$ en forma progresiva.

### P1.3 — Error estimado con el nodo de 57 h

Al agregar $`x_5=57\ \mathrm h`$ con $`P(57)=102{,}2000\ \mathrm{mm}`$, solo hace falta completar las diferencias que terminan en el nodo nuevo.

| Diferencia que termina en 57 h | Sustitución numérica | Resultado | Unidad |
| --- | --- | ---: | --- |
| $f[57]$ | Valor tabulado | 102,2000 | mm |
| $f[54,57]$ | $(102{,}2000-96{,}8000)/(57-54)$ | 1,8000 | mm/h |
| $f[51,54,57]$ | $(9/5-31/15)/(57-51)$ | −0,0444 | mm/h² |
| $f[45,51,54,57]$ | $(-2/45-1/270)/(57-45)$ | −4,0123 × 10⁻³ | mm/h³ |
| $f[42,45,51,54,57]$ | $(-13/3240-(-47/3240))/(57-42)$ | 6,9959 × 10⁻⁴ | mm/h⁴ |
| $f[39,42,45,51,54,57]$ | $(17/24300-(-29/12150))/(57-39)$ | 1,7147 × 10⁻⁴ | mm/h⁵ |

La diferencia dividida de orden cinco es exactamente $`(1/5832)\ \mathrm{mm/h^5}`$. El término solicitado representa la corrección $N_5(48)-N_4(48)$.

```math
\widehat e
=f[x_0,\ldots,x_5]\prod_{i=0}^{4}(48-x_i)
=\frac{1}{5832}\,\frac{\mathrm{mm}}{\mathrm{h^5}}
\underbrace{(9)(6)(3)(-3)(-6)\,\mathrm{h^5}}_{2916{,}0000\ \mathrm{h^5}}
=+0{,}5000\ \mathrm{mm}.
```

Según ese término, agregar el sexto nodo subiría la predicción a $`83{,}4100\ \mathrm{mm}`$. Esa cifra es el valor del interpolante ampliado.

### P1.4 — Comparación con el dato de respaldo

Para comparar ambos signos, definimos el error firmado como **valor de respaldo menos estimación**, la misma dirección que la corrección del inciso anterior.

```math
\begin{aligned}
e &= (82{,}4000-82{,}9100)\ \mathrm{mm}=-0{,}5100\ \mathrm{mm},\\
|e| &= 0{,}5100\ \mathrm{mm},\\
e_{\%} &= \frac{0{,}5100\ \mathrm{mm}}{82{,}4000\ \mathrm{mm}}\times 100
=0{,}6189\,\%.
\end{aligned}
```

Las magnitudes difieren en $`0{,}0100\ \mathrm{mm}`$ y los signos son opuestos. El grado cuatro **sobreestimó** el respaldo en $`0{,}5100\ \mathrm{mm}`$. Aplicar la corrección positiva habría aumentado el error absoluto a $`1{,}0100\ \mathrm{mm}`$.

El resto clásico tiene la forma $`P^{(5)}(\xi)\prod_i(48-x_i)/5!`$ bajo una hipótesis de suavidad, por ejemplo $`P\in C^5`$ en el intervalo. Un acumulado con cambios bruscos de intensidad y muestreo cada tres horas da poca base para suponer una quinta derivada suave o estable. El sexto dato entrega una diferencia dividida de orden cinco para el interpolante de seis nodos. Esa diferencia puede aproximar mal el valor local de $`P^{(5)}(\xi)/5!`$, incluso en el signo. El respaldo es el valor de contraste de la actividad y la fuente declarada de la serie es ERA5.

## Pregunta 2 — Cuándo y cuánto fue el peak de la crecida

### P2.1 — Sistema de Vandermonde

Se usa $P_3(t)=a_3t^3+a_2t^2+a_1t+a_0$. Cada fila impone $P_3(t_j)=Q(t_j)$ al evaluar el polinomio en $`t_j\in\{0,1,2,3\}`$ días. Abajo se toma $t_j$ como valor numérico en días y la columna derecha contiene los caudales en m³/s.

```math
\begin{bmatrix}
0&0&0&1\\
1&1&1&1\\
8&4&2&1\\
27&9&3&1
\end{bmatrix}
\begin{bmatrix}a_3\\a_2\\a_1\\a_0\end{bmatrix}
=
\begin{bmatrix}1072{,}9900\\3442{,}5000\\5481{,}7700\\5210{,}9500\end{bmatrix}.
```

De la primera fila, $a_0=1072{,}9900$ numéricamente. Al restarlo de las otras filas se obtiene

```math
\begin{aligned}
a_3+a_2+a_1 &= 2369{,}5100,\\
8a_3+4a_2+2a_1&=4408{,}7800,\\
27a_3+9a_2+3a_1&=4137{,}9600.
\end{aligned}
```

Restar dos veces la primera ecuación reducida de la segunda y tres veces de la tercera da $6a_3+2a_2=-330{,}2400$ y $24a_3+6a_2=-2970{,}5700$. Al restar tres veces la primera de estas dos ecuaciones de la segunda, queda $6a_3=-1979{,}8500$. Al despejar y sustituir, quedan las siguientes magnitudes numéricas. Las unidades de cada coeficiente aparecen en la tabla.

```math
\begin{aligned}
a_3 &= -1979{,}8500/6=-329{,}9750,\\
a_2 &= \frac{-330{,}2400-6(-329{,}9750)}{2}=824{,}8050,\\
a_1 &= 2369{,}5100-(-329{,}9750)-824{,}8050=1874{,}6800.
\end{aligned}
```

| Coeficiente | Valor | Unidad |
| --- | ---: | --- |
| $a_3$ | −329,9750 | (m³/s)/día³ |
| $a_2$ | 824,8050 | (m³/s)/día² |
| $a_1$ | 1874,6800 | (m³/s)/día |
| $a_0$ | 1072,9900 | m³/s |

El sistema produce un único cúbico porque los cuatro nodos son distintos. Al sustituir cada nodo en el polinomio se recupera el caudal de ese día.

### P2.2 — Lagrange y verificación en 2,5 días

Cada base se construye como $`L_i(t)=\prod_{j\ne i}(t-t_j)/(t_i-t_j)`$. Las bases son adimensionales y la suma $`\sum_i Q(t_i)L_i(t)`$ queda en m³/s. Con $t$ numérico en días, la forma completa es

```math
\begin{aligned}
P_3(t)={}&1072{,}9900\frac{(t-1)(t-2)(t-3)}{-6}
+3442{,}5000\frac{t(t-2)(t-3)}{2}\\
&+5481{,}7700\frac{t(t-1)(t-3)}{-2}
+5210{,}9500\frac{t(t-1)(t-2)}{6}.
\end{aligned}
```

En $`t=2{,}5000\ \mathrm{días}`$, los valores de las bases son

```math
\begin{aligned}
L_0(2{,}5)&=\frac{(1{,}5)(0{,}5)(-0{,}5)}{-6}=\tfrac1{16},&
L_1(2{,}5)&=\frac{(2{,}5)(0{,}5)(-0{,}5)}{2}=-\tfrac5{16},\\
L_2(2{,}5)&=\frac{(2{,}5)(1{,}5)(-0{,}5)}{-2}=\tfrac{15}{16},&
L_3(2{,}5)&=\frac{(2{,}5)(1{,}5)(0{,}5)}{6}=\tfrac5{16}.
\end{aligned}
```

Los cuatro pesos suman $(1-5+15+5)/16=1$. Con esos pesos se comparan las dos evaluaciones.

| Forma | Reemplazo numérico | Resultado (m³/s) |
| --- | --- | ---: |
| Vandermonde | $-329{,}9750(2{,}5)^3+824{,}8050(2{,}5)^2+1874{,}6800(2{,}5)+1072{,}9900$ | 5758,8619 |
| Lagrange | $1072{,}9900(1/16)+3442{,}5000(-5/16)+5481{,}7700(15/16)+5210{,}9500(5/16)$ | 5758,8619 |

La coincidencia en un punto distinto de los nodos sirve para comprobar las dos implementaciones.

### P2.3 — Peak del cúbico

Al derivar con respecto al tiempo en días se obtiene $P_3'(t)=-989{,}9250t^2+1649{,}6100t+1874{,}6800$, con valores en $`(\mathrm{m^3/s})/\mathrm{día}`$ al introducir $t$ en días. La fórmula cuadrática, aplicada a los valores numéricos de los coeficientes, da

```math
t_{\pm}
=\frac{-1649{,}6100\pm\sqrt{(1649{,}6100)^2-4(-989{,}9250)(1874{,}6800)}}
{2(-989{,}9250)}\ \mathrm{días}.
```

| Raíz | $t$ (días) | $P_3''(t)$ ((m³/s)/día²) | Lectura |
| --- | ---: | ---: | --- |
| Con $+$ | −0,7755 | +3185,0249 | Mínimo del cúbico, fuera del intervalo de los nodos |
| Con $-$ | 2,4419 | −3185,0249 | Máximo interior en el intervalo de 0 a 3 días |

La curvatura se calculó con $P_3''(t)=-1979{,}8500t+1649{,}6100$ en $`(\mathrm{m^3/s})/\mathrm{día^2}`$. El valor del máximo interior supera los valores de ambos extremos, $1072{,}9900$ y $`5210{,}9500\ \mathrm{m^3/s}`$.

```math
P_3(t^*)\approx
\big[-329{,}9750(2{,}4419)^3+824{,}8050(2{,}4419)^2+
1874{,}6800(2{,}4419)+1072{,}9900\big]\ \mathrm{m^3/s}
\approx\boxed{5764{,}2986\ \mathrm{m^3/s}}.
```

Los dos días enteros llevan al 24 de junio. La parte fraccionaria de la raíz, calculada antes de redondear, equivale a $`10{,}6061\ \mathrm h`$ después de medianoche. El peak cúbico queda el **24 de junio de 2023 a las 10:36 GMT (06:36 en Talca, UTC−4)**, al minuto más cercano. Es el máximo de un interpolante de caudales medios diarios. La hora y el caudal instantáneo real siguen sin determinarse con esos datos.

### P2.4 — Peak del cuadrático y comparación

Con los nodos del 23 al 25 de junio, escribimos $P_2(t)=b_2t^2+b_1t+b_0$. El sistema numérico es

```math
\begin{aligned}
b_2+b_1+b_0 &= 3442{,}5000,\\
4b_2+2b_1+b_0 &= 5481{,}7700,\\
9b_2+3b_1+b_0 &= 5210{,}9500.
\end{aligned}
```

Las restas de filas consecutivas dan $3b_2+b_1=2039{,}2700$ y $5b_2+b_1=-270{,}8200$. De ahí, $2b_2=-2310{,}0900$. Al despejar $b_2$ y sustituirlo para obtener $b_1$ y $b_0$, el polinomio queda $P_2(t)=-1155{,}0450t^2+5504{,}4050t-906{,}8600$ en m³/s, con $t$ numérico en días. Los tres coeficientes tienen unidades $`(\mathrm{m^3/s})/\mathrm{día^2}`$, $`(\mathrm{m^3/s})/\mathrm{día}`$ y $`\mathrm{m^3/s}`$, respectivamente.

```math
\begin{aligned}
P_2'(t)&=(-2310{,}0900t+5504{,}4050)\ (\mathrm{m^3/s})/\mathrm{día},\\
t^*&=\frac{5504{,}4050}{2310{,}0900}\ \mathrm{días}\approx2{,}3828\ \mathrm{días},\\
P_2(t^*)&\approx\big[-1155{,}0450(2{,}3828)^2+5504{,}4050(2{,}3828)-906{,}8600\big]\ \mathrm{m^3/s}
\approx5650{,}9958\ \mathrm{m^3/s}.
\end{aligned}
```

La segunda derivada vale $`-2310{,}0900\ (\mathrm{m^3/s})/\mathrm{día^2}`$, por lo que la raíz corresponde al máximo. La fracción de día equivale a $`9{,}1864\ \mathrm h`$ desde la medianoche del 24 de junio, es decir, aproximadamente las **09:11 GMT (05:11 en Talca, UTC−4)**.

| Grado | Intervalo de nodos (días) | Peak (días) | Caudal en el peak (m³/s) | Fecha y hora GMT | Tipo |
| --- | --- | ---: | ---: | --- | --- |
| 3 | [0, 3] | 2,4419 | 5764,2986 | 24 jun 2023, 10:36 | Interpolación |
| 2 | [1, 3] | 2,3828 | 5650,9958 | 24 jun 2023, 09:11 | Interpolación |

La diferencia cuadrático menos cúbico, calculada antes del redondeo, es de $`-1{,}4197\ \mathrm h`$ y $`-113{,}3027\ \mathrm{m^3/s}`$. Ambos peaks quedan dentro de sus intervalos de nodos. La diferencia muestra cuánto cambia la estimación al usar otro grado y otro conjunto de días.

![Curvas interpoladas y máximos estimados del río Maule](results/p2_peak_caudal.png)

## Pregunta 3 — Tasas de variación

Para una serie $F$, la fórmula de tres puntos centrada es

```math
D_hF(t)=\frac{F(t+h)-F(t-h)}{2h}.
```

Qué tan cerca queda de $F'(t)$ depende del paso y de la suavidad de $F$ alrededor de $t$. Aunque la fórmula se plantea con los tres puntos $t-h,t,t+h$, el peso del punto central es cero. La unidad del resultado sale de dividir la unidad de $F$ por la unidad de $h$.

### P3.1 — Intensidad con $h=3$ h

| $t$ (h) | Fecha y hora | $P(t-3)$ (mm) | $P(t+3)$ (mm) | Reemplazo (mm/h) | $P'(t)$ aprox. (mm/h) |
| ---: | --- | ---: | ---: | --- | ---: |
| 6 | 22 jun, 06:00 | 1,4000 | 23,6000 | (23,6000 − 1,4000) / 6 | 3,7000 |
| 18 | 22 jun, 18:00 | 36,7000 | 53,0000 | (53,0000 − 36,7000) / 6 | 2,7167 |
| 30 | 23 jun, 06:00 | 55,8000 | 70,7000 | (70,7000 − 55,8000) / 6 | 2,4833 |
| 54 | 24 jun, 06:00 | 90,6000 | 102,2000 | (102,2000 − 90,6000) / 6 | 1,9333 |
| 78 | 25 jun, 06:00 | 122,7000 | 149,7000 | (149,7000 − 122,7000) / 6 | 4,5000 |

La mayor intensidad **entre los cinco instantes evaluados** es $`4{,}5000\ \mathrm{mm/h}`$, a las **06:00 del 25 de junio**. La diferencia mide la intensidad media alrededor de esa hora, en la ventana de 03:00 a 09:00.

### P3.2 — Intensidad con $h=1$ h

Con $`P(77)=141{,}5000\ \mathrm{mm}`$ y $`P(79)=148{,}7000\ \mathrm{mm}`$ se obtiene

```math
D_1P(78)=\frac{(148{,}7000-141{,}5000)\ \mathrm{mm}}{2\ \mathrm h}
=3{,}6000\ \mathrm{mm/h}.
```

El resultado con $`h=3\ \mathrm h`$ es $`4{,}5000\ \mathrm{mm/h}`$. Al reducir el paso cambia en $`-0{,}9000\ \mathrm{mm/h}`$. La ventana de 05:00 a 07:00 describe mejor lo que ocurrió cerca de las 06:00. Entre las 05:00 y las 06:00 se acumularon $`(148{,}2000-141{,}5000)\ \mathrm{mm}=6{,}7000\ \mathrm{mm}`$ y entre las 06:00 y las 07:00 solo $`(148{,}7000-148{,}2000)\ \mathrm{mm}=0{,}5000\ \mathrm{mm}`$. Las intensidades medias de esas dos horas fueron $`6{,}7000\ \mathrm{mm/h}`$ y $`0{,}5000\ \mathrm{mm/h}`$, respectivamente. La diferencia central de $`3{,}6000\ \mathrm{mm/h}`$ promedia ambas y muestra cómo la lluvia fue más intensa antes de las 06:00 dentro de esa ventana. Con una tercera derivada continua, el error de truncamiento de la fórmula centrada es $O(h^2)$, con término principal $h^2P'''(t)/6$ en $D_hP-P'$. En condiciones comparables, reducir $h$ de 3 a 1 h reduce ese término por un factor de nueve. En la serie ERA5 también influyen la resolución horaria, el redondeo y los cambios de intensidad dentro de cada ventana, así que el factor teórico no cuantifica el error real.

### P3.3 — Metros cúbicos por hora sobre Talca

La lámina de $`1\ \mathrm{mm}`$ aporta $`0{,}001\ \mathrm{m^3}`$ por m². Se aplica la intensidad de $`4{,}5000\ \mathrm{mm/h}`$ del inciso 1 a $`232\ \mathrm{km^2}=232\,000\,000\ \mathrm{m^2}`$.

```math
\dot V=4{,}5000\ \frac{\mathrm{mm}}{\mathrm h}
\times 0{,}001\ \frac{\mathrm{m^3}}{\mathrm{mm}\,\mathrm{m^2}}
\times232\,000\,000\ \mathrm{m^2}
=\boxed{1\,044\,000{,}0000\ \mathrm{m^3/h}}.
```

Es el volumen por hora equivalente al extender la intensidad del punto de Talca a toda la comuna. El registro entrega información de un punto y la lluvia puede variar dentro de la superficie comunal.

### P3.4 — Variación del caudal con $h=1$ día

| $t$ (días) | Fecha (GMT) | $Q(t-1)$ (m³/s) | $Q(t+1)$ (m³/s) | Reemplazo ((m³/s)/día) | $Q'(t)$ aprox. ((m³/s)/día) |
| ---: | --- | ---: | ---: | --- | ---: |
| 1 | 23 jun | 1072,9900 | 5481,7700 | (5481,7700 − 1072,9900) / 2 | +2204,3900 |
| 2 | 24 jun | 3442,5000 | 5210,9500 | (5210,9500 − 3442,5000) / 2 | +884,2250 |
| 3 | 25 jun | 5481,7700 | 3530,8300 | (3530,8300 − 5481,7700) / 2 | −975,4700 |
| 4 | 26 jun | 5210,9500 | 2414,4600 | (2414,4600 − 5210,9500) / 2 | −1398,2450 |
| 5 | 27 jun | 3530,8300 | 1980,5300 | (1980,5300 − 3530,8300) / 2 | −775,1500 |
| 6 | 28 jun | 2414,4600 | 1658,5900 | (1658,5900 − 2414,4600) / 2 | −377,9350 |
| 7 | 29 jun | 1980,5300 | 1457,8100 | (1457,8100 − 1980,5300) / 2 | −261,3600 |

Entre los días tabulados, la subida más rápida es el **23 de junio** y la bajada más rápida, el **26 de junio**. La tasa pasa de positiva a negativa entre $t=2$ y $t=3$ días, del 24 al 25 de junio. Ambos peaks de P2 están dentro de ese intervalo, lo que concuerda con el paso de subida a bajada a la escala diaria.

## Pregunta 4 — Volumen que pasó por el Maule

La pauta pide integrar entre $t=0$ y $t=12$ días, del 22 de junio al 4 de julio. Los 13 nodos delimitan **12 tramos** de $`h=86\,400\ \mathrm s`$. Para cada bloque, multiplicamos la suma ponderada de caudales en m³/s por el prefactor en segundos y divido por $`10^6\ \mathrm{m^3/Mm^3}`$. Los totales se calculan antes de redondear los bloques de las tablas.

### P4.1 — Trapecio

```math
V_{i,i+1}=\frac h2 (Q_i+Q_{i+1}),\qquad h/2=43\,200\ \mathrm s.
```

El reemplazo de cada suma ponderada se muestra en la tabla. El volumen del bloque es la suma ponderada multiplicada por el prefactor en segundos y dividida por un millón.

| Bloque (días) | Reemplazo de la suma (m³/s) | Suma ponderada (m³/s) | Volumen (Mm³) |
| --- | --- | ---: | ---: |
| [0, 1] | 1072,9900 + 3442,5000 | 4515,4900 | 195,0692 |
| [1, 2] | 3442,5000 + 5481,7700 | 8924,2700 | 385,5285 |
| [2, 3] | 5481,7700 + 5210,9500 | 10692,7200 | 461,9255 |
| [3, 4] | 5210,9500 + 3530,8300 | 8741,7800 | 377,6449 |
| [4, 5] | 3530,8300 + 2414,4600 | 5945,2900 | 256,8365 |
| [5, 6] | 2414,4600 + 1980,5300 | 4394,9900 | 189,8636 |
| [6, 7] | 1980,5300 + 1658,5900 | 3639,1200 | 157,2100 |
| [7, 8] | 1658,5900 + 1457,8100 | 3116,4000 | 134,6285 |
| [8, 9] | 1457,8100 + 1329,4500 | 2787,2600 | 120,4096 |
| [9, 10] | 1329,4500 + 1376,2100 | 2705,6600 | 116,8845 |
| [10, 11] | 1376,2100 + 1533,6200 | 2909,8300 | 125,7047 |
| [11, 12] | 1533,6200 + 1488,3600 | 3021,9800 | 130,5495 |
| **Total** | | | **2652,2549** |

Por ejemplo, el primer tramo da `4515,4900 m³/s × 43 200 s ÷ 1 000 000 = 195,0692 Mm³`. Los tramos se aproximan por rectas. El bloque de 2 a 3 días aporta el mayor volumen de los 12 tramos.

### P4.2 — Simpson 1/3

```math
V_{i,i+2}=\frac h3(Q_i+4Q_{i+1}+Q_{i+2}),\qquad h/3=28\,800\ \mathrm s.
```

Para cada bloque se multiplica la suma ponderada por el prefactor indicado y se convierte a Mm³.

| Bloque (días) | Reemplazo de la suma (m³/s) | Suma ponderada (m³/s) | Volumen (Mm³) |
| --- | --- | ---: | ---: |
| [0, 2] | 1072,9900 + 4 × 3442,5000 + 5481,7700 | 20324,7600 | 585,3531 |
| [2, 4] | 5481,7700 + 4 × 5210,9500 + 3530,8300 | 29856,4000 | 859,8643 |
| [4, 6] | 3530,8300 + 4 × 2414,4600 + 1980,5300 | 15169,2000 | 436,8730 |
| [6, 8] | 1980,5300 + 4 × 1658,5900 + 1457,8100 | 10072,7000 | 290,0938 |
| [8, 10] | 1457,8100 + 4 × 1329,4500 + 1376,2100 | 8151,8200 | 234,7724 |
| [10, 12] | 1376,2100 + 4 × 1533,6200 + 1488,3600 | 8999,0500 | 259,1726 |
| **Total** | | | **2666,1292** |

Cada bloque usa un polinomio cuadrático. El caudal central del bloque tiene el mayor peso.

### P4.3 — Simpson 3/8

```math
V_{i,i+3}=\frac{3h}{8}(Q_i+3Q_{i+1}+3Q_{i+2}+Q_{i+3}),\qquad 3h/8=32\,400\ \mathrm s.
```

Para cada bloque se multiplica la suma ponderada por el prefactor indicado y se convierte a Mm³.

| Bloque (días) | Reemplazo de la suma (m³/s) | Suma ponderada (m³/s) | Volumen (Mm³) |
| --- | --- | ---: | ---: |
| [0, 3] | 1072,9900 + 3 × 3442,5000 + 3 × 5481,7700 + 5210,9500 | 33056,7500 | 1071,0387 |
| [3, 6] | 5210,9500 + 3 × 3530,8300 + 3 × 2414,4600 + 1980,5300 | 25027,3500 | 810,8861 |
| [6, 9] | 1980,5300 + 3 × 1658,5900 + 3 × 1457,8100 + 1329,4500 | 12659,1800 | 410,1574 |
| [9, 12] | 1329,4500 + 3 × 1376,2100 + 3 × 1533,6200 + 1488,3600 | 11547,3000 | 374,1325 |
| **Total** | | | **2666,2148** |

Cada bloque usa un polinomio cúbico. El total supera al de Simpson 1/3 en 0,0856 Mm³, al calcular la diferencia antes de redondear.

### P4.4 — Newton-Cotes cerrada con n = 4

```math
V_{i,i+4}=\frac{2h}{45}(7Q_i+32Q_{i+1}+12Q_{i+2}+32Q_{i+3}+7Q_{i+4}),\qquad 2h/45=3\,840\ \mathrm s.
```

Para cada bloque se multiplica la suma ponderada por el prefactor indicado y se convierte a Mm³.

| Bloque (días) | Reemplazo de la suma (m³/s) | Suma ponderada (m³/s) | Volumen (Mm³) |
| --- | --- | ---: | ---: |
| [0, 4] | 7 × 1072,9900 + 32 × 3442,5000 + 12 × 5481,7700 + 32 × 5210,9500 + 7 × 3530,8300 | 374918,3800 | 1439,6866 |
| [4, 8] | 7 × 3530,8300 + 32 × 2414,4600 + 12 × 1980,5300 + 32 × 1658,5900 + 7 × 1457,8100 | 189024,4400 | 725,8538 |
| [8, 12] | 7 × 1457,8100 + 32 × 1329,4500 + 12 × 1376,2100 + 32 × 1533,6200 + 7 × 1488,3600 | 128755,9500 | 494,4228 |
| **Total** | | | **2659,9633** |

Cada bloque usa cinco nodos, con mayor peso en el segundo y el cuarto. El total queda entre Trapecio y Simpson 1/3.

### P4.5 — Exceso y comparación con el embalse Colbún

La pauta fija el escenario sin temporal en $`268{,}1500\ \mathrm{m^3/s}`$ durante $`12\ \mathrm{días}`$. La duración es $`12\times 86\,400=1\,036\,800{,}0000\ \mathrm s`$.

```math
\begin{aligned}
V_{\mathrm{base}} &=
\frac{268{,}1500\ \mathrm{m^3/s}\times1\,036\,800\ \mathrm{s}}
     {10^6\ \mathrm{m^3/Mm^3}}
=278{,}0179\ \mathrm{Mm^3},\\
V_{\mathrm{exceso}} &\approx
(2666{,}1292-278{,}0179)\ \mathrm{Mm^3}
=2388{,}1113\ \mathrm{Mm^3},\\
\frac{V_{\mathrm{exceso}}}{V_{\mathrm{Colbún}}}\times100
&\approx \frac{2388{,}1113\ \mathrm{Mm^3}}{1544{,}0000\ \mathrm{Mm^3}}\times100
=\boxed{154{,}6704\,\%}.
\end{aligned}
```

El exceso estimado equivale a alrededor de 1,5467 veces la capacidad indicada para Colbún. La comparación usa el volumen que pasó por el río por encima del caudal base durante los 12 días.

## Pregunta 5 — Volumen de lluvia y análisis crítico

### P5.1 — Volumen total y piscinas olímpicas

La acumulación final es $`P(96)=155{,}8000\ \mathrm{mm}`$ y parte de $`P(0)=0{,}0000\ \mathrm{mm}`$. Al aplicar la lámina de lluvia de Talca a toda la comuna, el volumen equivalente es

```math
\begin{aligned}
V_{\mathrm{lluvia}} &=
(155{,}8000-0{,}0000)\ \mathrm{mm}
\times 0{,}001\ \frac{\mathrm{m^3}}{\mathrm{mm}\,\mathrm{m^2}}
\times232\,000\,000\ \mathrm{m^2}\\
&=\boxed{36\,145\,600{,}0000\ \mathrm{m^3}},\\
N_{\mathrm{piscinas}}&=
\frac{36\,145\,600{,}0000\ \mathrm{m^3}}{2500\ \mathrm{m^3/piscina}}
=\boxed{14\,458{,}2400\ \mathrm{piscinas\ olímpicas}}.
\end{aligned}
```

La equivalencia supone que la lámina acumulada en el punto del reanálisis representa toda la comuna. Sirve para dimensionar la lluvia sin medir cómo se distribuyó en el territorio ni cuánta llegó al río.

### P5.2 — Lluvia diaria con $P(48)$ estimado y de respaldo

Para cada día se resta el acumulado de la medianoche inicial al de la medianoche siguiente. Para el 23 de junio corresponde $P(48)-P(24)$ y para el 24, $P(72)-P(48)$.

| Día | Reemplazo con estimación (mm) | Lluvia estimada (mm) | Reemplazo con respaldo (mm) | Lluvia con respaldo (mm) | Respaldo menos estimación (mm) |
| --- | --- | ---: | --- | ---: | ---: |
| 23 jun | 82,9100 − 54,6000 | 28,3100 | 82,4000 − 54,6000 | 27,8000 | −0,5100 |
| 24 jun | 114,8000 − 82,9100 | 31,8900 | 114,8000 − 82,4000 | 32,4000 | +0,5100 |

Al usar el respaldo, $`0{,}5100\ \mathrm{mm}`$ pasan del 23 al 24 en el reparto diario. La suma de los dos días sigue siendo $`P(72)-P(24)=60{,}2000\ \mathrm{mm}`$ porque $P(48)$ se cancela.

### P5.3 — Teorema Fundamental del Cálculo

Si $P$ es el acumulado de una intensidad integrable $i(t)$, entonces su derivada es $i(t)$ donde existe. Por el Teorema Fundamental del Cálculo, bajo esa relación entre intensidad y acumulado,

```math
\int_{0\,\mathrm h}^{96\,\mathrm h}i(t)\,\mathrm dt
=P(96)-P(0)=(155{,}8000-0{,}0000)\ \mathrm{mm}
=155{,}8000\ \mathrm{mm}.
```

En P3 se estima una **tasa** en mm/h al diferenciar un acumulado. Aquí se recupera el **acumulado** al integrar esa tasa respecto de horas. En P4 se hace el mismo paso de tasa a total con el caudal, en m³/s, y por eso allí se multiplica por un tiempo medido en segundos.

### P5.4 — Qué volumen resulta más confiable

Preferimos **Simpson 1/3 (2666,1292 Mm³)**, que representa curvatura en bloques de dos días.<br>
Con un caudal suave, los errores globales son $O(h^2)$ para trapecio, $O(h^4)$ para ambas reglas de Simpson y $O(h^6)$ para Newton-Cotes con $n=4$.<br>
Al inicio del evento, el caudal medio subió de $268{,}1500$ a $`1072{,}9900\ \mathrm{m^3/s}`$ entre $t=-1$ y $t=0$ días. Esto aconseja cautela al ajustar toda la subida y la bajada inicial en el bloque $[0,4]$.<br>
El menor y el mayor total difieren en $`13{,}9599\ \mathrm{Mm^3}`$, un $`0{,}5236\,\%`$ del resultado de Simpson 1/3.<br>
Esa cercanía ayuda a comparar las reglas. Los promedios diarios de GloFAS limitan la precisión con que podemos representar la crecida dentro de cada día.

## Prompts utilizados

Durante el desarrollo del laboratorio se utilizó ChatGPT en Codex (GPT-6) como herramienta de apoyo para la elaboración del borrador inicial de los scripts y del informe, además de la revisión posterior de los cálculos y la redacción.

Los siguientes registros incluyen propuestas de reconstrucción de los prompts cuyo texto original debe confirmarse.

| N.º | Pregunta e inciso | Herramienta y modelo | Prompt | Qué se utilizó de la respuesta | Cómo se verificó |
|---|---|---|---|---|---|
| 1 | P1 a P5 | ChatGPT en Codex (GPT-6) | Ayúdame a preparar un borrador inicial de los scripts de Python correspondientes al laboratorio, respetando el enunciado e implementando manualmente los métodos numéricos solicitados, sin utilizar bibliotecas que sustituyan los procedimientos matemáticos. | Estructura inicial del código, organización de funciones e implementación de los métodos numéricos. | Mediante la ejecución individual de los scripts y la comparación con las fórmulas del enunciado. |
| 2 | P1 a P5 | ChatGPT en Codex (GPT-6) | Ayúdame a estructurar un borrador del informe en formato Markdown, incluyendo las fórmulas, el reemplazo de valores, los resultados con cuatro decimales, las unidades y la interpretación de cada inciso. | Organización inicial del informe y presentación del desarrollo matemático. | Mediante la comparación del informe con las instrucciones y los criterios de la rúbrica. |
| 3 | P1 y P2 | ChatGPT en Codex (GPT-6) | Revisa los cálculos correspondientes a la interpolación de Newton, Vandermonde y Lagrange. Comprueba los coeficientes, las diferencias divididas, los errores de interpolación y la determinación del caudal máximo. | Observaciones sobre los procedimientos de interpolación y sus resultados. | Mediante la sustitución de valores en los polinomios y la comparación con los resultados de los scripts. |
| 4 | P3, P4 y P5 | ChatGPT en Codex (GPT-6) | Revisa los cálculos de diferenciación e integración numérica, verificando las fórmulas de tres puntos, las reglas de Newton-Cotes y las conversiones de unidades utilizadas en el cálculo de volúmenes. | Revisión de las fórmulas, resultados numéricos y conversiones de unidades. | Mediante la comparación de los resultados del código con los procedimientos matemáticos desarrollados en el informe. |
| 5 | Revisión general | ChatGPT en Codex (GPT-6) | Revisa la redacción del informe, identificando errores ortográficos, problemas de coherencia y explicaciones poco claras. Mantén los resultados matemáticos y mejora la presentación de las interpretaciones. | Sugerencias de redacción, claridad y organización del contenido. | Mediante la lectura y revisión del informe, comprobando que se mantuviera el significado matemático de las respuestas. |
| 6 | Revisión final | ChatGPT (GPT-6) | Necesito que realices una revisión exhaustiva, objetiva y rigurosa del código correspondiente a un laboratorio universitario, utilizando como principal referencia la pauta de evaluación y el enunciado del trabajo que te proporcionaré. | Identificación de posibles errores, revisión del código y evaluación del cumplimiento de la rúbrica. | Mediante la revisión de las observaciones y su contraste con los requisitos del laboratorio. |

### Uso ético y responsable de la inteligencia artificial

La inteligencia artificial se utilizó como herramienta complementaria de apoyo durante la elaboración inicial y la revisión posterior del laboratorio. Sus sugerencias no sustituyen la comprensión de los métodos numéricos ni la responsabilidad de los integrantes sobre los resultados presentados.

Una de las principales limitaciones identificadas es que la IA puede proporcionar resultados aparentemente correctos que contengan errores de redondeo, interpretación o conversión de unidades. Por esta razón, resulta necesario contrastar sus respuestas con las fórmulas estudiadas en clases, los datos originales y la ejecución de los scripts de Python.
     
