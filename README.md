# Modelamiento 2-D Estacionario de Difusión de Humedad en Leña (*Eucalyptus nitens*)

**Curso:** IIQ2003 – Fenómenos de Transporte  
**Institución:** Pontificia Universidad Católica de Chile – Departamento de Ingeniería Química y Bioprocesos  
**Caso de estudio:** Reposo domiciliario de leña apoyada sobre suelo húmedo en Temuco, Región de La Araucanía  

---

## 1. Descripción del Proyecto y Relevancia Sustentable

La leña es el principal combustible residencial en el centro-sur de Chile, con un consumo nacional de entre 8 y 9 millones de toneladas anuales y una penetración de entre el 47% y el 90% de los hogares según la región. De acuerdo con la norma chilena **NCh 2907**, la leña se considera seca cuando su contenido de humedad es igual o inferior al **25% en base seca** ($`M \le 0.25\ \text{kg}_{\text{agua}}/\text{kg}_{\text{ms}}`$). Por sobre este umbral, parte importante de la energía liberada se consume en evaporar agua dentro de la estufa (alrededor de $`2.3\ \text{MJ}/\text{kg}_{\text{ms}}`$ si se quema leña recién cortada), generando combustión incompleta y elevadas emisiones de material particulado fino ($`\text{MP}_{2.5}`$), responsable del 94% de las emisiones nacionales de este contaminante y asociado a miles de muertes prematuras cada año.

**Temuco y Padre Las Casas** fueron declaradas zona saturada por $`\text{MP}_{2.5}`$ en 2013 y cuentan con un Plan de Descontaminación Atmosférica (actualizado mediante el DS N° 08/2023) que exige la comercialización exclusiva de leña seca y establece la **Gestión de Episodios Críticos (GEC)** entre el 1 de abril y el 15 de septiembre. Debido a que cerca del 82% del comercio informal ofrece leña húmeda o mixta, muchas familias secan y acopian su propia leña en el patio de sus casas.

Este proyecto modela numéricamente en **2-D estacionario** la sección transversal de un trozo de ***Eucalyptus nitens*** (especie predominante en el sur de Chile) apoyado directamente sobre suelo húmedo bajo las condiciones climáticas de Temuco. El objetivo es cuantificar el impacto real del mal acopio sobre el cumplimiento de la norma NCh 2907, evaluar escenarios de almacenamiento (intemperie vs. invernadero domiciliario) y entregar evidencia cuantitativa que respalde las recomendaciones de acopio elevado y ventilado.

---

## 2. Sistema Físico y Modelo Matemático

Se analiza la sección transversal de un bloque rectangular de madera de ancho $W = 12\ \text{cm}$ y altura $H = 12\ \text{cm}$ (acorde a la recomendación oficial de picado $\le 12\ \text{cm}$), **despreciando la dimensión axial (largo $L$)** al asumir que los efectos de los extremos son menores frente a la difusión en el plano transversal. El bloque descansa sobre suelo húmedo ($y = 0$) y tiene sus caras laterales y superior expuestas al aire ambiente de Temuco. Aprovechando la simetría lateral respecto al plano vertical central ($x = 0$), el dominio computacional se reduce a la mitad derecha:

$$x \in [0, W/2], \qquad y \in [0, H]$$

<img width="2720" height="1530" alt="diagrama_bloque" src="https://github.com/user-attachments/assets/40faa3d9-54a0-473f-926e-4ea226cfcc2f" />

### Supuestos Principales
1. **Transporte exclusivo de masa (proceso isotérmico):** En medios porosos higroscópicos se emplea el **número de Lewis efectivo** ($`Le_{\text{eff}} = \alpha_{\text{eff}} / D_{\text{eff}}`$) como criterio de orden de magnitud para comparar las escalas de tiempo térmicas y másicas. Considerando $\alpha_{\text{eff}} \approx 1.6 \times 10^{-7}\ \text{m}^2/\text{s}$ y las difusividades másicas efectivas de *Eucalyptus nitens* ($`D_{\text{eff}} \in [1.11;\, 4.46] \times 10^{-10}\ \text{m}^2/\text{s}`$), resulta $`Le_{\text{eff}} \in [358;\, 1445] \gg 1`$. Esto indica que el equilibrio térmico interno se alcanza órdenes de magnitud más rápido que el equilibrio de humedad, permitiendo desacoplar el balance de energía y restringir el modelo al transporte de masa. La temperatura ambiente ($T$) actúa indirectamente fijando la humedad de equilibrio superficial $`M_{eq}(T, HR)`$, omitiendo como limitación el enfriamiento evaporativo local en la superficie.
2. **Difusión líquida como mecanismo dominante:** El transporte interno de humedad se rige por la Ley de Fick en estado estacionario.
3. **Medio ortotrópico (anisotrópico en ejes principales):** Se distinguen las direcciones anatómicas radial ($x$) y tangencial ($y$) específicas de *Eucalyptus nitens* mediante difusividades másicas efectivas dependientes de la humedad local $M(x, y)$ (Sepúlveda, 2014; Pérez-Peña et al., 2018):\
   $$D_x(M) = b_x \exp(aM) = \exp(-22.7 + 1.3M)\ [\text{m}^2/\text{s}]$$\
   $$D_y(M) = b_y \exp(aM) = \exp(-23.1 + 1.3M)\ [\text{m}^2/\text{s}]$$\
   con una razón de anisotropía $\gamma = b_y / b_x = e^{-0.4} \approx 0.6703$.
4. **Volumen constante:** Se desprecia el encogimiento de la matriz sólida para mantener una grilla fija.

### Ecuación Diferencial Parcial (EDP) de Gobierno
Partiendo de $\nabla \cdot (D \nabla M) = 0$, aplicando la regla de la cadena y dividiendo por $D_x(M) > 0$, se obtiene la EDP elíptica no lineal:

$$\frac{\partial^2 M}{\partial x^2} + \gamma \frac{\partial^2 M}{\partial y^2} + a \left[ \left(\frac{\partial M}{\partial x}\right)^2 + \gamma \left(\frac{\partial M}{\partial y}\right)^2 \right] = 0$$

### Condiciones de Borde (CB)
* **CB1 – Base en contacto con suelo húmedo ($y = 0$, Dirichlet):** $`M(x, 0) = M_{\text{suelo}} = 0.90\ \text{kg}_{\text{agua}}/\text{kg}_{\text{ms}}`$ (o $`0.35\ \text{kg}_{\text{agua}}/\text{kg}_{\text{ms}}`$ en escenario de base protegida)
* **CB2 – Plano central vertical ($x = 0$, Neumann / Simetría):** $`\left.\frac{\partial M}{\partial x}\right|_{x=0} = 0`$
* **CB3 – Cara lateral expuesta al aire ($x = W/2$, Robin):** $`-D_x(M)\left.\frac{\partial M}{\partial x}\right|_{x=W/2} = h_x\big(M(W/2, y) - M_{eq}\big)`$, con $`h_x = 9.71 \times 10^{-4}\ \text{m/s}`$
* **CB4 – Cara superior expuesta al aire ($y = H$, Robin):** $`-D_y(M)\left.\frac{\partial M}{\partial y}\right|_{y=H} = h_y\big(M(x, H) - M_{eq}\big)`$, con $`h_y = 7.32 \times 10^{-4}\ \text{m/s}`$

En las condiciones convectivas, $M_b$ representa la humedad superficial desconocida que se resuelve iterativamente, mientras que la temperatura y humedad relativa del ambiente ingresan a través de $`M_{eq}(T, HR)`$ (calculada mediante la isoterma de Hailwood-Horrobin (FPL, 2021)), oscilando entre $13.5\%$ b.s. en enero y $19.3\%$ b.s. en junio para Temuco.

---

## 3. Método Numérico

La EDP no lineal se resuelve en Python mediante **Diferencias Finitas Centrales de segundo orden** acopladas al método iterativo de **Sobre-Relajación Sucesiva (SOR)** con esquema de barrido ***Red-Black (checker-boarding)*** vectorizado en NumPy.

### Discretización en Nodos Interiores
En cada nodo interior $(i, j)$ de una grilla estructurada de $N_x \times N_y$ puntos con pasos $\Delta x = \frac{W}{2(N_x - 1)}$ y $\Delta y = \frac{H}{N_y - 1}$, se construye el esténcil de 5 puntos estándar del método SOR:

$$a_{i,j} M_{i+1,j} + b_{i,j} M_{i-1,j} + c_{i,j} M_{i,j+1} + d_{i,j} M_{i,j-1} + e_{i,j} M_{i,j} = f_{i,j}$$

donde los coeficientes de la parte lineal son constantes en toda la malla:
* $a_{i,j} = b_{i,j} = \dfrac{1}{\Delta x^2}$, $\qquad c_{i,j} = d_{i,j} = \dfrac{\gamma}{\Delta y^2}$, $\qquad e_{i,j} = -\dfrac{2}{\Delta x^2} - \dfrac{2\gamma}{\Delta y^2}$

y la no linealidad se actualiza en cada iteración a través del término fuente $f_{i,j}$:

$$f_{i,j} = -a \left[ \left(\frac{M_{i+1,j} - M_{i-1,j}}{2\Delta x}\right)^2 + \gamma \left(\frac{M_{i,j+1} - M_{i,j-1}}{2\Delta y}\right)^2 \right]$$

El residuo local $\xi_{i,j}$ y la actualización sobre-relajada ($\omega = 1.6$) se evalúan alternando nodos pares (*Red*) e impares (*Black*):

$$\xi_{i,j} = a_{i,j} M_{i+1,j} + b_{i,j} M_{i-1,j} + c_{i,j} M_{i,j+1} + d_{i,j} M_{i,j-1} + e_{i,j} M_{i,j} - f_{i,j}$$
$$M_{i,j}^{\text{nuevo}} = M_{i,j}^{\text{antiguo}} - \omega \frac{\xi_{i,j}}{e_{i,j}}$$

Las condiciones de borde de Neumann y Robin se discretizan con diferencias finitas hacia adelante/atrás de **segundo orden** y se actualizan al término de cada iteración hasta que el residuo medio normalizado cae por debajo de $\text{tol} = 10^{-6}$.

### Validación Analítica (Caso Límite 1-D de Kirchhoff)
Imponiendo una cara lateral impermeable ($h_x = 0$) y convección infinita en la cara superior ($h_y \to \infty$), la EDP admite una solución analítica exacta no lineal mediante la transformación de Kirchhoff. El *solver* SOR reproduce dicha solución con un **error máximo absoluto de $1.59 \times 10^{-6}\ \text{kg/kg}$** y un **RMSE de $8.14 \times 10^{-7}\ \text{kg/kg}$**.

---

## 4. Análisis de Independencia de Grilla

Se evaluó la convergencia espacial en el escenario de enero en Temuco ($M_{eq} = 0.135$) refinando la malla desde $21 \times 21$ hasta $81 \times 81$ nodos:

| Grilla ($N_x \times N_y$) | $\Delta x$ [mm] | $\Delta y$ [mm] | Iteraciones | $\overline{M}$ [kg/kg] | Área $> 25\%$ [%] | Error rel. $\overline{M}$ [%] |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $21 \times 21$ | 3.00 | 6.0 | 240 | 0.347355 | 50.34 | 1.16 |
| $31 \times 31$ | 2.00 | 4.0 | 449 | 0.345195 | 50.47 | 0.54 |
| $41 \times 41$ | 1.50 | 3.0 | 706 | 0.344238 | 50.68 | 0.26 |
| **$51 \times 51$** | **1.20** | **2.4** | **1004** | **0.343746** | **50.60** | **0.11** |
| $61 \times 61$ | 1.00 | 2.0 | 1337 | 0.343491 | 50.87 | 0.04 |
| $81 \times 81$ | 0.75 | 1.5 | 2096 | 0.343356 | 50.98 | 0.00 |

Se selecciona la grilla de **$51 \times 51$ nodos** como compromiso óptimo entre precisión (error relativo de apenas $0.11\%$ respecto a la malla más fina) y costo computacional.

---

## 5. Resultados Principales e Implicancias Físicas

El notebook genera perfiles 2-D completos del bloque (reflejados por simetría), cortes 1-D verticales y horizontales, el ciclo anual de Temuco, un análisis de sensibilidad a la anisotropía y la comparación entre acopio a la intemperie vs. invernadero domiciliario:

| Escenario Evaluado (Temuco) | $M_{eq}$ [% b.s.] | $`M_{\text{suelo}}`$ [% b.s.] | $\overline{M}$ estacionaria [% b.s.] | Fracción de área $> 25\%$ (fuera de norma) |
| :--- | :---: | :---: | :---: | :---: |
| **Verano (Enero) – Ortotrópico ($\gamma = 0.67$)** | 13.5% | 90.0% | 34.37% | **50.60%** |
| **Invierno (Junio / GEC) – Ortotrópico ($\gamma = 0.67$)** | 19.3% | 90.0% | 38.28% | **63.48%** |
| **Invierno (Junio / GEC) – Isotrópico ($\gamma = 1.00$)** | 19.3% | 90.0% | 41.24% | **71.24%** |
| **Invernadero (Junio) – Suelo húmedo ($\gamma = 0.67$)** | 12.5% | 90.0% | 33.71% | **49.29%** |
| **Invernadero (Junio) – Base protegida ($\gamma = 0.67$)** | 12.5% | 35.0% | **17.78%** | **14.99%** |

* **Impacto del suelo húmedo:** Incluso en estado estacionario, mantener la leña en contacto directo con suelo húmedo impide cumplir la norma NCh 2907 en cualquier época del año. Durante los meses críticos de invierno (GEC), casi dos tercios de la sección transversal permanecen sobre el 25% de humedad.
* **Efecto de la anisotropía:** Incorporar la ortotropía real de *E. nitens* ($\gamma \approx 0.67$) frena el ascenso vertical (tangencial) de humedad respecto al supuesto isotrópico ($\gamma = 1.0$), evitando sobreestimar la zona húmeda en casi 8 puntos porcentuales (con una diferencia puntual máxima de $6.17$ puntos porcentuales).
* **Invernadero vs. aislamiento del suelo:** En junio, secar dentro de un invernadero domiciliario ($M_{eq} = 12.5\%$) reduce el área fuera de norma de $63.48\%$ a $49.29\%$ si el bloque sigue apoyado en suelo húmedo. Al combinar el invernadero con una base protegida ($`M_{\text{suelo}} = 35\%`$), la humedad promedio cae a **$17.78\%$** y el área fuera de norma baja a **$14.99\%$**, demostrando que aislar la leña del suelo es tan determinante como mejorar el microclima del aire.

---

## 6. Estructura del Repositorio e Instrucciones de Ejecución

```text
├── Difusión 2-D de Leña Eucaliptus Nitens.ipynb      # Notebook principal con el solver SOR, validación y gráficos
├── Figuras/                   # Diagramas y gráficos generados para el informe y presentación
│   └── diagrama_bloque.jpeg    # Esquema del dominio físico, condiciones de borde y malla SOR
└── README.md                  # Documentación general del proyecto
```

### Dependencias
El código fue desarrollado en **Python 3.10+** y requiere las siguientes librerías estándar de cálculo científico:
```bash
pip install numpy matplotlib pandas jupyter
```

### Orden de Ejecución
1. Abrir el archivo `Difusión 2-D de Leña Eucaliptus Nitens.ipynb` en Jupyter Notebook, JupyterLab o VS Code.
2. Ejecutar las celdas secuencialmente de arriba hacia abajo (*Run All*):
   * **Celdas 1–2:** Importación de librerías, definición de parámetros físicos de *E. nitens* y carga de datos climáticos de Temuco.
   * **Celda 3:** Definición de las funciones `calcular_difusividad`, `calcular_f_nolineal`, `resolver_difusion_2d_sor` y `reconstruir_bloque_completo`.
   * **Celda 4:** Validación numérica contra la solución analítica de Kirchhoff.
   * **Celda 5:** Análisis de independencia de grilla ($21\times 21$ a $81\times 81$).
   * **Celdas 6–7:** Mapas 2-D de verano vs. invierno en Temuco, perfiles 1-D, ciclo mensual y comparación ortotrópico vs. isotrópico.
   * **Celda 8:** Comparación de escenarios de acopio en invierno (intemperie vs. invernadero con suelo húmedo y base protegida).

---

## 7. Referencias Principales
1. Pérez-Peña, N., Cloutier, A., Segovia, F., & Ananías, R. A. (2018). *Simulation of Drying Stresses in Eucalyptus nitens Wood*. BioResources, 13(1), 1413–1428.
2. Da Silva, W. P., et al. (2015). *One-dimensional numerical solution of the diffusion equation to describe wood drying: comparison with two- and three-dimensional solutions*. Journal of Wood Science, 61, 364–371.
3. Ministerio del Medio Ambiente (2015 / 2025). *Plan de Descontaminación Atmosférica por MP2,5 para las comunas de Temuco y Padre Las Casas (D.S. N° 8)* y *Plan Operacional GEC*.
4. Centro de Ciencia del Clima y la Resiliencia (CR2) & SERNAC (2018–2026). *Mercado de la leña y calidad del aire en Chile*.
5. Forest Products Laboratory. (2021). Wood Handbook—Wood as an Engineering Material (General Technical Report FPL-GTR-282). U.S. Department of Agriculture, Forest Service.
