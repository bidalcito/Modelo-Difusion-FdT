# Modelamiento 2-D Estacionario de Difusión de Humedad en Leña (*Eucalyptus nitens*)

**Curso:** IIQ2003 – Fenómenos de Transporte  
**Institución:** Pontificia Universidad Católica de Chile – Departamento de Ingeniería Química y Bioprocesos  
**Integrantes:** Agustín Andree Vidal Sáez, Rosalía Valdés Hughes, Valeria Sauma Guzmán  
**Caso de estudio:** Reposo domiciliario de leña apoyada sobre suelo húmedo en Temuco, Región de La Araucanía  

---

## 1. Descripción del Proyecto y Relevancia Sustentable

La leña es el principal combustible residencial en el centro-sur de Chile, con un consumo nacional de entre 8 y 9 millones de toneladas anuales [1] y una penetración de entre el 47% y el 90% de los hogares según la región [2]. De acuerdo con la norma chilena **NCh 2907**, la leña se considera seca cuando su contenido de humedad es igual o inferior al **25% en base seca** ($`M \le 0.25\ \text{kg}_{\text{agua}}/\text{kg}_{\text{ms}}`$) [3]. Por sobre este umbral, parte importante de la energía liberada se consume en evaporar agua dentro de la estufa (alrededor de $`2.3\ \text{MJ}/\text{kg}_{\text{ms}}`$ si se quema leña recién cortada), generando combustión incompleta y elevadas emisiones de material particulado fino ($`\text{MP}_{2.5}`$) [4], responsable del 94% de las emisiones nacionales de este contaminante y asociado a entre 3.600 y 4.500 muertes prematuras al año [2].

**Temuco y Padre Las Casas** fueron declaradas zona saturada por $`\text{MP}_{2.5}`$ en 2013 y cuentan con un Plan de Descontaminación Atmosférica (actualizado mediante el DS N° 08/2023) que exige la comercialización exclusiva de leña seca y establece la **Gestión de Episodios Críticos (GEC)** entre el 1 de abril y el 15 de septiembre [6, 7]. Debido a que cerca del 82% del comercio informal ofrece leña húmeda o mixta [5], muchas familias secan y acopian su propia leña en el patio de sus casas [4].

Este proyecto modela numéricamente en **2-D estacionario** la sección transversal de un trozo de ***Eucalyptus nitens*** (especie predominante en la oferta certificada del sur de Chile [4]) apoyado directamente sobre suelo húmedo bajo las condiciones climáticas de Temuco [11]. El objetivo es cuantificar el impacto real del mal acopio sobre el cumplimiento de la norma NCh 2907 y comparar estrategias domiciliarias (intemperie, invernadero y base protegida) para entregar criterios cuantitativos de almacenamiento.

### Declaración de Uso de Inteligencia Artificial
Durante el desarrollo de este proyecto se utilizó una herramienta de inteligencia artificial generativa, específicamente Gemini Neon y Claude Opus, como apoyo para la estructuración y vectorización del código en Python (algoritmo SOR *Red-Black* en NumPy), la verificación de derivaciones algebraicas, la generación del diagrama esquemático del bloque y la revisión de redacción de la documentación. Todos los parámetros físicos, supuestos, resultados numéricos y análisis fueron revisados, ejecutados y validados por nosotros.

---

## 2. Sistema Físico y Modelo Matemático

Se analiza la sección transversal de un bloque rectangular de madera de ancho $W = 12\ \text{cm}$ y altura $H = 12\ \text{cm}$ (acorde a la recomendación oficial de picado $\le 12\ \text{cm}$ [4]), despreciando la variación axial a lo largo del trozo ($\sim 25\ \text{cm}$), pues los extremos se secan más rápido y la sección central define el cumplimiento normativo. El bloque se apoya sobre suelo húmedo ($y = 0$) y tiene sus caras laterales y superior expuestas al aire ambiente de Temuco. Aprovechando la simetría lateral respecto al plano vertical central ($x = 0$), el dominio computacional se reduce a la mitad derecha:

$$x \in [0, W/2], \qquad y \in [0, H]$$

<img width="2720" height="1530" alt="diagrama_bloque" src="https://github.com/user-attachments/assets/40faa3d9-54a0-473f-926e-4ea226cfcc2f" />

### Supuestos Principales
1. **Transporte exclusivo de masa (proceso isotérmico):** En medios porosos higroscópicos se emplea el número de Lewis efectivo ($`Le_{\text{eff}} = \alpha_{\text{eff}} / D_{\text{eff}}`$) como criterio de orden de magnitud. Con $`\alpha_{\text{eff}} \approx 1.6 \times 10^{-7}\ \text{m}^2/\text{s}`$ [10] y $`D_{\text{eff}} \in [1.1;\, 4.5] \times 10^{-10}\ \text{m}^2/\text{s}`$ [8], se obtiene $`Le_{\text{eff}} \in [358;\, 1445] \gg 1`$, lo que indica que el equilibrio térmico se alcanza órdenes de magnitud más rápido que el de humedad. La temperatura ambiente ingresa indirectamente al modelo determinando $`M_{eq}(T, HR)`$ [10].
2. **Difusión efectiva en medio ortotrópico:** El transporte interno de humedad se rige por la Ley de Fick en estado estacionario con difusividades másicas efectivas específicas de *Eucalyptus nitens* diferenciadas en direcciones radial ($x$) y tangencial ($y$) [8]:
   $$D_R(M) = b_x \exp(aM) = \exp(-22.7 + 1.3M)\ [\text{m}^2/\text{s}]$$
   $$D_T(M) = b_y \exp(aM) = \exp(-23.1 + 1.3M)\ [\text{m}^2/\text{s}]$$
   con una razón de anisotropía $\gamma = b_y / b_x = e^{-0.4} \approx 0.6703$ [8].
3. **Volumen constante y estado estacionario:** Se desprecia el encogimiento de la matriz sólida para mantener una grilla fija, y el régimen estacionario representa el límite más seco alcanzable bajo contacto continuo con el suelo (cota conservadora).

### Ecuación Diferencial Parcial (EDP) de Gobierno
Partiendo de $\nabla \cdot (\mathbf{D}(M) \nabla M) = 0$, aplicando la regla de la cadena y dividiendo por $D_R(M) > 0$, se obtiene la EDP elíptica no lineal:

$$\frac{\partial^2 M}{\partial x^2} + \gamma \frac{\partial^2 M}{\partial y^2} + a \left[ \left(\frac{\partial M}{\partial x}\right)^2 + \gamma \left(\frac{\partial M}{\partial y}\right)^2 \right] = 0$$

### Condiciones de Borde (CB)
* **CB1 – Base en contacto con suelo húmedo ($y = 0$, Dirichlet):** $`M(x, 0) = M_{\text{suelo}} = 0.90\ \text{kg}_{\text{agua}}/\text{kg}_{\text{ms}}`$ (y $`0.35`$ en el escenario de base protegida) [8].
* **CB2 – Plano central vertical ($x = 0$, Neumann / Simetría):** $`\left.\frac{\partial M}{\partial x}\right|_{x=0} = 0`$.
* **CB3 – Cara lateral expuesta al aire ($x = W/2$, Robin):** $`-D_R(M_b)\left.\frac{\partial M}{\partial x}\right|_{x=W/2} = h_x\big(M_b - M_{eq}\big)`$, con $`h_x = 9.71 \times 10^{-4}\ \text{m/s}`$ [8].
* **CB4 – Cara superior expuesta al aire ($y = H$, Robin):** $`-D_T(M_b)\left.\frac{\partial M}{\partial y}\right|_{y=H} = h_y\big(M_b - M_{eq}\big)`$, con $`h_y = 7.32 \times 10^{-4}\ \text{m/s}`$ [8].

En las fronteras convectivas, $`M_b`$ es la humedad superficial desconocida (despejada en cada iteración), mientras que la humedad de equilibrio $`M_{eq}(T, HR)`$ se calcula mes a mes con la isoterma de Hailwood-Horrobin [10] a partir de los datos climáticos de Temuco [11], oscilando entre $13.5\%$ b.s. en enero y $19.3\%$ b.s. en junio.

---

## 3. Método Numérico

La EDP elíptica no lineal se resuelve en Python mediante **Diferencias Finitas Centrales de segundo orden** acopladas al método iterativo de **Sobre-Relajación Sucesiva (SOR)** con esquema de barrido ***Red-Black (checker-boarding)*** vectorizado en NumPy. Este método es adecuado para problemas elípticos estacionarios en dominios rectangulares, ya que acelera la convergencia frente a Jacobi/Gauss-Seidel y permite encapsular la no linealidad de forma estable en el término fuente.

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

Se evaluó la convergencia espacial en el escenario de enero en Temuco ($M_{eq} = 0.135$) comparando la humedad promedio ($\overline{M}$) y la fracción de área fuera de norma ($M > 25\%$) entre $21 \times 21$ y $81 \times 81$ nodos (criterio de convergencia $\text{tol} = 10^{-6}$):

| Grilla ($N_x \times N_y$) | $\Delta x$ [mm] | $\Delta y$ [mm] | Iteraciones | $\overline{M}$ [kg/kg] | Área $> 25\%$ [%] | Error rel. $\overline{M}$ [%] |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $21 \times 21$ | 3.00 | 6.0 | 240 | 0.347355 | 50.34 | 1.16 |
| $31 \times 31$ | 2.00 | 4.0 | 449 | 0.345195 | 50.47 | 0.54 |
| $41 \times 41$ | 1.50 | 3.0 | 706 | 0.344238 | 50.68 | 0.26 |
| **$51 \times 51$** | **1.20** | **2.4** | **1004** | **0.343746** | **50.60** | **0.11** |
| $61 \times 61$ | 1.00 | 2.0 | 1337 | 0.343491 | 50.87 | 0.04 |
| $81 \times 81$ | 0.75 | 1.5 | 2096 | 0.343356 | 50.98 | 0.00 |

Se selecciona la grilla de **$51 \times 51$ nodos** como compromiso óptimo entre precisión (error relativo de $0.11\%$ respecto a la malla más fina) y costo computacional.

---

## 5. Resultados Principales, Figuras e Implicancias Físicas

### Resumen Cuantitativo de Escenarios (Temuco)

| Escenario (Temuco) | $M_{eq}$ [% b.s.] | $M_{\text{suelo}}$ [% b.s.] | $\overline{M}$ [% b.s.] | Área $> 25\%$ (fuera de norma) |
| :--- | :---: | :---: | :---: | :---: |
| **Verano (Enero) – Intemperie, ortotrópico ($\gamma = 0.67$)** | 13.5% | 90.0% | 34.37% | **50.60%** |
| **Invierno (Junio / GEC) – Intemperie, ortotrópico ($\gamma = 0.67$)** | 19.3% | 90.0% | 38.28% | **63.48%** |
| **Invierno (Junio / GEC) – Intemperie, isotrópico ($\gamma = 1.00$)** | 19.3% | 90.0% | 41.24% | **71.24%** |
| **Invierno (Junio / GEC) – Invernadero, suelo húmedo** | 12.5% | 90.0% | 33.71% | **49.29%** |
| **Invierno (Junio / GEC) – Invernadero, base protegida** | 12.5% | 35.0% | **17.78%** | **14.99%** |

### Implicancias Físicas y Sustentables
* **Impacto del suelo húmedo:** Mantener la leña en contacto directo con suelo húmedo impide cumplir la norma NCh 2907 en cualquier época del año; durante los meses críticos de invierno (GEC), casi dos tercios de la sección transversal ($63.5\%$) permanecen sobre el 25% de humedad.
* **Efecto de la anisotropía:** Incorporar la ortotropía real de *E. nitens* ($\gamma \approx 0.67$) frena el ascenso vertical (tangencial) de humedad respecto al supuesto isotrópico ($\gamma = 1.0$), evitando sobreestimar la zona húmeda en casi 8 puntos porcentuales.
* **Invernadero vs. aislamiento de la base:** Un invernadero domiciliario reduce el área fuera de norma en junio de $63.5\%$ a $49.3\%$ si la leña sigue tocando suelo húmedo; sin embargo, al combinarlo con una base protegida ($M_{\text{suelo}} = 35\%$), la humedad promedio cae a **$17.8\%$** (bajo la norma), demostrando que aislar la leña del suelo es determinante.

### Figuras Generadas
Las figuras generadas al ejecutar el notebook se encuentran en la carpeta `Figuras/` (y se visualizan directamente en las celdas de salida del notebook):
* `Figuras/diagrama_bloque.jpeg`: Esquema del sistema físico, dominio de simulación, condiciones de borde y malla SOR.
* **Validación analítica (Celda 4):** Comparación del perfil numérico SOR frente a la solución exacta de Kirchhoff.
* **Independencia de grilla (Celda 5):** Evolución de $\overline{M}$ y % Área $> 25\%$ según resolución de malla.
* **Mapas 2-D Enero vs. Junio y perfiles 1-D (Celdas 6–7):** Distribución espacial de humedad con isolínea normativa del 25% y ciclo anual de Temuco.
* **Comparación Intemperie vs. Invernadero (Celda 8):** Mapas 2-D y tabla comparativa de estrategias de acopio invernal.

---

## 6. Estructura del Repositorio e Instrucciones de Ejecución

```text
├── Difusión 2-D de Leña Eucaliptus Nitens.ipynb   # Notebook principal con el solver SOR, validación y gráficos
├── Figuras/                                       # Diagramas y gráficos del proyecto
│   └── diagrama_bloque.jpeg                       # Esquema del dominio físico, condiciones de borde y malla SOR
└── README.md                                      # Documentación general del proyecto
```

### Requisitos y Dependencias
El código fue desarrollado en **Python 3.10+** y requiere las siguientes librerías estándar de cálculo científico:
```bash
pip install numpy matplotlib pandas jupyter
```

### Orden de Ejecución
1. Abrir el archivo `Difusión 2-D de Leña Eucaliptus Nitens.ipynb` en Jupyter Notebook, JupyterLab o VS Code.
2. Ejecutar todas las celdas secuencialmente (*Run All*):
   * **Celdas 1–2:** Importación de librerías, definición de parámetros físicos de *E. nitens* y carga de datos climáticos de Temuco.
   * **Celda 3:** Definición de las funciones `calcular_difusividad`, `calcular_f_nolineal`, `resolver_difusion_2d_sor` y `reconstruir_bloque_completo`.
   * **Celda 4:** Validación numérica contra la solución analítica de Kirchhoff.
   * **Celda 5:** Análisis de independencia de grilla ($21\times 21$ a $81\times 81$).
   * **Celdas 6–7:** Mapas 2-D de verano vs. invierno en Temuco, perfiles 1-D, ciclo mensual y comparación ortotrópico vs. isotrópico.
   * **Celda 8:** Comparación de escenarios de acopio en junio (intemperie vs. invernadero vs. base protegida).

---

## 7. Referencias Bibliográficas

[1] Banco Interamericano de Desarrollo (BID). *¿Cuáles son las brechas para que Chile cuente con leña de calidad?*  
[2] Centro de Ciencia del Clima y la Resiliencia (CR2). *El aire que respiramos: resumen para tomadores de decisiones*. 2026.  
[3] Servicio Nacional del Consumidor (SERNAC). *Boletín de precios y seguridad en el consumo de leña seca, Región de O'Higgins*. 2018.  
[4] Servicio Nacional del Consumidor (SERNAC). *La Araucanía: Dónde comprar leña seca y pellets en Temuco durante julio*. 2026.  
[5] Centro de Ciencia del Clima y la Resiliencia (CR2). *Infografía: Mercado de la leña en Chile*. 2020.  
[6] SEREMI del Medio Ambiente de La Araucanía. *Plan Operacional para la Gestión de Episodios Críticos 2025*. 2025.  
[7] Ministerio del Medio Ambiente. *D.S. N° 8: Establece Plan de Descontaminación Atmosférica por MP2,5 para las comunas de Temuco y Padre Las Casas*. 2015.  
[8] Pérez-Peña, N., Chávez, C., Salinas, C., & Ananías, R. A. *Simulation of drying stresses in Eucalyptus nitens wood*. BioResources, 13(1), 1413–1424, 2018.  
[9] Da Silva, W. P., et al. *One-dimensional numerical solution of the diffusion equation to describe wood drying: comparison with two- and three-dimensional solutions*. Journal of Wood Science, 61, 364–371, 2015.  
[10] Forest Products Laboratory. *Wood Handbook—Wood as an Engineering Material*. General Technical Report FPL-GTR-282. USDA Forest Service, 2021.  
[11] Weather Atlas. *Temuco, Chile: Clima y previsión meteorológica mensual*.
