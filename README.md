# Laboratorio 4 - Cálculo Numérico

**Estudiantes:** Paloma Norambuena y Jeremy Orellana.  
**Asignatura:** Computación Numérica (INF321).  
**Sección:** S2.  
**Repositorio de GitHub:** https://github.com/nivel22/computacionnumerica_lab4_palomanorambuena

## Descripción

Se estudia el sistema frontal de junio de 2023 en el Maule. Se utilizan los datos del enunciado de lluvia acumulada en Talca (ERA5) y caudal medio diario del río Maule (GloFAS). Se estima un dato perdido de lluvia, el peak del caudal, las tasas de cambio y los volúmenes de agua mediante métodos numéricos.

## Estructura

```text
computacionnumerica_lab4_palomanorambuena/
    README.md
    informe.md
    requirements.txt
    .gitignore
    data/
        lluvia_talca.csv
        caudal_maule.csv
        lluvia_horaria_adicional.csv
    src/
        datos.py
        p1_newton.py
        p2_vandermonde_lagrange.py
        p3_derivacion.py
        p4_integracion.py
        p5_volumenes.py
    results/
        (tablas CSV y gráficos PNG)
```

En `lluvia_talca.csv` la celda de t = 48 queda vacía, tal como indica la Tabla 1 del enunciado. Los dos datos horarios adicionales se guardan en otro CSV. El valor recuperado de 82.4 mm solo se usa para comparar los resultados en las preguntas 1 y 5. `datos.py` contiene funciones sencillas para leer los datos y guardar las tablas.

## Cómo ejecutar

Se recomienda Python 3.10 o superior. La prueba de ejecución se hizo con Python 3.13.5 y Matplotlib 3.10.8. Se debe abrir la carpeta completa del proyecto en Visual Studio Code y abrir una terminal en la carpeta principal, no dentro de `src`.

```bash
python --version
python -m pip install -r requirements.txt
python src/p1_newton.py
python src/p2_vandermonde_lagrange.py
python src/p3_derivacion.py
python src/p4_integracion.py
python src/p5_volumenes.py
```

Si en Windows no se reconoce el comando `python`, se puede utilizar `py` en su lugar. Los resultados se muestran por terminal y las tablas y gráficos se guardan en `results/`. Los scripts pueden ejecutarse por separado; el quinto reutiliza la función de Newton del primero.

Los métodos numéricos se implementan con operaciones, ciclos y funciones de Python. Se usa Matplotlib para graficar, `csv` para leer y guardar datos, `math` para la raíz cuadrada y `datetime` para determinar la fecha del peak.

## Herramientas de IA utilizadas

Se utilizó ChatGPT (OpenAI) como herramienta de apoyo para la presentación y documentación del laboratorio, especialmente para aprender a escribir fórmulas y símbolos matemáticos en LaTeX dentro del archivo Markdown.

Las consultas estuvieron relacionadas con:

- La escritura de fracciones, subíndices, exponentes y símbolos matemáticos.
- La representación de matrices, sumatorias, productorias, derivadas e integrales.
- La escritura de unidades de medida, porcentajes y notaciones del orden del error.
- La organización y alineación de los cálculos de diferencias divididas para mostrar el procedimiento de forma más clara.
- La creación de enlaces en Markdown para abrir los gráficos PNG guardados en la carpeta `results/` al hacer clic en su nombre.

Al final del archivo [informe.md](informe.md), en la sección **Uso de ChatGPT**, se incluye una tabla con los prompts y sus respuestas, redactados a partir de las consultas de formato y notación matemática tratadas en el informe. 
