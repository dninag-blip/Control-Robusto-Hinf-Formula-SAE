# Diseño de un controlador H∞ para la suspensión de un vehículo eléctrico utilizado en competencia internacional SAE

**Universidad Nacional de San Agustín de Arequipa (UNSA)**  
Escuela Profesional de Ingeniería Electrónica  
Curso: Sistemas de Control Avanzado — Grupo B  
Docente: Juan Carlos Cutipa Luque  
Integrantes: Diego Fernando Nina Gutiérrez y José Miguel Yucra Sulca  
Arequipa, Perú — 2026

## Objetivo y alcance

Diseñar y evaluar numéricamente un controlador H∞ para la dinámica vertical de la suspensión delantera del monoplaza eléctrico del UPS Racing Team, tomando como referencia la réplica numérica del módulo experimental INOVE a escala 1:5.

Se utiliza un modelo de un cuarto de vehículo con dos grados de libertad. Se comparan las configuraciones pasiva, H∞ ideal y semiactiva, considerando la aceleración de la masa suspendida, el recorrido de suspensión, la variación de carga vertical y las restricciones de fuerza del actuador.

## Organización del repositorio

| Carpeta | Contenido |
| --- | --- |
| [MATLAB](MATLAB/) | Programas `.m`, modelos, controladores y resultados `.mat`. |
| [Resultados](Resultados/) | Tablas numéricas en formato CSV. |
| [Figuras](Figuras/) | Gráficas de simulación en formato PNG. |
| [Informe](Informe/) | Informe académico del proyecto en PDF. |

## Requisitos

- MATLAB con **Control System Toolbox** y **Robust Control Toolbox**.
- Una versión compatible con `hinfsyn`, `hinfnorm`, `ss`, `lsim`, `ode15s`, `tiledlayout` y `exportgraphics`.
- No se requiere Simulink ni hardware experimental para ejecutar los programas incluidos.

## Programas y orden de ejecución

Descargar el repositorio mediante **Code → Download ZIP**, descomprimirlo y establecer la carpeta `MATLAB` como carpeta de trabajo (*Current Folder*) en MATLAB. Los archivos `.m` y `.mat` deben permanecer juntos porque los programas utilizan rutas relativas.

### Etapa 1 — Réplica numérica de INOVE

| Orden | Programa | Función |
| --- | --- | --- |
| 01 | `modelo_inove_01.m` | Modelo nominal, estabilidad, controlabilidad y observabilidad. |
| 02 | `sintesis_hinf_02.m` | Síntesis H∞ y verificación de la norma ponderada. |
| 03 | `simulacion_lineal_03.m` | Comparación temporal pasiva e ideal. |
| 04 | `simulacion_er_04.m` | Validación con la dinámica no lineal del amortiguador ER. |
| 05 | `ajuste_ponderaciones_05.m` | Evaluación exploratoria de ponderaciones. |
| 06 | `verificacion_caso4_06.m` | Verificación numérica del candidato seleccionado. |
| 07 | `robustez_inove_07.m` | Evaluación paramétrica ante variaciones de masas. |

### Etapa 2 — Aplicación al monoplaza eléctrico Formula SAE/Student

| Orden | Programa | Función |
| --- | --- | --- |
| 08 | `modelo_sae_08.m` | Modelo nominal de la suspensión delantera. |
| 09 | `sintesis_hinf_sae_09.m` | Síntesis del controlador H∞ del monoplaza. |
| 10 | `simulacion_sae_10.m` | Evaluación pasiva, ideal y semiactiva con compensación anti-windup. |
| 11 | `ajuste_hinf_sae_11.m` | Evaluación exploratoria de seis combinaciones de ponderaciones. |
| 12 | `robustez_sae_12.m` | Evaluación paramétrica del controlador nominal y su compensación. |

Ejecutar los programas en el orden indicado dentro de cada etapa. Los programas pueden sobrescribir los resultados `.mat` y generar nuevamente archivos `.csv` y `.png` en la carpeta de trabajo; se recomienda trabajar sobre una copia local.

**Nota sobre el código 10:** la versión compensada se identifica en el informe como `simulacion_sae_10_aw.m`. En el paquete local revisado se encuentra como `simulacion_sae_10.m` y genera `resultados_simulacion_sae_aw.mat` y `validacion_sae_6Hz_aw.png`. El archivo `resultados_simulacion_sae.mat` conserva la evaluación preliminar sin compensación; el programa original de dicha evaluación no está incluido como archivo independiente.

## Resultados principales

| Indicador | INOVE | Formula SAE |
| --- | ---: | ---: |
| Norma H∞ ponderada pasiva (síntesis inicial) | 1.169605 | 1.122778 |
| Norma H∞ ponderada ideal (síntesis inicial) | 0.623037 | 0.444296 |
| Reducción de la norma ponderada inicial | 46.73 % | 60.43 % |
| Reducción media nominal de aceleración RMS semiactiva | 2.88 % | 10.02 % |
| Máxima reducción nominal de aceleración RMS semiactiva | 5.99 % a 4 Hz | 36.78 % a 6 Hz |
| Ensayos semiactivos admisibles en la evaluación paramétrica | 27/27 | 9/36 |

Los resultados temporales de INOVE corresponden al caso 4 seleccionado, y los del monoplaza al controlador nominal con anti-windup. La reducción de la norma ponderada no equivale directamente a la reducción de la aceleración RMS. Los criterios de admisibilidad y condiciones de ensayo se detallan en el informe.

## Limitaciones

- La réplica de INOVE es numérica, no una construcción física ni una validación experimental propia.
- El monoplaza se representa mediante una suspensión individual, sin cabeceo, balanceo ni acoplamiento entre ruedas.
- El amortiguamiento variable del monoplaza constituye una propuesta de simulación y no una capacidad demostrada del amortiguador original.
- La evaluación de robustez comprende combinaciones discretas de masas y no constituye una demostración formal para todo el intervalo continuo de incertidumbre.
- No todos los ensayos cumplen los criterios mecánicos. Se conservan los casos desfavorables y no concluyentes.

## Referencias principales

- Sename y Dugard (2003): control robusto H∞ de suspensiones semiactivas de un cuarto de vehículo.
- Vivas-Lopez et al. (2014): plataforma experimental INOVE.
- Pham et al. (2022): modelo dinámico del amortiguador electrorreológico. DOI: `10.3311/PPtr.20076`.
- Do et al. (2010) y Poussot-Vassal et al. (2011): restricciones de actuación y evaluación de suspensiones semiactivas.
- Arévalo et al. (2018): parámetros de suspensión del monoplaza de competición. DOI: `10.17163/ings.n20.2018.09`.

La bibliografía completa se encuentra en el informe.

## Autoría y asistencia

Proyecto académico desarrollado por los integrantes indicados. Se utilizó asistencia de inteligencia artificial durante la elaboración y revisión de código y documentación. Los resultados presentados corresponden a las simulaciones del proyecto; no se atribuyen a los integrantes los modelos ni los resultados experimentales publicados por otros autores. La ejecución independiente de todos los programas debe verificarse en el entorno MATLAB utilizado.

