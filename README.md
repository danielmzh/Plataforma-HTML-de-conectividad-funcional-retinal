# Conectividad funcional retinal · Plataforma interactiva

Repositorio autónomo de la plataforma HTML para visualizar, analizar e importar registros de conectividad funcional retinal a partir de matrices de multielectrodos (MEA).

Este repositorio se distribuye **sin datos del proyecto** (0 individuos cargados). Contiene únicamente la página web (`index.html`), su plantilla y el servidor local necesario para importar datos propios, construir los grafos y actualizar la plataforma.

---

## 1. Instalación rápida (Python 3.11+)

Para iniciar el servidor local, importar registros y construir los grafos necesitas **Python 3.11+** (entorno comprobado: Python 3.13.5). Desde la raíz de este repositorio:

```bash
python3 -m venv .venv
source .venv/bin/activate                 # En Windows: .venv\Scripts\activate
python -m pip install -r requirements.txt
```

---

## 2. Cómo importar datos y usar la página

Al abrir **[index.html](index.html)** por primera vez aparece la plataforma vacía (**0 individuos**) lista para recibir tus preparaciones. Puedes cargar datos desde la interfaz gráfica o por línea de comandos:

### Opción A: Importar desde la página web (sin usar consola)

1. Inicia el laboratorio local:
   - **En Linux / macOS**: ejecuta `./abrir_laboratorio.sh` en terminal (o clic derecho → *Ejecutar como un programa* en Linux).
   - **En Windows**: haz doble clic en **[abrir_laboratorio.bat](abrir_laboratorio.bat)**.
   - **Alternativa directa en cualquier sistema operativo**: ejecuta desde la raíz del proyecto:
     ```bash
     python3 laboratorio.py servir
     ```
     Se abrirá automáticamente `http://127.0.0.1:8765/` (opciones: `--puerto 8766`, `--sin-abrir`).
2. En la página, despliega el apartado **Importar datos a la base procesada**.
3. Selecciona la **carpeta de una sola preparación** (por ejemplo `MR-0700/`, no una carpeta padre que agrupe varios individuos ni la subcarpeta `sorting`). El navegador detectará los nueve archivos requeridos y mostrará cuáles usará.
4. Completa los metadatos:
   - **ID de preparación** (nombre simple de carpeta, por ejemplo `MR-0700`).
   - **Individuo biológico** (si queda vacío se deriva del ID; impide contar dos preparaciones del mismo animal como réplicas independientes).
   - **Genotipo** (elige uno existente o escribe uno nuevo de 1 a 80 caracteres).
   - **Sexo** (`hembra` o `macho`).
   - **Edad** (opcional, en meses) y **raw de chirp** (por defecto `6`).
5. Pulsa **Importar y procesar**. El servidor local valida los archivos, comprueba duplicados por SHA-256, copia las entradas a `datos/originales/`, construye los grafos, calcula métricas y comparaciones estadísticas y reconstruye `index.html`.
6. Al finalizar, pulsa **Cargar resultados actualizados**. Si un cálculo previo se interrumpió, usa **Recalcular base** para reanudar desde checkpoints.
7. Al terminar tu sesión, pulsa **Cerrar laboratorio** para detener el servidor local (el registro queda en `.work/servidor.log`).

### Opción B: Importar por línea de comandos

```bash
python3 laboratorio.py agregar \
  --id MR-0700 \
  --carpeta /ruta/a/MR-0700 \
  --genotipo WT \
  --sexo hembra
  # Opcionales: --individuo ID_BIOLOGICO --edad 6 --chirp-raw 6

python3 laboratorio.py actualizar
```

- `agregar` valida los archivos, genera o actualiza `entradas.json` con sus huellas SHA-256 y los copia a `datos/originales/` (sin modificar la carpeta original; si la validación falla, revierte el registro).
- `actualizar` ejecuta el flujo completo (`entradas → redes → métricas → comparaciones → HTML`), reutilizando checkpoints cuando entradas, metadatos y código coinciden. No ejecutes dos procesos simultáneos ni uses `python -O`.

### Qué permite la plataforma una vez importados los datos

- **Visualización de grafos**: consultar redes por preparación, protocolo, fase de chirp o dirección de barras, alternando entre correlación residual y cruzada, vistas temporales, matriz descriptiva y disposición espacial u orbital.
- **Clasificación funcional y exportación**: colorear y agrupar unidades por `PI`, `TI_ON` y `TI_OFF` (cortes ajustables; `-0,33` y `0,33` por defecto) y exportar aristas, densidades por clase y configuración en CSV/JSON.
- **Tabla de comparaciones estadísticas (`Resultados por sexo y genotipo`)**: filtrar por umbral de $p$ nominal (`0,01` / `0,05` / `0,10`), contraste (`S`, `S-G`, `G`, `G-H`, `G-M`, `I`, `O`), población, estímulo, método y métrica; exportar a CSV con $q_{\mathrm{BH}}$ o imprimir PDF.
- **Recalcular análisis**: ejecuta los contrastes desde Python local (con el servidor abierto) o directamente en el navegador mediante [Pyodide](https://pyodide.org/en/stable/usage/index.html) al abrir `index.html` sin servidor.
- **Uso sin conexión**: una vez generada tu base, el archivo `index.html` actualizado queda autocontenido y puedes compartirlo o abrirlo directamente sin servidor ni internet.

---

## 3. Formato requerido de los datos para importar

Tanto la interfaz web como `laboratorio.py agregar` aceptan **dos estructuras de carpeta** para cada preparación (un individuo):

### Estructura 1: Carpeta normalizada (9 archivos)

```text
MR-0700/
├── chirp.hdf5
├── chirp.csv
├── barras.hdf5
├── barras.csv
├── tablero.hdf5
├── tablero.csv
├── imagenes.hdf5
├── imagenes.csv
└── coordenadas.csv
```

### Estructura 2: Carpeta de exportación de adquisición original

```text
MR-0700/
├── sorting/
│   └── **/*.hdf5                      # Un único HDF5 por raw_index (6, 8, 9 y 10)
├── sync/
│   ├── datos0006/event_list*.csv      # Chirp (sin "photodiode" en el nombre)
│   ├── datos0008/event_list*.csv      # Barras
│   ├── datos0009/event_list*.csv      # Tablero
│   └── datos0010/event_list*.csv      # Imágenes naturales
└── *_unit_coordinates.csv             # Un único archivo CSV de coordenadas
```

> Si una carpeta de adquisición tiene múltiples sortings o múltiples archivos de coordenadas candidatos, arma una **carpeta normalizada** (Estructura 1) con la selección correcta.

### Especificación de los archivos HDF5 (`*.hdf5`)

- **Atributos obligatorios en la raíz del archivo**:
  - `sampling_rate`: frecuencia de muestreo en Hz.
  - `raw_start_sample`: muestra de inicio del registro.
  - `raw_end_sample`: muestra de término del registro.
  - `raw_index`: índice entero del protocolo (`6` para chirp —configurable con `--chirp-raw`—, `8` para barras, `9` para tablero, `10` para imágenes naturales).
  - `source_result`: identificador del *sorting* compartido por los cuatro protocolos de la misma retina (se usa como identificador textual, no se abre como ruta).
- **Grupo `spiketimes`**:
  - Contiene vectores de enteros ordenados `temp_0`, `temp_1`, `temp_2`, ... con los tiempos de disparo expresados en **muestras desde el inicio local** del registro.
  - Mínimo **2 unidades**.
  - Los IDs de unidad deben conservar su identidad entre los cuatro protocolos (no es obligatorio que todas las unidades disparen en los cuatro).

### Especificación de los CSV de eventos (`*.csv`)

Codificación **UTF-8**, separados por coma (`,`), con las siguientes columnas:

| Columna | Contenido esperado |
| --- | --- |
| `start_event`, `end_event` | Límites del evento en **muestras desde el inicio local** |
| `start_event_sec`, `end_event_sec`, `event_duration_sec` | Los mismos tiempos y duración expresados en **segundos** |
| `protocol_name` | `chirp`, `bars`, `checkerboard` o `natural_images` |
| `subevent_name` | Nombre de la fase en `chirp`; `ON` para los eventos analizados de los demás protocolos |
| `nd` | `nd4` |
| `extra_description` | Condición del estímulo (en `bars`, la dirección); debe ser constante por condición entre individuos |
| `protocol_spec` | Parámetros nominales compatibles entre individuos |
| `repetition_name` | Identificador único por repetición dentro de cada condición |
| `n_frames` | Número entero de fotogramas |
| `#repeated_frames` | Fotogramas repetidos (opcional; por defecto `0`) |

Requisitos por protocolo:
- **Chirp**: siete fases comunes, incluyendo `ON`, `OFF`, `FREQ` y `AMP`; las fases `ON` y `OFF` deben durar al menos 2 s para calcular `PI`, `TI_ON` y `TI_OFF`.
- **Barras**: ocho direcciones.
- **Tablero e imágenes naturales**: una condición.
- Conserva todos los eventos originales en el CSV: el sistema excluye automáticamente los eventos fuera del registro y las repeticiones con errores de fotogramas en chirp y barras. Los eventos seleccionados no pueden solaparse.

### Especificación de coordenadas (`coordenadas.csv` o `*_unit_coordinates.csv`)

CSV con columnas `Unit,electrode,x,y`:
- Correspondencia de índices: `Unit_0001` corresponde a `temp_0`, `Unit_0002` a `temp_1`, y así sucesivamente.
- Cada unidad presente debe aparecer una sola vez con coordenadas finitas.
- Las unidades sin coordenadas se conservan y pueden consultarse en la vista circular.
- La interfaz espacial usa la geometría MEA estándar (`0–1500`).

### Reglas de validación, duplicados y límites

- **Protección contra duplicados**: se rechaza cualquier importación que repita un ID de preparación, un individuo biológico o el hash SHA-256 de un HDF5 ya registrado en el mismo protocolo (incluso si se renombra la carpeta o cambian los metadatos). Los CSV de eventos y coordenadas compartidos no marcan por sí solos un duplicado.
- **Genotipos**: texto libre de 1 a 80 caracteres; se normalizan espacios sobrantes y se reutiliza la grafía existente si solo cambian mayúsculas.
- **Límites de transferencia web**: hasta **2 GiB por archivo HDF5** y **32 MiB por archivo CSV**.

---

## 4. Comandos útiles

```bash
python3 laboratorio.py validar            # Verifica integridad SHA-256, unidades y protocolos de entradas.json
python3 laboratorio.py analizar           # Recalcula contrastes estadísticos desde la base procesada (--forzar para regenerar)
python3 laboratorio.py html               # Reconstruye index.html desde los resultados procesados (o vacío si no hay datos)
```

---

## 5. Estructura del repositorio

```text
.
├── index.html                  # Plataforma interactiva autocontenida (vacía por defecto hasta importar datos)
├── laboratorio.py              # CLI principal (servir, agregar, actualizar, validar, analizar, html)
├── abrir_laboratorio.py        # Lanzador del servidor local
├── abrir_laboratorio.sh        # Lanzador directo para Linux y macOS
├── abrir_laboratorio.bat       # Lanzador directo para Windows (doble clic)
├── requirements.txt            # Dependencias Python
├── scripts/                    # Módulos Python de procesamiento, métricas, estadística y servidor local
└── src/                        # Plantilla HTML/JS de la interfaz
```

Al importar y procesar datos se crearán localmente las carpetas `datos/` e `informe_actual/` junto con `entradas.json` (`.gitignore` excluye `datos/originales/`, `datos/cache/`, `.work/`, `.venv/` y `__pycache__/`).

---

## 6. Alcance científico

- **Protocolos**: chirp (siete fases), barras en movimiento (ocho direcciones), tablero e imágenes naturales (`nd4`).
- **Inferencia**: bins binarios de 20 ms y exposición común en múltiplos de 80 ms. Correlación residual global con cota de Hoeffding y ajuste Benjamini–Yekutieli (BY); correlación cruzada en 11 retardos (±100 ms) con Bonferroni en retardos y BY entre parejas. En fases de chirp se incluye además Benjamini–Hochberg (BH) como sensibilidad.
- **Comparaciones entre grupos**: unidad biológica = individuo; permutaciones dentro de estratos para `S`, `S-G`, `G`, `G-H` y `G-M`; Welch–Satterthwaite para interacción `I`; ANOVA por permutación para ómnibus `O`; IC95% bootstrap dentro de celdas (10.000 remuestreos).
- **Interpretación**: las aristas representan asociaciones estadísticas funcionales y no conexiones sinápticas demostradas.
