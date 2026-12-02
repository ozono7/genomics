# ==========================================================================
# Lección 02. Control de calidad: FastQC y Trim Galore
# ==========================================================================
# Autor: Dr. José Juan Torres Martínez
# Docente de Ciencias Químicas
# Universidad Autónoma de San Luis Potosí (UASLP)
# México
#
# Material académico para estudiantes
# Serie "Genomics" — Lección 02
#
# Descripción: antes de ensamblar hay que revisar las lecturas. El
#   secuenciador se equivoca en algunas bases, y las lecturas traen
#   adaptadores y colas de baja calidad que estorban al ensamblador.
#   En esta lección se revisa la calidad de las lecturas con FastQC,
#   se lee su reporte módulo por módulo y se limpian las lecturas con
#   Trim Galore, sobre las mismas lecturas públicas de GAGE-B de la
#   lección 01.
#
# Objetivos de aprendizaje:
#   - Explicar qué es la calidad Phred y qué significa Q20 y Q30.
#   - Leer un reporte de FastQC: calidad por base, calidad por
#     lectura, contenido de GC, contenido por base, bases N,
#     longitud, duplicación, secuencias sobrerrepresentadas y
#     adaptadores.
#   - Explicar qué hace Trim Galore y qué parámetros usa: recorte
#     de adaptadores, recorte por calidad y longitud mínima.
#   - Calcular la calidad media por base desde el archivo FASTQ y
#     comprobar que coincide con la de FastQC.
#   - Limpiar lecturas en R con las reglas de Trim Galore y medir
#     qué cambia: lecturas que se quedan, longitud media y calidad
#     por base antes y después.
#
# Datos: lecturas_ejemplo_R1.fastq, en esta misma carpeta. Son las
#   primeras 2,000 lecturas R1 de la corrida SRR315382, del estudio
#   GAGE-B (Magoc y colaboradores, 2013, Bioinformatics 29:1718-1725,
#   doi:10.1093/bioinformatics/btt273, PMC3702249). SRR315382 es
#   Mycobacteroides abscessus 6G-0125-R (estudio SRA043447), genoma
#   de referencia NC_010394, contenido de GC de 64 por ciento,
#   cobertura de alrededor de 100x, lecturas pareadas de 99 pares
#   de bases. El archivo fastqc_antes_data.txt, en esta misma
#   carpeta, es el reporte de texto que produce FastQC 0.12.1 al
#   correrlo sobre ese archivo.
#
#   Las otras dos corridas del estudio GAGE-B, usadas en la
#   lección 01, son SRR522244 (Cereibacter sphaeroides 2.4.1,
#   estudio SRR522244, GC 69 por ciento, lecturas de 101 pares de
#   bases) y SRR227312 (Vibrio cholerae CP1032(5), estudio
#   SRA037376, GC 48 por ciento, lecturas de 99 pares de bases).
#   Los tres genomas de referencia están en GenBank: M. abscessus
#   ATCC 19977 NC_010394; C. sphaeroides 2.4.1 NC_007488,
#   NC_007489, NC_007490, NC_007493, NC_007494, NC_009007,
#   NC_009008; V. cholerae N16961 NC_002505, NC_002506.
#
#   Para descargar las lecturas completas con SRA Toolkit:
#     fasterq-dump --split-files SRR315382
#     fasterq-dump --split-files SRR522244
#     fasterq-dump --split-files SRR227312
#   Las lecturas limpias y submuestreadas a 100x están también en
#   el sitio de GAGE-B: http://ccb.jhu.edu/gage_b
#   Y los archivos FASTQ originales están en ENA:
#     https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR315/SRR315382/SRR315382_1.fastq.gz
#     https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR522/SRR522244/SRR522244_1.fastq.gz
#     https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR227/SRR227312/SRR227312_1.fastq.gz
#   El archivo de ejemplo de esta lección es el principio del
#   primer archivo de esa lista: las primeras 2,000 lecturas R1
#   de SRR315382, sin comprimir para que se pueda abrir y leer.
#
#   FastQC y Trim Galore se instalan con conda (el procedimiento
#   está en el curso de Batch Unix, lecciones 12 y 13):
#     conda install -c bioconda fastqc trim-galore
#   Con las lecturas descargadas, el reporte de FastQC se genera
#   así (lecturas pareadas, corrida SRR315382):
#     fastqc SRR315382_1.fastq.gz SRR315382_2.fastq.gz -o reporte_fastqc
#   Y la limpieza con Trim Galore así:
#     trim_galore --quality 20 --phred33 --length 36 --paired \
#       SRR315382_1.fastq.gz SRR315382_2.fastq.gz
#   Trim Galore escribe las lecturas limpias en archivos nuevos
#   con el sufijo _val_1.fq.gz y _val_2.fq.gz, y un reporte de
#   recorte con el sufijo _trimming_report.txt.
# ==========================================================================

# --------------------------------------------------------------------------
# 1. Cargar paquetes
# --------------------------------------------------------------------------
library(ggplot2)
library(dplyr)
library(readr)
library(scales)

Sys.setlocale("LC_ALL", "C.UTF-8")

# Carpeta del script: los datos y las figuras viven junto a este archivo.
args <- commandArgs(trailingOnly = FALSE)
archivo <- grep("--file=", args, value = TRUE)
if (length(archivo) > 0) {
  carpeta <- dirname(sub("--file=", "", archivo[1]))
} else {
  carpeta <- getwd()
}
setwd(carpeta)

# --------------------------------------------------------------------------
# 2. Qué es la calidad Phred
# --------------------------------------------------------------------------
# Cada base que lee el secuenciador lleva una calidad Phred, un número
# que dice qué tan probable es que esa base esté mal leída. La calidad
# Phred Q se define a partir de la probabilidad de error P con la
# fórmula Q = -10 * log10(P). Al revés, P = 10^(-Q / 10). Así:
#   - Q10 significa 1 error por cada 10 bases (P = 0.1).
#   - Q20 significa 1 error por cada 100 bases (P = 0.01).
#   - Q30 significa 1 error por cada 1,000 bases (P = 0.001).
#   - Q40 significa 1 error por cada 10,000 bases (P = 0.0001).
# En un archivo FASTQ la calidad se guarda como un carácter por base:
# el código ASCII del carácter menos 33 da el valor Q (codificación
# Sanger o Phred+33, la que usan los datos de Illumina actuales). Por
# ejemplo, el carácter "?" tiene código ASCII 63, así que Q = 63 - 33
# = 30; el carácter "H" tiene código ASCII 72, así que Q = 39; el
# carácter "#" tiene código ASCII 35, así que Q = 2.
#
# FastQC (Andrews, 2010; https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)
# es la herramienta que resume la calidad de un archivo FASTQ en un
# reporte con varios módulos. Cada módulo recibe una calificación:
# pass (bien), warn (revisar) o fail (problema). Trim Galore
# (Krueger, https://www.bioinformatics.babraham.ac.uk/projects/trim_galore/)
# es la herramienta que limpia las lecturas: quita los adaptadores y
# recorta las colas de baja calidad. Por dentro usa Cutadapt para el
# recorte y puede correr FastQC sobre el resultado. Las dos se instalan
# con conda, como se indica en el encabezado de esta lección.

# Tabla de calidades Phred y su probabilidad de error, calculada
# desde la definición Q = -10 * log10(P).
tabla_phred <- data.frame(
  Q = c(10, 20, 30, 40),
  prob_error = 10^(-c(10, 20, 30, 40) / 10),
  una_de_cada = c(10, 100, 1000, 10000)
)
print(tabla_phred)

# --------------------------------------------------------------------------
# 3. Leer el reporte de FastQC
# --------------------------------------------------------------------------
# fastqc_antes_data.txt es el reporte de texto de FastQC 0.12.1 sobre
# las 2,000 lecturas de ejemplo. Cada módulo empieza con una línea
# ">>Nombre del módulo" seguida de su calificación, y termina con
# ">>END_MODULE". La función siguiente extrae las líneas de un módulo
# y las convierte en una tabla.
leer_modulo_fastqc <- function(lineas, nombre) {
  inicio <- grep(paste0(">>", nombre, "\t"), lineas, fixed = TRUE)
  fin_rel <- grep(">>END_MODULE", lineas[(inicio + 1):length(lineas)], fixed = TRUE)[1]
  fin <- inicio + fin_rel
  bloque <- lineas[(inicio + 1):(fin - 1)]
  bloque <- bloque[!grepl("^#", bloque)]
  if (length(bloque) == 0) return(NULL)
  datos <- read.table(text = paste(bloque, collapse = "\n"),
                      header = FALSE, sep = "\t", stringsAsFactors = FALSE,
                      comment.char = "", quote = "")
  datos
}

lineas_fastqc <- readLines("fastqc_antes_data.txt")

# Estadísticas básicas del reporte: número de lecturas, longitud y GC.
basicas <- leer_modulo_fastqc(lineas_fastqc, "Basic Statistics")
print(basicas)

# --------------------------------------------------------------------------
# 4. Calidad por base según FastQC
# --------------------------------------------------------------------------
# El módulo "Per base sequence quality" da, para cada posición de la
# lectura, la calidad media, la mediana, los cuartiles y los
# percentiles 10 y 90. FastQC agrupa las posiciones de 10 en adelante
# de dos en dos (10-11, 12-13, ...) para que la tabla sea más corta.
# Aquí se toma el punto medio de cada intervalo como posición.
calidad_base <- leer_modulo_fastqc(lineas_fastqc, "Per base sequence quality")
colnames(calidad_base) <- c("base", "media", "mediana", "q1", "q3", "p10", "p90")
calidad_base <- calidad_base %>%
  mutate(posicion = sapply(strsplit(as.character(base), "-"), function(x) {
    mean(as.numeric(x))
  })) %>%
  select(posicion, media, mediana, q1, q3, p10, p90)
print(calidad_base)

# Valores que se usan después: calidad media en la primera base, en
# la última base y en todo el archivo, y la calidad media del
# percentil 10 en la última base (el 10 por ciento peor de las
# lecturas en esa posición).
cat("Calidad media en la base 1:", calidad_base$media[1], "\n")
cat("Calidad media en la última base:",
    calidad_base$media[nrow(calidad_base)], "\n")
cat("Calidad media de todo el archivo:",
    round(mean(calidad_base$media), 2), "\n")
cat("Percentil 10 en la última base:",
    calidad_base$p10[nrow(calidad_base)], "\n")

# --------------------------------------------------------------------------
# 5. Calidad por lectura, GC por lectura y adaptadores según FastQC
# --------------------------------------------------------------------------
# El módulo "Per sequence quality scores" cuenta cuántas lecturas
# tienen cada calidad media. El módulo "Per sequence GC content"
# cuenta cuántas lecturas tienen cada porcentaje de GC. El módulo
# "Adapter Content" da, para cada posición, qué porcentaje de las
# lecturas trae cada adaptador. El módulo "Per base sequence content"
# da, para cada posición, qué porcentaje de las bases es G, A, T o C.
calidad_lectura <- leer_modulo_fastqc(lineas_fastqc, "Per sequence quality scores")
colnames(calidad_lectura) <- c("calidad_media", "lecturas")
gc_lectura <- leer_modulo_fastqc(lineas_fastqc, "Per sequence GC content")
colnames(gc_lectura) <- c("gc_pct", "lecturas")
adaptadores <- leer_modulo_fastqc(lineas_fastqc, "Adapter Content")
colnames(adaptadores) <- c("posicion", "illumina_universal", "small_rna_3",
                           "small_rna_5", "nextera", "polya", "polyg")
contenido_base <- leer_modulo_fastqc(lineas_fastqc, "Per base sequence content")
colnames(contenido_base) <- c("base", "G", "A", "T", "C")

# Cuántas lecturas tienen calidad media menor que 20, y cuál es el
# contenido máximo de adaptador en cualquier posición.
cat("Lecturas con calidad media menor que 20:",
    sum(calidad_lectura$lecturas[calidad_lectura$calidad_media < 20]), "\n")
cat("Lecturas con calidad media menor que 30:",
    sum(calidad_lectura$lecturas[calidad_lectura$calidad_media < 30]), "\n")
cat("Contenido máximo de adaptador Illumina universal:",
    max(adaptadores$illumina_universal), "por ciento\n")
cat("Posición del máximo de adaptador:",
    adaptadores$posicion[which.max(adaptadores$illumina_universal)], "\n")

# Contenido de cada base en la primera posición y en la posición 20,
# para ver el sesgo del inicio de la lectura.
print(contenido_base[1, ])
print(contenido_base[contenido_base$base == "20-21", ])

# --------------------------------------------------------------------------
# 6. Leer el FASTQ en R y calcular la calidad por base desde cero
# --------------------------------------------------------------------------
# Un archivo FASTQ tiene cuatro líneas por lectura: el encabezado (que
# empieza con @), la secuencia, una línea con + y la cadena de
# calidades, con un carácter por base. Aquí se lee el archivo y se
# convierte cada carácter de calidad en su valor Q (código ASCII
# menos 33).
leer_fastq <- function(archivo_fastq) {
  lineas <- readLines(archivo_fastq)
  n <- length(lineas) / 4
  encabezados <- lineas[seq(1, length(lineas), by = 4)]
  secuencias <- lineas[seq(2, length(lineas), by = 4)]
  calidades <- lineas[seq(4, length(lineas), by = 4)]
  list(n = n, encabezados = encabezados,
       secuencias = secuencias, calidades = calidades)
}

# Matriz de calidades: una fila por lectura y una columna por base.
# Las lecturas de distinta longitud se rellenan con NA al final.
matriz_calidades <- function(calidades) {
  longitudes <- nchar(calidades)
  max_lon <- max(longitudes)
  mat <- matrix(NA_integer_, nrow = length(calidades), ncol = max_lon)
  for (i in seq_along(calidades)) {
    mat[i, 1:longitudes[i]] <-
      as.integer(charToRaw(calidades[i])) - 33L
  }
  mat
}

fq <- leer_fastq("lecturas_ejemplo_R1.fastq")
cat("Lecturas en el archivo:", fq$n, "\n")
cat("Longitud de las lecturas:",
    paste(unique(nchar(fq$secuencias)), collapse = ", "), "pb\n")

mat_q <- matriz_calidades(fq$calidades)
calidad_base_r <- data.frame(
  posicion = 1:ncol(mat_q),
  media = colMeans(mat_q, na.rm = TRUE)
)

# Comprobación: la calidad media por base calculada en R desde el
# FASTQ debe coincidir con la del reporte de FastQC. FastQC agrupa
# las posiciones de 10 en adelante de dos en dos (10-11, 12-13, ...),
# así que se agrupa el cálculo de R de la misma forma antes de
# comparar: las posiciones 1 a 9 van solas y cada par siguiente
# forma un grupo.
comparar <- calidad_base_r %>%
  mutate(grupo = ifelse(posicion < 10, posicion, 10 + (posicion - 10) %/% 2)) %>%
  group_by(grupo) %>%
  summarise(media_r = mean(media), .groups = "drop")
cat("Diferencia máxima entre R y FastQC (calidad media por base):",
    round(max(abs(comparar$media_r - calidad_base$media)), 4), "\n")

# --------------------------------------------------------------------------
# 7. Contenido de GC y adaptadores calculados desde el FASTQ
# --------------------------------------------------------------------------
# El contenido de GC de una lectura es el porcentaje de sus bases
# que son G o C. Se calcula base por base desde las secuencias.
gc_por_lectura <- sapply(fq$secuencias, function(s) {
  letras <- strsplit(s, "", fixed = TRUE)[[1]]
  100 * mean(letras %in% c("G", "C"))
})
cat("GC medio de las lecturas:",
    round(mean(gc_por_lectura), 1), "por ciento\n")
cat("GC mínimo y máximo por lectura:",
    round(min(gc_por_lectura), 1), "a",
    round(max(gc_por_lectura), 1), "por ciento\n")

# El adaptador universal de Illumina es AGATCGGAAGAGC. Se busca en
# cada lectura; una lectura lo trae cuando el fragmento secuenciado
# era más corto que la lectura y el secuenciador siguió leyendo
# dentro del adaptador.
adaptador <- "AGATCGGAAGAGC"
tiene_adaptador <- grepl(adaptador, fq$secuencias, fixed = TRUE)
cat("Lecturas con el adaptador universal completo:",
    sum(tiene_adaptador), "de", fq$n, "\n")

# --------------------------------------------------------------------------
# 8. Limpieza con las reglas de Trim Galore
# --------------------------------------------------------------------------
# Trim Galore con los parámetros del encabezado hace tres cosas, en
# este orden, a cada lectura:
#   1. Quita el adaptador: si la lectura trae el adaptador (o su
#      principio, de 10 bases o más, al final de la lectura), corta
#      la lectura ahí y se queda solo con lo anterior.
#   2. Recorta por calidad (--quality 20): quita las bases del
#      extremo 3' con calidad menor que 20, hasta llegar a una base
#      con calidad 20 o más.
#   3. Descarta la lectura si queda más corta que 36 bases
#      (--length 36).
# La función siguiente aplica esas tres reglas a cada lectura del
# archivo de ejemplo, con la calidad ya convertida a números.
limpiar_lectura <- function(secuencia, calidad_q, adaptador, q_min = 20,
                            lon_min = 36) {
  n <- nchar(secuencia)
  # 1. Adaptador completo en cualquier posición.
  pos <- regexpr(adaptador, secuencia, fixed = TRUE)[1]
  if (pos > 0) {
    n <- pos - 1
  } else {
    # Adaptador parcial al final: el principio del adaptador, de 10
    # bases o más, pegado al extremo 3' de la lectura.
    for (k in (nchar(adaptador) - 1):10) {
      if (substr(secuencia, n - k + 1, n) == substr(adaptador, 1, k)) {
        n <- n - k
        break
      }
    }
  }
  if (n <= 0) return(list(secuencia = "", calidad_q = integer(0)))
  secuencia <- substr(secuencia, 1, n)
  calidad_q <- calidad_q[1:n]
  # 2. Recorte por calidad en el extremo 3'.
  buenas <- which(calidad_q >= q_min)
  if (length(buenas) == 0) return(list(secuencia = "", calidad_q = integer(0)))
  ultimo <- max(buenas)
  secuencia <- substr(secuencia, 1, ultimo)
  calidad_q <- calidad_q[1:ultimo]
  # 3. Longitud mínima.
  if (nchar(secuencia) < lon_min) {
    return(list(secuencia = "", calidad_q = integer(0)))
  }
  list(secuencia = secuencia, calidad_q = calidad_q)
}

limpias <- lapply(seq_len(fq$n), function(i) {
  limpiar_lectura(fq$secuencias[i], mat_q[i, ], adaptador)
})
conservadas <- sapply(limpias, function(x) nchar(x$secuencia) > 0)
longitud_despues <- sapply(limpias[conservadas],
                           function(x) nchar(x$secuencia))
cat("Lecturas conservadas después de la limpieza:",
    sum(conservadas), "de", fq$n, "\n")
cat("Lecturas descartadas:",
    sum(!conservadas), "\n")
cat("Longitud media después de la limpieza:",
    round(mean(longitud_despues), 1), "pb\n")
cat("Longitud mínima y máxima después de la limpieza:",
    min(longitud_despues), "a", max(longitud_despues), "pb\n")
cat("Bases eliminadas en total (recorte + lecturas descartadas):",
    sum(nchar(fq$secuencias)) - sum(longitud_despues), "\n")

# Se escribe el FASTQ limpio, con las mismas calidades recortadas.
# Los caracteres de calidad se reconstruyen sumando 33 al valor Q.
escribir_fastq <- function(archivo, encabezados, limpias, conservadas) {
  con <- file(archivo, open = "wt")
  for (i in which(conservadas)) {
    writeLines(encabezados[i], con)
    writeLines(limpias[[i]]$secuencia, con)
    writeLines("+", con)
    writeLines(intToUtf8(limpias[[i]]$calidad_q + 33L), con)
  }
  close(con)
}
escribir_fastq("lecturas_ejemplo_R1_trim.fastq",
               fq$encabezados, limpias, conservadas)

# Calidad media por base después de la limpieza, calculada igual que
# antes, desde el FASTQ limpio.
mat_q_trim <- matrix(NA_integer_, nrow = sum(conservadas),
                     ncol = max(longitud_despues))
fila <- 0
for (i in which(conservadas)) {
  fila <- fila + 1
  mat_q_trim[fila, 1:longitud_despues[fila]] <- limpias[[i]]$calidad_q
}
calidad_despues <- data.frame(
  posicion = 1:ncol(mat_q_trim),
  media = colMeans(mat_q_trim, na.rm = TRUE)
)
cat("Calidad media en la última base después de la limpieza:",
    round(calidad_despues$media[nrow(calidad_despues)], 2), "\n")
cat("Calidad media de todo el archivo después de la limpieza:",
    round(mean(calidad_despues$media, na.rm = TRUE), 2), "\n")

# Tabla de calidad por base antes y después, para guardarla junto
# con las figuras.
calidad_antes_despues <- calidad_base_r %>%
  rename(media_antes = media) %>%
  left_join(calidad_despues %>% rename(media_despues = media),
            by = "posicion")
write_csv(calidad_antes_despues, "datos_calidad_base.csv")

# --------------------------------------------------------------------------
# 9. Paleta y tema
# --------------------------------------------------------------------------
# Paleta EVA-01 (Publication Light) + acentos de contraste EVA-02.
eva_control <- "#90EE90"
eva_purpura <- "#8E7CC3"
eva_magenta <- "#FF1493"
eva_violeta <- "#5E4396"
eva_lavanda <- "#C5B4E3"
eva_ambar   <- "#FF9F1C"
eva_gris    <- "#BDBDBD"
eva_rojo02  <- "#E63946"
eva_naranja <- "#FF6B00"
eva_tinta   <- "#1A1A1A"
eva_subtxt  <- "#4A4A4A"

col_antes   <- eva_rojo02
col_despues <- eva_purpura

# Tema común de publicación: marco negro nítido, cuadrícula mayor punteada,
# sin cuadrícula menor, títulos centrados y títulos de ejes en negrita.
tema_publicacion <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 13, hjust = 0.5, color = eva_tinta),
    plot.subtitle = element_text(size = 10.5, hjust = 0.5, color = eva_subtxt),
    plot.title.position = "plot",
    axis.title = element_text(face = "bold", size = 12, color = eva_tinta),
    axis.text = element_text(size = 11, color = eva_tinta),
    axis.ticks = element_line(color = eva_tinta, linewidth = 0.5),
    panel.border = element_rect(color = eva_tinta, fill = NA, linewidth = 0.7),
    panel.grid.major = element_line(color = "gray84", linetype = "dotted", linewidth = 0.45),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 11, color = eva_tinta),
    legend.text = element_text(size = 11, color = eva_tinta),
    plot.margin = margin(10, 14, 10, 10)
  )

# --------------------------------------------------------------------------
# 10. Figura 1 — Calidad media por base antes de limpiar
# --------------------------------------------------------------------------
# El eje horizontal es la posición dentro de la lectura, en pares de
# bases (pb), y el eje vertical es la calidad media Phred, un número
# sin unidades: Q30 significa 1 error por cada 1,000 bases y Q20
# significa 1 error por cada 100 bases.
p1 <- ggplot(calidad_base, aes(x = posicion, y = media)) +
  geom_hline(yintercept = 30, linetype = "dashed", color = eva_violeta, linewidth = 0.65) +
  geom_hline(yintercept = 20, linetype = "dashed", color = eva_naranja, linewidth = 0.65) +
  geom_line(color = eva_purpura, linewidth = 1.05) +
  geom_point(shape = 21, fill = eva_purpura, color = eva_tinta, size = 2.1, stroke = 0.45) +
  annotate("text", x = 97, y = 30.8, label = "Q30", size = 3.5, hjust = 1,
           fontface = "bold", color = eva_violeta) +
  annotate("text", x = 97, y = 20.8, label = "Q20", size = 3.5, hjust = 1,
           fontface = "bold", color = eva_naranja) +
  scale_y_continuous(limits = c(18, 40), expand = expansion(mult = c(0.02, 0.04))) +
  labs(
    title = expression(bold("Calidad media por base antes de limpiar (") * bolditalic("M. abscessus") * bold(")")),
    subtitle = expression("Corrida SRR315382 (GAGE-B), " * italic("n") * " = 2,000 lecturas R1 (reporte FastQC)"),
    x = "Posición en la lectura (pb)",
    y = expression(bold("Calidad media Phred (") * bolditalic("Q") * bold(")"))
  ) +
  tema_publicacion

ggsave("figura1_calidad_por_base.png", p1, width = 9, height = 5.2, dpi = 300, bg = "white")

# Interpretación
# La Figura 1 muestra la calidad media por base de las 2,000 lecturas
# de ejemplo, según el reporte de FastQC. El eje horizontal es la
# posición dentro de la lectura, en pares de bases (pb), de la base 1
# a la base 99, y el eje vertical es la calidad media Phred, un número
# sin unidades: Q30 significa 1 error por cada 1,000 bases y Q20
# significa 1 error por cada 100 bases. La calidad empieza en 37.68
# en la base 1 y baja poco a poco hasta 26.02 en la base 99: las bases
# del final de la lectura se leen peor que las del principio, que es
# el patrón habitual en Illumina. La calidad media de todo el archivo
# es 34.96 y nunca baja de Q20, así que FastQC califica este módulo
# como pass. Pero la media esconde lo peor: en la base 99, el
# percentil 10 es 2, es decir, el 10 por ciento de las lecturas tiene
# en esa posición una calidad de 2 o menos, que es casi seguro un
# error. Por eso el recorte por calidad se hace en el extremo 3' de
# cada lectura, donde están esas bases malas.

# --------------------------------------------------------------------------
# 11. Figura 2 — Calidad por base antes y después de limpiar
# --------------------------------------------------------------------------
p2 <- ggplot(calidad_antes_despues, aes(x = posicion)) +
  geom_hline(yintercept = 30, linetype = "dashed", color = eva_violeta, linewidth = 0.65) +
  geom_hline(yintercept = 20, linetype = "dashed", color = eva_naranja, linewidth = 0.65) +
  geom_line(aes(y = media_antes, color = "Antes"), linewidth = 1.05) +
  geom_line(aes(y = media_despues, color = "Después"), linewidth = 1.05) +
  annotate("text", x = 97, y = 30.8, label = "Q30", size = 3.5, hjust = 1,
           fontface = "bold", color = eva_violeta) +
  annotate("text", x = 97, y = 20.8, label = "Q20", size = 3.5, hjust = 1,
           fontface = "bold", color = eva_naranja) +
  scale_color_manual(values = c("Antes" = col_antes, "Después" = col_despues),
                     name = "Etapa") +
  scale_y_continuous(limits = c(18, 40), expand = expansion(mult = c(0.02, 0.04))) +
  labs(
    title = "Calidad media por base antes y después de la limpieza",
    subtitle = expression("Reglas de Trim Galore (" * italic("Q") * " >= 20, longitud mínima 36 pb) en SRR315382"),
    x = "Posición en la lectura (pb)",
    y = expression(bold("Calidad media Phred (") * bolditalic("Q") * bold(")"))
  ) +
  tema_publicacion

ggsave("figura2_calidad_antes_despues.png", p2, width = 9, height = 5.2, dpi = 300, bg = "white")

# Interpretación
# La Figura 2 compara la calidad media por base antes y después de
# limpiar las lecturas con las reglas de Trim Galore. El eje
# horizontal es la posición dentro de la lectura, en pares de bases
# (pb), de la base 1 a la base 99, y el eje vertical es la calidad
# media Phred, un número sin unidades: Q30 significa 1 error por
# cada 1,000 bases y Q20 significa 1 error por cada 100 bases. Antes
# de limpiar, la calidad baja de 37.68 en la base 1 a 26.02 en la
# base 99. Después de limpiar, la calidad en la base 1 queda en
# 37.73, casi igual, pero en la base 99 sube a 34.06: las bases malas
# del extremo 3' se recortaron y las que quedan son las buenas. La
# curva de después nunca baja de Q30 en ninguna posición: su valor
# más bajo es 33.22, en la posición 75. La calidad media de todo el
# archivo sube de 34.96 a 36.06. La limpieza no sube la calidad de
# las bases que ya eran buenas; quita las bases malas del final,
# que son las que más errores aportarían al ensamblaje.

# --------------------------------------------------------------------------
# 12. Figura 3 — Contenido de GC por lectura
# --------------------------------------------------------------------------
# El eje horizontal es el contenido de GC de cada lectura, en por
# ciento, y el eje vertical es el número de lecturas con ese
# contenido de GC. La línea vertical marca el contenido de GC del
# genoma de referencia, 64 por ciento.
gc_medio <- mean(gc_por_lectura)
p3 <- ggplot(gc_lectura, aes(x = gc_pct, y = lecturas)) +
  geom_col(fill = eva_purpura, color = eva_tinta, linewidth = 0.25, width = 0.85) +
  geom_vline(xintercept = 64, linetype = "dashed", color = eva_tinta, linewidth = 0.7) +
  geom_vline(xintercept = gc_medio, color = eva_magenta, linewidth = 0.95) +
  annotate("text", x = 66.0, y = max(gc_lectura$lecturas) * 1.05,
           label = "GC del genoma: 64.0%", size = 3.5, hjust = 0,
           fontface = "bold", color = eva_tinta) +
  annotate("text", x = 62.0, y = max(gc_lectura$lecturas) * 1.05,
           label = sprintf("GC medio: %.1f%%", gc_medio), size = 3.5, hjust = 1,
           fontface = "bold", color = eva_magenta) +
  scale_y_continuous(labels = label_comma(), expand = expansion(mult = c(0, 0.16))) +
  labs(
    title = expression(bold("Contenido de GC por lectura (") * bolditalic("M. abscessus") * bold(")")),
    subtitle = expression("Distribución de FastQC sobre " * italic("n") * " = 2,000 lecturas R1 (SRR315382)"),
    x = "Contenido de GC por lectura (%)",
    y = "Lecturas"
  ) +
  tema_publicacion

ggsave("figura3_contenido_gc.png", p3, width = 9, height = 5.2, dpi = 300, bg = "white")

# Interpretación
# La Figura 3 muestra cuántas lecturas tienen cada porcentaje de GC,
# según el reporte de FastQC. El eje horizontal es el contenido de GC
# de cada lectura, en por ciento, y el eje vertical es el número de
# lecturas con ese contenido de GC. La distribución tiene forma de
# campana, centrada en 63.9 por ciento, que es el GC medio calculado
# desde el FASTQ, y casi coincide con el 64 por ciento del genoma de
# referencia de Mycobacteroides abscessus, marcado con la línea
# discontinua. La mayoría de las lecturas cae entre 55 y 72 por
# ciento de GC, y solo unas pocas bajan de 50 por ciento. Una
# distribución de GC en forma de campana y centrada en el GC del
# genoma indica que las lecturas vienen de ese genoma y no de una
# contaminación: si las lecturas vinieran de otro organismo con otro
# GC, la campana estaría en otro sitio o habría dos campanas. FastQC
# califica este módulo como pass.

# --------------------------------------------------------------------------
# 13. Figura 4 — Longitud de las lecturas después de limpiar
# --------------------------------------------------------------------------
longitudes_trim <- data.frame(longitud = longitud_despues)
p4 <- ggplot(longitudes_trim, aes(x = longitud)) +
  geom_histogram(binwidth = 5, fill = eva_purpura, color = eva_tinta, linewidth = 0.35) +
  geom_vline(xintercept = 99, linetype = "dashed", color = eva_magenta, linewidth = 0.8) +
  annotate("text", x = 97.5, y = Inf, label = "Longitud original: 99 pb",
           size = 3.5, hjust = 1, vjust = 1.8, fontface = "bold", color = eva_magenta) +
  scale_y_continuous(labels = label_comma(), expand = expansion(mult = c(0, 0.12))) +
  labs(
    title = "Longitud de las lecturas después de limpiar",
    subtitle = bquote("Lecturas conservadas (" * italic("n") * " = " * .(comma(sum(conservadas))) * ") tras recorte de adaptador y calidad (Trim Galore)"),
    x = "Longitud de la lectura después de limpiar (pb)",
    y = "Lecturas"
  ) +
  tema_publicacion

ggsave("figura4_longitud_despues.png", p4, width = 9, height = 5.2, dpi = 300, bg = "white")

# Interpretación
# La Figura 4 muestra la longitud de las 1,991 lecturas que quedan
# después de limpiar, de las 2,000 iniciales: 9 lecturas se
# descartaron por quedar más cortas que 36 pares de bases. El eje
# horizontal es la longitud de la lectura después de limpiar, en
# pares de bases (pb), y el eje vertical es el número de lecturas
# con esa longitud. Antes de limpiar, las 2,000 lecturas medían 99
# pb. Después, la longitud media es 95.2 pb y la mayoría conserva
# casi toda la lectura: 1,463 lecturas quedan con los 99 pb
# completos y 1,621 quedan con 95 pb o más. Solo 39 lecturas quedan
# con menos de 60 pb. El recorte quita poco porque las lecturas
# eran buenas: solo se cortaron las colas de baja calidad del
# extremo 3' y 4 lecturas traían el adaptador universal completo.
# En un archivo con más adaptador o peor calidad, la limpieza
# recortaría más y descartaría más lecturas, y esta misma figura
# lo mostraría con una cola más larga hacia la izquierda.

# --------------------------------------------------------------------------
# 14. Qué aprendimos
# --------------------------------------------------------------------------
# - La calidad Phred Q dice qué tan probable es que una base esté
#   mal leída: Q20 es 1 error por cada 100 bases y Q30 es 1 error
#   por cada 1,000 bases. En el FASTQ se guarda como un carácter
#   por base, con Q igual al código ASCII del carácter menos 33.
# - FastQC resume la calidad de un archivo FASTQ en módulos con
#   calificación pass, warn o fail. En estas lecturas, la calidad
#   por base, la calidad por lectura, el contenido de GC y los
#   adaptadores pasan, y solo el contenido por base queda en fail
#   por el sesgo de las primeras bases, que es el sesgo habitual
#   del cebador aleatorio y no un motivo para descartar las
#   lecturas.
# - La calidad media por base baja del principio al final de la
#   lectura: en este ejemplo, de 37.68 en la base 1 a 26.02 en la
#   base 99. La media esconde las peores bases: en la base 99, el
#   10 por ciento de las lecturas tiene calidad 2 o menos.
# - La calidad media por base calculada en R desde el FASTQ
#   coincide con la del reporte de FastQC: es el mismo cálculo, y
#   por eso se puede reproducir y comprobar.
# - Trim Galore limpia en tres pasos: quita el adaptador, recorta
#   las bases del extremo 3' con calidad menor que 20 y descarta
#   las lecturas que quedan más cortas que 36 bases. En este
#   ejemplo casi no hay adaptador (el máximo es 0.2 por ciento en
#   la base 88 y solo 4 lecturas traen el adaptador completo), así
#   que la limpieza recorta sobre todo colas de baja calidad: se
#   conservan 1,991 de las 2,000 lecturas, la longitud media queda
#   en 95.2 pares de bases y la calidad media del archivo sube de
#   34.96 a 36.06.
# - El contenido de GC por lectura tiene forma de campana centrada
#   en el GC del genoma (64 por ciento): las lecturas vienen del
#   genoma que se quiere ensamblar.
# - En la próxima lección se comparan los ensambladores ABySS,
#   MEGAHIT, SPAdes y Unicycler sobre estas lecturas ya limpias.
