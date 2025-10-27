##############################################
#Interaccion del genotipo agresivo de cancer de mama en condiciones de hiperglucemia 
#Proyecto de introduccion a R
##############################################

#Introduccion 
#En México, el cáncer de mama se encuentra entre las principales causas de mortalidad por neoplasias malignas, mientras que la diabetes mellitus (DM) representa una de las principales causas de muerte general. Ambas enfermedades comparten rutas metabólicas y de señalización que podrían influir mutuamente, lo que motiva la necesidad de entender su interacción a nivel molecular. Se plantea que la diabetes mellitus incrementa la agresividad del cáncer de mama al activar vías compartidas de señalización y metabolismo celular, lo que da lugar a fenotipos tumorales más agresivo. Para comprobarlo, se analizaron tumores de ratonas diabéticas mediante analisi de microarreglos, para posteriormente ver la interaccion de los genes obtenidos en el antes mencionado. Obteniendo ese interactoma podemos visualizar la relacion y cercania de los genes expresados en las condiciones experimetales.

#Preguntas de Investigacion 
#1.  ¿Cuál es la distribución global de la incidencia del cáncer de mama?
#2.  ¿Cuáles son los genes más significativamente **UP** y **DOWN** regulados en el genotipo agresivo de cáncer de mama bajo hiperglucemia?
#3.  ¿Cómo interactúan los genes diferencialmente expresados (DEGs) para formar una red de interacción proteína-proteína (PPI)?

#MAPA
install.packages("dbplyr")
install.packages("readxl")
install.packages("tidyverse")
install.packages("rnaturalearth")
install.packages("sf")
library(tidyverse)
library(rnaturalearth)
library(sf)
library(readxl)
library(dbplyr)


datos_global <- read_excel("breastglobal.xlsx")
# Limpieza de datos 

Limpieza_datos <- datos_global %>%
  #Renombrar columnas para facilitar el manejo.
  # "iso_a3" es el código estándar para unir los datos a los límites geográficos del mapa.
  rename(
    iso_a3 = "Alpha 3 code",
    tasa_cruda = "Crude rate per 100 000"
  ) %>%
  #Convertir la tasa de incidencia (tasa_cruda) a numérica.
  # Fundamental para poder mapear la variable a una escala de color en ggplot.
  mutate(tasa_cruda = as.numeric(tasa_cruda)) %>%
  select(iso_a3, tasa_cruda) %>% 
  filter(!is.na(tasa_cruda))

# Preparación y Creación del Mapa 
mapa <- ne_countries(scale = "medium", returnclass = "sf") %>%
  select(iso_a3, geometry)

datos_para_mapa <- mapa %>%
  left_join(Limpieza_datos, by = "iso_a3")

mapa_cancer <- ggplot(data = datos_para_mapa) +
  geom_sf(aes(fill = tasa_cruda),
          color = "gray80", 
          linewidth = 0.2) +
  scale_fill_gradient(name = "Tasa Bruta por 100,000",
                      low = "lightpink", 
                      high = "deeppink4", 
                      na.value = "gray90", 
                      guide = guide_colorbar(title.position = "top", title.hjust = 0.5)) +
  labs(
    title = "Distribución Global de la Incidencia del Cáncer de Mama",
    subtitle = "Tasa Cruda (Casos por 100,000 Habitantes)",
    caption = "Fuente: GLOBOCAN (CIIC/OMS).",
    fill = "Tasa Bruta"
  ) +
  theme_void() + 
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 10),
    legend.position = "bottom",
    legend.title = element_text(size = 9)
  )

mapa_cancer

ggsave(
  filename = "Cancer de mama mundial.png",
  plot = mapa_cancer,
  width = 10,
  height = 12,
  dpi = 300
)

####################################
#Paquetes utilizados para union de bases de datos 

library(readxl)
install.packages(c("tidyverse", "readxl"))

install.packages(c("sf", "ggplot2", "RColorBrewer", "terra", "viridis", "dbplyr", "cowplot", "ggspatial", "magick", "jpeg", "patchwork"))

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("org.Mm.eg.db")


#################################################
#-------------------"DOWN REGULATE"-------------------------------------------

DownRegulate <- read_excel("Array1.xlsx", sheet = 1)
summary(DownRegulate)

head(DownRegulate$ID, 10)


#------------------

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("org.Mm.eg.db")


# Cargar la librería
library(org.Mm.eg.db)

# Identificamos qué tipo de ID usaste en el microarreglo 
KEYTYPE_MICROARREGLO <- "ACCNUM"


# Extraemos las IDs de tu microarreglo
IDs_a_mapear <- DownRegulate$ID


# Realizamos el Mapeo a las IDs de Gene de NCBI
BiocManager::install("GenomeInfoDbData")
library(org.Mm.eg.db)
keytypes(org.Mm.eg.db)

anotacion_raton_Down <- AnnotationDbi::select(org.Mm.eg.db,
                                              keys = IDs_a_mapear,
                                              columns = c("ENTREZID", "SYMBOL", "GENENAME"),
                                              keytype = KEYTYPE_MICROARREGLO)

head(anotacion_raton_Down)

nrow(anotacion_raton_Down)

head(anotacion_raton_Down)

library(dplyr)


# Cambiamos 'ID' por el nombre de la columna que contiene los IDs de sonda
# Realizamos la unión (Left Join) de la tabla de datos de expresión (DownRegulate)
# con la tabla de anotación (anotacion_raton_Down). 
# El criterio de unión es la coincidencia entre el ID de la sonda ('ID') 
# y el número de acceso a la base de datos ('ACCNUM').

datos_anotados_DOWN <- left_join(DownRegulate, anotacion_raton_Down, 
                                 by = c("ID" = "ACCNUM"))
# Limpiamos el resultado: Filtramos y eliminamos las filas (sondas)
# a las que NO se les pudo asignar un símbolo de gen válido (es decir,
# donde la columna 'SYMBOL' quedó como NA). Esto asegura que solo trabajamos
# con datos de genes identificados.
datos_anotados_DOWN_limpio <- datos_anotados_DOWN %>%
  dplyr::filter(!is.na(SYMBOL))



#Limpieza de datos

library(dplyr)
# Este paso asegura que cada ID de sonda (ACCNUM) tenga, a lo sumo, un único SYMBOL.
# 1. Filtra: Elimina IDs de sonda sin un SYMBOL asignado.
# 2. Distinct: Elimina entradas duplicadas de ACCNUM para simplificar la tabla de anotación
anotacion_raton_Down_clean <- anotacion_raton_Down %>%
  filter(!is.na(SYMBOL)) %>%
  distinct(ACCNUM, SYMBOL, .keep_all = TRUE) %>%
  distinct(ACCNUM, .keep_all = TRUE)


#limpieza final 
# Resuelve el problema de la redundancia: múltiples sondas miden el mismo gen.
# 1. Group_by(SYMBOL): Agrupa todas las filas que miden el mismo gen.
# 2. Filter(abs(`Puntuación Z`) == max(abs(`Puntuación Z`))): Dentro de cada grupo,
#    selecciona solo la sonda que mostró la **máxima magnitud de expresión diferencial**
#    (mayor valor absoluto de Puntuación Z).
# Resultado: Cada gen (SYMBOL) aparece solo una vez, representado por su medida más fuerte.

datos_listos_para_analisis_DOWN <- datos_anotados_DOWN_limpio %>%
  filter(!is.na(SYMBOL)) %>%
  group_by(SYMBOL) %>%
  filter(abs(`Puntuación Z`) == max(abs(`Puntuación Z`)))


#-------------------"UP REGULATE"-------------------------------------------
library(readxl)

UpRegulate <- read_excel("Array1.xlsx", sheet =2)
summary(UpRegulate)

head(UpRegulate$ID, 10)


#------------------

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("org.Mm.eg.db")



# Cargar la librería
library(org.Mm.eg.db)

# Identificamos qué tipo de ID usaste en el microarreglo 
KEYTYPE_MICROARREGLO <- "ACCNUM"


# Extraemos las IDs de tu microarreglo
IDs_a_mapear <- UpRegulate$ID


# Realizamos el Mapeo a las IDs de Gene de NCBI
BiocManager::install("GenomeInfoDbData")
library(org.Mm.eg.db)
library(org.Mm.eg.db)
keytypes(org.Mm.eg.db)

anotacion_raton_Up <- AnnotationDbi::select(org.Mm.eg.db,
                                              keys = IDs_a_mapear,
                                              columns = c("ENTREZID", "SYMBOL", "GENENAME"),
                                              keytype = KEYTYPE_MICROARREGLO)

head(anotacion_raton_Up)

datos_anotados_UP <- left_join(UpRegulate, anotacion_raton_Up, 
                                 by = c("ID" = "ACCNUM"))
datos_anotados_UP_limpio <- datos_anotados_UP %>%
  dplyr::filter(!is.na(SYMBOL))


anotacion_raton_Up_clean <- anotacion_raton_Up %>%
  filter(!is.na(SYMBOL)) %>%
  distinct(ACCNUM, SYMBOL, .keep_all = TRUE) %>%
  distinct(ACCNUM, .keep_all = TRUE)


datos_listos_para_analisis_UP <- datos_anotados_UP_limpio %>%
  filter(!is.na(SYMBOL)) %>%
  group_by(SYMBOL) %>%
  filter(abs(`Puntuación Z`) == max(abs(`Puntuación Z`)))

#--------------TOP 10------------------------------------------

library(dplyr)
library(ggplot2)

# La columna de la que se obtienen los valores 

SCORE_COL_NAME <- "Puntuación Z"

#Ordena los genes de forma descendente (desc) por la Puntuación Z.
#Selecciona los 10 primeros (head(10)) —los más UP-Regulados.
#Fija el orden de las barras (mutate) para que el gráfico esté ordenadf
top_10_up <- datos_listos_para_analisis_UP %>%
  arrange(desc(!!sym(SCORE_COL_NAME))) %>%
  head(10) %>%
  mutate(SYMBOL = factor(SYMBOL, levels = SYMBOL))

top_10_down <- datos_listos_para_analisis_DOWN %>%
  arrange(desc(!!sym(SCORE_COL_NAME))) %>%
  head(10) %>%
  mutate(SYMBOL = factor(SYMBOL, levels = SYMBOL))

grafico_up <- ggplot(top_10_up, aes(x = SYMBOL, y = !!sym(SCORE_COL_NAME))) +
  geom_bar(stat = "identity", fill = "deeppink3") + 
  geom_text(aes(label = round(!!sym(SCORE_COL_NAME), 2)), 
            vjust = -0.5, size = 3.5, fontface = "bold") +
  labs(
    title = "Top 10 Genes UP-Regulados",
    subtitle = "Expresión alta en Cáncer de Mama y Hiperglucemia",
    x = "Símbolo del Gen",
    y = "Puntuación Z"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10, face = "italic"),
    panel.grid.major.x = element_blank() 
  )

print(grafico_up)


ggsave(
  filename = "Top_10_UP_Regulated_Genes.png",
  plot = grafico_up,
  width = 8,
  height = 6,
  dpi = 300
)

grafico_down <- ggplot(top_10_down, aes(x = SYMBOL, y = !!sym(SCORE_COL_NAME))) +
  geom_bar(stat = "identity", fill = "lightpink2") +
  geom_text(aes(label = round(!!sym(SCORE_COL_NAME), 2)), 
            vjust = 1.5, size = 3.5, fontface = "bold", color = "black") +
  labs(
    title = "Top 10 Genes DOWN-Regulados",
    subtitle = "Expresión baja en Cáncer de Mama y Hiperglucemia",
    x = "Símbolo del Gen",
    y = "Puntuación Z"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10, face = "italic"),
    panel.grid.major.x = element_blank()
  )

print(grafico_down)

ggsave(
  filename = "Top_10_DOWN_Regulated_Genes.png",
  plot = grafico_down,
  width = 8,
  height = 6,
  dpi = 300
)

install.packages("patchwork")
library(patchwork)


# Combinar los dos gráficos 
grafico_combinado_horizontal <- grafico_up | grafico_down


grafico_final_con_titulo <- grafico_combinado_horizontal + 
  plot_annotation(
    title = 'Top 10 Genes Regulados: UP (Izquierda) y DOWN (Derecha)',
    tag_levels = 'A', 
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16))
  )

print(grafico_final_con_titulo)

grafico_vertical <- grafico_up / grafico_down +
  plot_annotation(title = 'Top 10 Genes Regulados (Vertical)')

print(grafico_vertical)

ggsave(
  filename = "Top_10_genes_UP_DOWN.png",
  plot = grafico_vertical,
  width = 9,
  height = 12, 
  dpi = 300
)

#-----------Histograma de Distribución de la Puntuación Z---------------------------------
library(dplyr)
library(ggplot2)

# Columna a usar 
SCORE_COL_NAME <- "Puntuación Z" 
# Combina los genes UP y DOWN en 'datos_combinados_limpios'
#Asigna la etiqueta "UP" a los genes sobreexpresados.
#Une (bind_rows) con los genes DOWN, etiquetados como "DOWN"
#Elimina posibles duplicados por SYMBOL
datos_combinados_limpios <- datos_listos_para_analisis_UP %>%
  dplyr::select(SYMBOL, !!sym(SCORE_COL_NAME)) %>%
  dplyr::mutate(Regulacion = "UP") %>%
  dplyr::bind_rows(
    datos_listos_para_analisis_DOWN %>% 
      dplyr::select(SYMBOL, !!sym(SCORE_COL_NAME)) %>%
      dplyr::mutate(Regulacion = "DOWN")
  ) %>%
  dplyr::distinct(SYMBOL, .keep_all = TRUE)

histograma_puntuacion_z <- ggplot(datos_combinados_limpios, aes(x = !!sym(SCORE_COL_NAME))) +
  geom_histogram(
    aes(fill = Regulacion),
    binwidth = 0.5, # Ajusta el ancho del rango (bin) para cambiar la suavidad
    color = "black", 
    alpha = 0.7
  ) +
  scale_fill_manual(values = c("DOWN" = "lightpink2", "UP" = "deeppink3")) +
  labs(
    title = "Distribución de la Puntuación Z de Genes Diferencialmente Expresados",
    subtitle = "Genes en Cáncer de Mama / Hiperglucemia",
    x = "Puntuación Z (Score Z)",
    y = "Frecuencia (Número de Genes)"
  ) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey30", linewidth = 1) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

print(histograma_puntuacion_z)


ggsave(
  filename = "Histograma_Puntuacion_Z.png",
  plot = histograma_puntuacion_z,
  width = 8,
  height = 6,
  dpi = 300
)

#----------------------------Interactoma--------------------------------------------

library(readxl)
library(dplyr) 
library(AnnotationDbi)
library(org.Mm.eg.db)
library(STRINGdb)
library(igraph)

# Definimos la columna de ID y Puntuación Z
ID_COL <- "ID"
SCORE_COL <- "Puntuación Z"
KEYTYPE_MICROARREGLO <- "ACCNUM"

# Cargarms datos
UpRegulate <- read_excel("Array1.xlsx", sheet = 2)
DownRegulate <- read_excel("Array1.xlsx", sheet = 1)


#PREPARACIÓN Y CONSTRUCCIÓN DE LA RED COMPLETA 
library(STRINGdb)

# Inicializa STRINGdb:
# - version="11" (versión de la base de datos)
# - species=10090 (ID taxonómico para Mus musculus, el ratón)
# - score_threshold=700 (Umbral alto para interacciones de ALTA CONFIANZA)
string_db <- STRINGdb$new(version = "11", species = 10090, score_threshold = 700)


#MAPEO Y ETIQUETADO DE GENES UP-REGULADOS
#string_db$map: Mapea los SYMBOLs de genes limpios (datos_listos_para_analisis_UP)
# a los identificadores de proteína que utiliza STRINGdb (STRING_id).
#mutate: Crea una nueva columna 'Regulacion' con la etiqueta "UP".
# 3select: Se queda solo con las columnas esenciales (ID de STRING, Símbolo, y Regulación).
data_up_mapped <- as.data.frame(datos_listos_para_analisis_UP) %>%
  string_db$map("SYMBOL", removeUnmappedRows = TRUE) %>%
  mutate(Regulacion = "UP") %>%
  dplyr::select(STRING_id, SYMBOL, Regulacion)

data_down_mapped <- as.data.frame(datos_listos_para_analisis_DOWN) %>%
  string_db$map("SYMBOL", removeUnmappedRows = TRUE) %>%
  mutate(Regulacion = "DOWN") %>%
  dplyr::select(STRING_id, SYMBOL, Regulacion)

#bind_rows: Apila los dataframes de UP y DOWN en uno solo.
# distinct: Asegura que cada ID de proteína de STRING (STRING_id) solo aparezca una vez.
#Este es el conjunto de genes/proteínas que se usará para construir la red.

string_ids_regulacion <- bind_rows(data_up_mapped, data_down_mapped) %>%
  distinct(STRING_id, .keep_all = TRUE)

#Extrae la columna de IDs de STRING (los identificadores de proteína) de tu tabla limpia.
# Estos IDs son la clave que STRINGdb usa para buscar interacciones.

string_ids_solo <- string_ids_regulacion$STRING_id
library(STRINGdb)

#string_db$get_interactions(): Le pide a la base de datos STRINGdb (previamente inicializada)
# que encuentre todas las interacciones conocidas entre los IDs proporcionados.

interacciones_completas <- string_db$get_interactions(string_ids_solo)


# Preparamos el dataframe de nodos con la regulacion, renombramos la columna STRING_id a 'name' para compatibilidad con igraph.

regulacion_nodos <- string_ids_regulacion %>%
  dplyr::select(STRING_id, Regulacion) %>%
  dplyr::rename(name = STRING_id)

# Añadir¿mos el atributo de regulacion a los nodos del grafo

install.packages("igraph")
library(igraph)

#Este grafo contiene todos los genes que mapearon, no solo los Hubs.

red_ppi_completa <- graph_from_data_frame(interacciones_completas, directed = FALSE)



# Mapeamos las etiquetas y calcular grados
#Mapea el SÍMBOLO de GEN a los Nodos (V) del grafo para facilitar la lectura.
V(red_ppi_completa)$label <- string_ids_regulacion$SYMBOL[match(V(red_ppi_completa)$name, string_ids_regulacion$STRING_id)]
node_degrees <- degree(red_ppi_completa)

#Ordena los genes por su Grado (Degree) para encontrar los Hubs:

hub_analysis <- data.frame(STRING_id = V(red_ppi_completa)$name, SYMBOL = V(red_ppi_completa)$label, Degree = node_degrees) %>% arrange(desc(Degree))

#Selecciona los Top 30 genes con el Grado más alto (los Hubs).
top_30_hubs_string_ids <- head(hub_analysis, 30) %>% pull(STRING_id)

#consulta STRINGdb de nuevo, pero solo para las interacciones que ocurren entre estos 30 Hubs seleccionados.

interacciones_top_30 <- string_db$get_interactions(top_30_hubs_string_ids)

#Construye el Grafo FINAL (la red de los 30 Hubs).

red_ppi_top_30 <- graph_from_data_frame(interacciones_top_30, directed = FALSE)


library(igraph)
library(dplyr)

#Los filtros de DPLYR son para asegurar que solo se procesen los nodos presentes en el grafo final.

vertex_attributes_top_30 <- string_ids_regulacion %>%
  filter(STRING_id %in% igraph::V(red_ppi_top_30)$name)

#Etiquetas (label): Asigna el SYMBOL del gen al nodo.
#Colorea el nodo según si es UP (rosa fuerte) o DOWN (rosa claro).
#Asigna un tamaño de nodo proporcional al Grado de Conectividad original.
#Asigna un grosor proporcional al combined_score (confianza) de STRING.

V(red_ppi_top_30)$label <- vertex_attributes_top_30$SYMBOL[match(V(red_ppi_top_30)$name, vertex_attributes_top_30$STRING_id)]
V(red_ppi_top_30)$color <- ifelse(vertex_attributes_top_30$Regulacion[match(V(red_ppi_top_30)$name, vertex_attributes_top_30$STRING_id)] == "UP", "deeppink3", "lightpink2")
V(red_ppi_top_30)$degree_orig <- hub_analysis$Degree[match(V(red_ppi_top_30)$name, hub_analysis$STRING_id)]

V(red_ppi_top_30)$size <- V(red_ppi_top_30)$degree_orig * 0.4 + 5
E(red_ppi_top_30)$width <- interacciones_top_30$combined_score * 8
E(red_ppi_top_30)$color <- "white"

#Fija la semilla para reproducir el layout (organización espacial de los nodos)
set.seed(42) 
#Algoritmo de organización
l_top_30 <- layout_with_fr(red_ppi_top_30)

#Dibuja la red usando todos los atributos definidos (color, tamaño, grosor, etiquetas).
plot(red_ppi_top_30,
     layout = l_top_30,                  
     vertex.label = V(red_ppi_top_30)$label,
     vertex.label.cex = 0.7,
     vertex.label.color = "black",
     vertex.label.font = 2,
     vertex.color = V(red_ppi_top_30)$color,
     vertex.size = V(red_ppi_top_30)$size,
     edge.color = E(red_ppi_top_30)$color,
     edge.width = E(red_ppi_top_30)$width,
     edge.curved = 0.1, 
     main = "Interactoma-Top 30: Red de Genes Centrales",
     sub = "En condiciones de Hiperglucemia y CMTN",
     cex.main = 1.4, 
     cex.sub = 0.9 
)


# Add Legend (as previously defined)
legend("topleft",
       legend = c("Regulación Alta (UP)", "Regulación Baja (DOWN)"),
       fill = c("deeppink3", "lightpink2"),
       border = "black",
       bty = "n", cex = 0.8)

#############-
install.packages("rmarkdown", repos = "https://cran.rstudio.com/")
install.packages("rmarkdown", repos = "https://cran.rstudio.com/")

library(rmarkdown)
packageVersion("rmarkdown")

#---------------------------------------------------

