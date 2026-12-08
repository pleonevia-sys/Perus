# Cargar librerías
library(dplyr)
library(lubridate)
library(tidyr)
library(readr)
library(ggplot2)
library(jsonlite)
library(leaflet)

set.seed(123)

# 1. ARCHIVOS (11 MESES) ------------------------------------------------
carpeta <- "C:/Users/pablo/Documents/unam/AnalisisMultivariado/Proyecto_final/Ecobici26"
anio <- 2026
meses <- seq(as.Date(sprintf("%d-01-01", anio)),
             as.Date(sprintf("%d-11-01", anio)),
             by = "month")
archivos <- file.path(carpeta, paste0(format(meses, "%Y-%m"), ".csv"))

if (any(!file.exists(archivos))) {
  stop("No se encontraron estos archivos:\n",
       paste(archivos[!file.exists(archivos)], collapse = "\n"))
}

zona <- "America/Mexico_City"
inicio <- min(meses)
fin <- as.Date(sprintf("%d-12-01", anio))

# 2. FUNCIONES DE LIMPIEZA Y AGREGACIÓN POR MES -------------------------
limpiar_texto <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("", "?", "NULL", "NA")] <- NA_character_
  x
}

procesar_mes <- function(archivo) {
  message("Procesando: ", basename(archivo))
  
  datos <- readr::read_csv(
    archivo,
    show_col_types = FALSE,
    progress = FALSE,
    col_types = readr::cols_only(
      Ciclo_Estacion_Retiro = readr::col_character(),
      Fecha_Retiro          = readr::col_character(),
      Hora_Retiro           = readr::col_character(),
      Ciclo_EstacionArribo  = readr::col_character(),
      Fecha_Arribo          = readr::col_character(),
      Hora_Arribo           = readr::col_character()
    ),
    na = c("", "NA", "NULL", "?")
  ) %>%
    dplyr::mutate(
      dplyr::across(dplyr::everything(), limpiar_texto),
      salida  = lubridate::parse_date_time(
        paste(Fecha_Retiro, Hora_Retiro),
        orders = c("dmy HMS", "dmy HM", "ymd HMS", "ymd HM"),
        tz = zona,
        quiet = TRUE
      ),
      llegada = lubridate::parse_date_time(
        paste(Fecha_Arribo, Hora_Arribo),
        orders = c("dmy HMS", "dmy HM", "ymd HMS", "ymd HM"),
        tz = zona,
        quiet = TRUE
      )
    )
  
  salidas <- datos %>%
    dplyr::transmute(estacion = Ciclo_Estacion_Retiro, fecha_hora = salida, tipo = "Salida")
  
  llegadas <- datos %>%
    dplyr::transmute(estacion = Ciclo_EstacionArribo, fecha_hora = llegada, tipo = "Llegada")
  
  dplyr::bind_rows(salidas, llegadas) %>%
    dplyr::filter(!is.na(estacion), !is.na(fecha_hora)) %>%
    dplyr::mutate(
      fecha = as.Date(fecha_hora, tz = zona),
      mes   = lubridate::floor_date(fecha, "month")
    ) %>%
    dplyr::filter(fecha >= inicio, fecha < fin) %>%
    dplyr::group_by(estacion, mes, fecha) %>%
    dplyr::summarise(
      n_salidas  = sum(tipo == "Salida"),
      n_llegadas = sum(tipo == "Llegada"),
      .groups = "drop"
    )
}

# 3. PROCESAR Y CONSTRUIR TABLA EN R^2 (ESTACIÓN - MES) -----------------
movimientos_total <- lapply(archivos, procesar_mes) %>%
  dplyr::bind_rows() %>%
  dplyr::group_by(estacion, mes, fecha) %>%
  dplyr::summarise(
    n_salidas  = sum(n_salidas),
    n_llegadas = sum(n_llegadas),
    .groups = "drop"
  )

estaciones_r2 <- movimientos_total %>%
  dplyr::group_by(estacion, mes) %>%
  dplyr::summarise(
    n_salidas    = sum(n_salidas),
    n_llegadas   = sum(n_llegadas),
    dias_activos = dplyr::n_distinct(fecha),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    total_viajes = n_salidas + n_llegadas,
    A_barra_e    = dplyr::if_else(dias_activos > 0, total_viajes / dias_activos, 0),
    p_e          = dplyr::if_else(total_viajes > 0, n_salidas / total_viajes, NA_real_)
  ) %>%
  dplyr::filter(total_viajes > 0, dias_activos >= 15, !is.na(p_e))

rm(movimientos_total)
invisible(gc())

# 4. TRANSFORMACIÓN Y CLUSTERING 1D (k = 3) -----------------------------
datos_r2 <- estaciones_r2 %>%
  dplyr::mutate(
    log_A   = log1p(A_barra_e),
    z_log_A = as.numeric(scale(log_A)),
    z_p_e   = as.numeric(scale(p_e))
  )

km_afluencia <- kmeans(datos_r2$z_log_A, centers = 3, nstart = 25)
orden_afl <- order(tapply(datos_r2$A_barra_e, km_afluencia$cluster, mean))
mapa_afl  <- setNames(c("Bajo", "Medio", "Alto"), orden_afl)

km_balance <- kmeans(datos_r2$z_p_e, centers = 3, nstart = 25)
orden_bal <- order(tapply(datos_r2$p_e, km_balance$cluster, mean))
mapa_bal  <- setNames(c("Receptora", "Equilibrada", "Emisora"), orden_bal)

estaciones_clasificadas <- datos_r2 %>%
  dplyr::mutate(
    cat_afluencia   = factor(mapa_afl[as.character(km_afluencia$cluster)],
                             levels = c("Bajo", "Medio", "Alto")),
    cat_balance     = factor(mapa_bal[as.character(km_balance$cluster)],
                             levels = c("Receptora", "Equilibrada", "Emisora")),
    perfil_estacion = paste(cat_afluencia, cat_balance, sep = " - ")
  )

# 5. RESÚMENES Y TABLA CRUZADA ------------------------------------------
estaciones_clasificadas %>%
  dplyr::summarise(
    n     = dplyr::n(),
    min_A = min(A_barra_e),
    med_A = median(A_barra_e),
    max_A = max(A_barra_e),
    .by = cat_afluencia
  ) %>%
  dplyr::arrange(cat_afluencia) %>%
  print()

estaciones_clasificadas %>%
  dplyr::summarise(
    n     = dplyr::n(),
    min_p = min(p_e),
    med_p = median(p_e),
    max_p = max(p_e),
    .by = cat_balance
  ) %>%
  dplyr::arrange(cat_balance) %>%
  print()

print(table(estaciones_clasificadas$cat_afluencia, estaciones_clasificadas$cat_balance))

# 6. GRÁFICO EN R^2 -----------------------------------------------------
p_r2 <- ggplot(
  estaciones_clasificadas,
  aes(x = p_e, y = A_barra_e, color = cat_balance, shape = cat_afluencia)
) +
  geom_vline(xintercept = 0.5, linetype = "dashed", alpha = 0.5) +
  geom_point(alpha = 0.35, size = 2) +
  scale_y_log10() +
  labs(
    title = "Clasificación no supervisada de estaciones (Ene - Nov 2026)",
    x = "Proporción de salidas (p_e)",
    y = "Intensidad diaria promedio (A_barra_e, escala log10)",
    color = "Balance",
    shape = "Afluencia"
  ) +
  theme_minimal()

print(p_r2)

# 7. DESCARGAR Y UNIR COORDENADAS GBFS ------------------------------------
gbfs_index <- jsonlite::fromJSON("https://gbfs.mex.lyftbikes.com/gbfs/gbfs.json")

extraer_feeds <- function(x) {
  if (is.data.frame(x$data$feeds)) return(x$data$feeds)
  for (nm in names(x$data)) {
    if (is.list(x$data[[nm]]) && is.data.frame(x$data[[nm]]$feeds)) {
      return(x$data[[nm]]$feeds)
    }
  }
  stop("No se encontró la tabla de feeds en gbfs_index$data")
}

feeds_tbl <- extraer_feeds(gbfs_index)

url_stations <- feeds_tbl %>%
  dplyr::filter(name == "station_information") %>%
  dplyr::pull(url)

raw_stations <- jsonlite::fromJSON(url_stations)$data$stations

coords_ecobici <- raw_stations %>%
  dplyr::transmute(
    station_id      = if ("station_id" %in% names(.)) as.character(station_id) else NA_character_,
    short_name      = if ("short_name" %in% names(.)) as.character(short_name) else NA_character_,
    nombre_estacion = if ("name" %in% names(.)) as.character(name) else NA_character_,
    lat             = as.numeric(lat),
    lon             = as.numeric(lon),
    capacidad       = if ("capacity" %in% names(.)) as.numeric(capacity) else NA_real_
  ) %>%
  dplyr::mutate(
    clave_gbfs = dplyr::coalesce(trimws(short_name), trimws(station_id)),
    clave_norm = sub("^0+(?!$)", "", clave_gbfs, perl = TRUE)
  ) %>%
  dplyr::distinct(clave_norm, .keep_all = TRUE)

estaciones_con_coords <- estaciones_clasificadas %>%
  dplyr::mutate(
    clave_raw  = trimws(as.character(estacion)),
    clave_norm = sub("^0+(?!$)", "", clave_raw, perl = TRUE)
  ) %>%
  dplyr::left_join(
    dplyr::select(coords_ecobici, clave_norm, station_id, short_name, nombre_estacion, lat, lon, capacidad),
    by = "clave_norm"
  )

print(
  head(
    dplyr::select(estaciones_con_coords, estacion, mes, cat_afluencia, cat_balance, lat, lon),
    10
  )
)

# 8. CONSTRUIR TABLA RESUMEN PARA EL MAPA -------------------------------
estaciones_mapa <- estaciones_con_coords %>%
  dplyr::filter(!is.na(lat), !is.na(lon)) %>%
  dplyr::group_by(estacion, nombre_estacion, lat, lon) %>%
  dplyr::summarise(
    A_media = mean(A_barra_e, na.rm = TRUE),
    p_media = mean(p_e, na.rm = TRUE),
    cat_afluencia = {
      vals <- stats::na.omit(as.character(cat_afluencia))
      if (length(vals) == 0) NA_character_ else names(sort(table(vals), decreasing = TRUE))[1]
    },
    cat_balance = {
      vals <- stats::na.omit(as.character(cat_balance))
      if (length(vals) == 0) NA_character_ else names(sort(table(vals), decreasing = TRUE))[1]
    },
    .groups = "drop"
  )

print(head(estaciones_mapa, 10))

# 9. MAPA INTERACTIVO EN LEAFLET (SIN API KEY) -------------------------
pal <- leaflet::colorFactor(
  palette = c("#E64B35", "#00A087", "#3C5488"),
  domain  = c("Receptora", "Equilibrada", "Emisora")
)

mapa_ecobici <- leaflet::leaflet(estaciones_mapa) %>%
  leaflet::addTiles() %>%
  leaflet::addCircleMarkers(
    lng = ~lon,
    lat = ~lat,
    radius = ~pmax(3, sqrt(A_media) * 0.6),
    color = ~pal(cat_balance),
    stroke = FALSE,
    fillOpacity = 0.8,
    popup = ~paste0(
      "<b>Estación ", estacion, ":</b> ", nombre_estacion, "<br>",
      "<b>Afluencia:</b> ", cat_afluencia, " (", round(A_media, 1), " viajes/día)<br>",
      "<b>Balance:</b> ", cat_balance, " (p_e = ", round(p_media, 3), ")"
    )
  ) %>%
  leaflet::addLegend(
    position = "bottomright",
    pal = pal,
    values = ~cat_balance,
    title = "Balance de estación"
  )

print(mapa_ecobici)

