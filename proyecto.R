# Cargamos las librerias
library(MASS)
library(ggplot2)
library(multimode)
library(Rcpp)
library(pkgbuild)

setwd("~/unam/Simulacion_Estocastica")
sourceCpp("Muestreo_Gibbs.cpp")

# Cargamos los datasets
data(galaxies)
data(acidity)
data(diamonds)

# Asignamos a un vector
datos1 <- as.vector(galaxies)
datos2 <- as.vector(acidity)
datos3 <- diamonds$carat

insurance <- read.csv("insurance.csv")
datos4 <- insurance$charges

salary <- read.csv("Software_Professional_Salaries.csv")
datos5 <- salary$Salary

# Ver un resumen
print(summary(datos1))
print(summary(datos2))
print(summary(datos3))
print(summary(datos4))
print(summary(datos5))


# Graficar el histograma inicial para visualizar las múltiples modas (clústeres)
ggplot(data.frame(x = datos1), aes(x = x)) +
  geom_histogram(aes(y = after_stat(density)), bins = 60, fill = "steelblue", color = "white", alpha = 0.7) +
  geom_density(color = "darkred", linewidth = 1) +
  labs(title = "Distribución de Velocidades de Galaxias",
       x = "Velocidad (km/s)",
       y = "Densidad") +
  theme_minimal()

ggplot(data.frame(x = datos2), aes(x = x)) +
  geom_histogram(aes(y = after_stat(density)), bins = 60, fill = "steelblue", color = "white", alpha = 0.7) +
  geom_density(color = "darkred", linewidth = 1) +
  labs(title = "Distribución de Acidez",
       x = "Acidez",
       y = "Densidad") +
  theme_minimal()

ggplot(data.frame(x = datos3), aes(x = x)) +
  geom_histogram(aes(y = after_stat(density)), bins = 60, fill = "steelblue", color = "white", alpha = 0.7) +
  geom_density(color = "darkred", linewidth = 1) +
  labs(title = "Distribución de Quilates de Diamantes",
       x = "Quilates (carat)",
       y = "Densidad") +
  theme_minimal()

ggplot(data.frame(x = datos4), aes(x = x)) +
  geom_histogram(aes(y = after_stat(density)), bins = 60, fill = "steelblue", color = "white", alpha = 0.7) +
  geom_density(color = "darkred", linewidth = 1) +
  labs(title = "Distribución de Reclamos de una Aseguradora",
       x = "Cargos",
       y = "Densidad") +
  theme_minimal()

ggplot(data.frame(x = datos5), aes(x = x)) +
  geom_histogram(aes(y = after_stat(density)), bins = 100, fill = "steelblue", color = "white", alpha = 0.7) +
  geom_density(color = "darkred", linewidth = 1) +
  labs(title = "Salarios en el Área de Software",
       x = "Salario",
       y = "Densidad") +
  theme_minimal()

# Función genérica para inicializar el modelo DPGMM
inicializar_modelo_dpgmm <- function(datos, K_max = 30) {
  n <- length(datos)
  
  # 1. Asignaciones iniciales aleatorias z_i para cada dato (de 1 a K_max)
  z <- sample(1:K_max, n, replace = TRUE)
  
  # 2. Inicializar medias de los clústeres basadas en la distribución de los datos
  mu <- rnorm(K_max, mean = sample(datos, K_max), sd = sd(datos) / 2)
  
  # 3. Inicializar varianzas para cada clúster
  sigma2 <- rep(var(datos)/20, K_max)
  
  # 4. Inicializar variables Beta auxiliares para el Stick-Breaking
  alpha_val <- 1.0
  V <- rbeta(K_max - 1, 1, alpha_val)
  V[K_max] <- 1 # Asegurar que el último sume 1
  
  # Calcular los pesos pi a partir de V
  pi_pesos <- numeric(K_max)
  pi_pesos[1] <- V[1]
  for (k in 2:K_max) {
    pi_pesos[k] <- V[k] * prod(1 - V[1:(k - 1)])
  }
  pi_pesos <- pi_pesos / sum(pi_pesos) # Normalizar por seguridad numérica
  
  list(
    z = z,
    mu = mu,
    sigma2 = sigma2,
    pi = pi_pesos,
    V = V,
    alpha = alpha_val,
    K_max = K_max,
    n = n
  )
}

# Función para ejecutar el Gibbs Sampler completo de manera genérica
ejecutar_gibbs_dpgmm <- function(datos, n_iter = 5000, K_max = 30) {
  
  # 1. Inicializar el modelo
  modelo <- inicializar_modelo_dpgmm(datos, K_max)
  n <- modelo$n
  
  # Hiperparámetros previos (priors) por defecto ajustados a los datos
  m0 <- mean(datos)
  tau0_sq <- var(datos) / 4
  a_sigma <- 2.0
  b_sigma <- var(datos) / 20
  
  # Hiperparámetros para alpha ~ Gamma(a_alpha, b_alpha)
  a_alpha <- 2.0
  b_alpha <- 2.0
  
  # Matrices para almacenar los resultados (muestras de la cadena MCMC)
  historial_mu <- matrix(NA, nrow = n_iter, ncol = K_max)
  historial_sigma2 <- matrix(NA, nrow = n_iter, ncol = K_max)
  historial_pi <- matrix(NA, nrow = n_iter, ncol = K_max)
  historial_alpha <- numeric(n_iter)
  historial_k_activos <- numeric(n_iter)
  
  # 2. Bucle principal de MCMC
  for (iter in 1:n_iter) {
    
    # --- PASO 1 (OPTIMIZADO EN C++): Actualizar asignaciones z_i ---
    modelo$z <- actualizar_z_cpp(datos, modelo$mu, modelo$sigma2, modelo$pi, K_max)
    
    # --- PASO 2 y 3: Actualizar Medias (mu) y Varianzas (sigma2) por clúster ---
    for (k in 1:K_max) {
      puntos_k <- datos[modelo$z == k]
      n_k <- length(puntos_k)
      
      if (n_k > 0) {
        media_datos <- mean(puntos_k)
        
        # Posteriores para la media mu_k
        v_post <- 1 / ((1 / tau0_sq) + (n_k / modelo$sigma2[k]))
        m_post <- v_post * ((m0 / tau0_sq) + (n_k * media_datos / modelo$sigma2[k]))
        modelo$mu[k] <- rnorm(1, mean = m_post, sd = sqrt(v_post))
        
        # Posteriores para la varianza sigma2_k (Inverse-Gamma)
        a_post <- a_sigma + n_k / 2
        b_post <- b_sigma + sum((puntos_k - modelo$mu[k])^2) / 2
        modelo$sigma2[k] <- 1 / rgamma(1, shape = a_post, rate = b_post)
        
      } else {
        modelo$mu[k] <- rnorm(1, mean = m0, sd = sqrt(tau0_sq))
        modelo$sigma2[k] <- 1 / rgamma(1, shape = a_sigma, rate = b_sigma)
      }
    }
    
    # --- PASO 4: Actualizar Pesos (Stick-Breaking) ---
    n_k_counts <- tabulate(modelo$z, nbins = K_max)
    
    for (k in 1:(K_max - 1)) {
      suma_posteriores <- sum(n_k_counts[(k + 1):K_max])
      modelo$V[k] <- rbeta(1, shape1 = 1 + n_k_counts[k], shape2 = modelo$alpha + suma_posteriores)
    }
    modelo$V[K_max] <- 1
    
    modelo$pi[1] <- modelo$V[1]
    for (k in 2:K_max) {
      modelo$pi[k] <- modelo$V[k] * prod(1 - modelo$V[1:(k - 1)])
    }
    modelo$pi <- modelo$pi / sum(modelo$pi)
    
    # --- PASO 5: Actualizar el Parámetro de Concentración desconocido (alpha) ---
    # Método auxiliar de Escobar & West (1995)
    k_activos <- length(unique(modelo$z))
    suma_log_1_menos_v <- sum(log(pmax(1 - modelo$V[1:(K_max - 1)], 1e-300)))
    modelo$alpha <- rgamma(1,
                           shape = a_alpha + K_max - 1,
                           rate  = b_alpha - suma_log_1_menos_v)
  
    
    # Guardar trazas para diagnósticos
    historial_mu[iter, ] <- modelo$mu
    historial_sigma2[iter, ] <- modelo$sigma2
    historial_pi[iter, ] <- modelo$pi
    historial_alpha[iter] <- modelo$alpha
    historial_k_activos[iter] <- k_activos
    
    if (iter %% 1000 == 0) {
      cat(sprintf("Iteración %d/%d completada. Clústeres activos: %d | Alpha: %.2f\n", 
                  iter, n_iter, k_activos, modelo$alpha))
    }
  }
  
  list(
    estado_final = modelo,
    historial_mu = historial_mu,
    historial_sigma2 = historial_sigma2,
    historial_pi = historial_pi,
    historial_alpha = historial_alpha,
    historial_k_activos = historial_k_activos
  )
}

estandarizar <- function(x) {
  mu_x <- mean(x)
  sd_x <- sd(x)
  list(z = (x - mu_x) / sd_x, mean = mu_x, sd = sd_x)
}

# Estandarizar datos antes y deshacer la escala al graficar/resumir

std1 <- estandarizar(datos1)
std2 <- estandarizar(datos2)
std3 <- estandarizar(datos3)
std4 <- estandarizar(datos4)
std5 <- estandarizar(datos5)


# Ejecución para las 5 bases de datos
resultado_galaxias <- ejecutar_gibbs_dpgmm(datos = std1$z, n_iter = 5000)
resultado_acidez <- ejecutar_gibbs_dpgmm(datos = std2$z, n_iter = 5000)
resultado_diamante <- ejecutar_gibbs_dpgmm(datos = std3$z, n_iter = 5000, K_max = 60)
resultado_charges <- ejecutar_gibbs_dpgmm(datos = std4$z, n_iter = 5000)
resultado_salary <- ejecutar_gibbs_dpgmm(datos = std5$z, n_iter = 5000, K_max = 40)


# ==============================================================================
# FUNCIÓN DE ANÁLISIS, GRÁFICAS Y TABLA DE PARÁMETROS POST-BURN-IN (20%)
# ==============================================================================
analizar_y_graficar_dpgmm <- function(resultado, datos, std_obj, nombre_dataset, breaks_hist = 30) {
  
  mu_x <- std_obj$mean
  sd_x <- std_obj$sd
  
  # 1. Burn-in del 20%
  n_iter_total <- length(resultado$historial_alpha)
  burn_in <- floor(n_iter_total * 0.2)
  indices_post <- (burn_in + 1):n_iter_total
  
  # 2. Gráfica de evolución del número de clústeres activos
  plot(resultado$historial_k_activos, type = "l", col = "darkblue",
       main = paste("Evolución de Clústeres Activos -", nombre_dataset),
       xlab = "Iteración", ylab = "Número de Clústeres (k*)")
  abline(v = burn_in, col = "gray40", lty = 2)
  
  # 3. Gráfica de evolución del parámetro de concentración (alpha)
  plot(resultado$historial_alpha, type = "l", col = "darkred",
       main = paste("Evolución de Alpha -", nombre_dataset),
       xlab = "Iteración", ylab = "Valor de Alpha")
  abline(v = burn_in, col = "gray40", lty = 2)
  
  # 4. Estimación de la densidad posterior en escala estandarizada y reescalado
  margen <- 0.1 * diff(range(datos))
  x_grid_real <- seq(min(datos) - margen, max(datos) + margen, length.out = 200)
  x_grid_std  <- (x_grid_real - mu_x) / sd_x
  densidad_std <- numeric(length(x_grid_std))
  
  for (t in indices_post) {
    dens_t <- rep(0, length(x_grid_std))
    for (k in seq_len(ncol(resultado$historial_mu))) {
      mu_tk   <- resultado$historial_mu[t, k]
      sig2_tk <- resultado$historial_sigma2[t, k]
      pi_tk   <- resultado$historial_pi[t, k]
      if (!is.na(mu_tk) && !is.na(sig2_tk) && !is.na(pi_tk)) {
        dens_t <- dens_t + pi_tk * dnorm(x_grid_std, mean = mu_tk, sd = sqrt(sig2_tk))
      }
    }
    densidad_std <- densidad_std + dens_t
  }
  densidad_std <- densidad_std / length(indices_post)
  
  # Cambio de variable a unidades originales: f_X(x) = f_Z((x - mu)/sd) / sd
  densidad_estimada <- densidad_std / sd_x
  
  # 5. Gráfico de las mezclas sobre el histograma real
  h <- hist(datos, probability = TRUE, breaks = breaks_hist, plot = FALSE)
  y_max <- max(h$density, densidad_estimada, na.rm = TRUE) * 1.05
  
  hist(datos, probability = TRUE, breaks = breaks_hist, col = "gray90", border = "white",
       ylim = c(0, y_max),
       main = paste("Estimación de Densidad DPMM -", nombre_dataset),
       xlab = "Datos", ylab = "Densidad")
  lines(x_grid_real, densidad_estimada, col = "darkred", lwd = 3, lty = 2)
  
  # 6. Tabla resumen reescalada a unidades originales
  estado <- resultado$estado_final
  conteos <- tabulate(estado$z, nbins = estado$K_max)
  
  tabla_completa <- data.frame(
    Cluster   = 1:estado$K_max,
    N_datos   = conteos,
    Peso_pi   = round(estado$pi, 5),
    Media_mu  = round(estado$mu * sd_x + mu_x, 4),
    Desv_Est  = round(sqrt(estado$sigma2) * sd_x, 4),
    Varianza  = round(estado$sigma2 * (sd_x^2), 4)
  )
  
  tabla_resumen <- subset(tabla_completa, N_datos > 0 | Peso_pi > 1e-4)
  tabla_resumen <- tabla_resumen[order(-tabla_resumen$Peso_pi), ]
  rownames(tabla_resumen) <- NULL
  
  cat("\n============================================================\n")
  cat("RESUMEN DEL MODELO:", nombre_dataset, "\n")
  cat(sprintf("Burn-in: %d iteraciones | Muestras usadas: %d\n", burn_in, length(indices_post)))
  cat(sprintf("Alpha medio post-burn-in: %.3f | k* medio post-burn-in: %.2f\n",
              mean(resultado$historial_alpha[indices_post]),
              mean(resultado$historial_k_activos[indices_post])))
  cat("------------------------------------------------------------\n")
  print(tabla_resumen)
  cat("============================================================\n")
  
  invisible(tabla_resumen)
}

# Aplicar el análisis completo a las 5 bases de datos y guardar sus tablas
resumen_galaxias <- analizar_y_graficar_dpgmm(resultado_galaxias, datos1, std1, "Galaxias", breaks_hist = 30)
resumen_acidez   <- analizar_y_graficar_dpgmm(resultado_acidez,   datos2, std2, "Acidez",   breaks_hist = 30)
resumen_diamante <- analizar_y_graficar_dpgmm(resultado_diamante, datos3, std3, "Diamantes (Carat)", breaks_hist = 60)
resumen_charges  <- analizar_y_graficar_dpgmm(resultado_charges,  datos4, std4, "Seguros (Charges)", breaks_hist = 60)
resumen_salary   <- analizar_y_graficar_dpgmm(resultado_salary,   datos5, std5, "Salarios Software", breaks_hist = 100)
