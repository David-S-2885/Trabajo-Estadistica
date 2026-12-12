# ==============================================================================
# Práctica: Estadística con R — Ejercicios 1 y 2: Cadenas de Markov
# Universidad Rey Juan Carlos | Grado en Matemáticas | Curso 2026-2027
# Artículo: Delahoz-Domínguez, E. J., & Hijón-Neira, R. (2025). SAIL-Y.
#           Electronics, 14(20), 4121. Descarga directa desde BURJC Digital.
# ==============================================================================

if (!requireNamespace("pdftools", quietly = TRUE)) install.packages("pdftools")
if (!requireNamespace("igraph", quietly = TRUE))   install.packages("igraph")
library(pdftools)
library(igraph)

dir.create("assets/imagenes/ej1_2", recursive = TRUE, showWarnings = FALSE)
dir.create("assets/salidas", recursive = TRUE, showWarnings = FALSE)

sink("assets/salidas/ej1_2_salida_R.txt", split = TRUE)

cat("======================================================================\n")
cat("EJERCICIOS 1 Y 2: CADENAS DE MARKOV — DELAHOZ-DOMÍNGUEZ E HIJÓN-NEIRA (2025)\n")
cat("======================================================================\n\n")

# 1a) Carga autocontenida del texto completo desde BURJC Digital ---------------
url_pdf <- "https://burjcdigital.urjc.es/server/api/core/bitstreams/2133ef90-cb29-4ccd-a27d-965454c7a0d6/content"
paginas <- pdf_text(url_pdf)
texto   <- gsub("\\s+", " ", paste(paginas, collapse = " "))

cat("=== APARTADO 1a: CARGA DEL TEXTO ===\n")
cat("Páginas extraídas del PDF:", length(paginas), "\n")

# 1b) Clasificación de caracteres y descriptiva --------------------------------
caracteres           <- strsplit(texto, "")[[1]]
estados              <- c("Vocales", "Consonantes", "Otros")
caracteres_minuscula <- tolower(caracteres)

es_vocal <- grepl("[aeiouáéíóúàèìòùü]", caracteres_minuscula)
es_letra <- grepl("\\p{L}", caracteres_minuscula, perl = TRUE)

categorias           <- rep("Otros", length(caracteres))
categorias[es_letra] <- "Consonantes"
categorias[es_vocal] <- "Vocales"
categorias           <- factor(categorias, levels = estados)

f_abs <- table(categorias)
n_car <- length(categorias)
f_rel <- as.numeric(f_abs) / n_car
names(f_rel) <- estados

cat("\n=== APARTADO 1b: CLASIFICACIÓN Y FRECUENCIAS ===\n")
cat("Total de caracteres analizados (n):", n_car, "\n")
frecuencias <- data.frame(
  Categoria = estados,
  Absoluta  = as.integer(f_abs),
  Relativa  = round(f_rel, 4),
  Porcentaje = round(100 * f_rel, 2)
)
print(frecuencias, row.names = FALSE)

# 1c) Estimación por máxima verosimilitud (multinomial) ------------------------
recuentos <- as.numeric(f_abs)
p_hat     <- recuentos / n_car
names(p_hat) <- estados

log_verosimilitud <- function(prob_v, prob_c) {
  prob_o <- 1 - prob_v - prob_c
  if (prob_v <= 0 || prob_c <= 0 || prob_o <= 0) return(NA)
  recuentos[1] * log(prob_v) + recuentos[2] * log(prob_c) + recuentos[3] * log(prob_o)
}
val_max <- log_verosimilitud(p_hat[1], p_hat[2])

cat("\n=== APARTADO 1c: ESTIMADORES DE MÁXIMA VEROSIMILITUD (MULTINOMIAL) ===\n")
print(round(p_hat, 4))
cat(sprintf("Log-verosimilitud (núcleo sin constante combinatoria) en el máximo: %.2f\n", val_max))

# 1d) Modelización del grafo y matriz de transición ----------------------------
origen  <- categorias[-n_car]
destino <- categorias[-1]

recuentos_trans <- table(Origen = origen, Destino = destino)
P <- prop.table(recuentos_trans, margin = 1)

# Distribución estacionaria teórica (autovector izquierdo asociado a lambda = 1)
eig <- eigen(t(P))
idx_1 <- which.min(abs(Re(eig$values) - 1))
pi_est <- Re(eig$vectors[, idx_1])
pi_est <- pi_est / sum(pi_est)
names(pi_est) <- estados

cat("\n=== APARTADO 1d: MATRIZ DE TRANSICIÓN Y DISTRIBUCIÓN ESTACIONARIA ===\n")
cat("Conteos de pares consecutivos (c_t, c_{t+1}):\n")
print(recuentos_trans)
cat("\nMatriz de probabilidades de transición P:\n")
print(round(P, 4))
cat("\nDistribución estacionaria teórica pi (pi * P = pi):\n")
print(round(pi_est, 4))
cat("Máxima diferencia |pi - p_hat|:", format(max(abs(pi_est - p_hat)), scientific = TRUE, digits = 3), "\n")

# 1e) Simulación estocástica (N in {100, 1000, 10000}, M = 30) -----------------
set.seed(2000)
longitudes <- c(100, 1000, 10000)
M <- 30

simular_secuencia <- function(longitud, matriz_P, prob_ini) {
  sec <- character(longitud)
  sec[1] <- sample(estados, size = 1, prob = prob_ini)
  for (pos in 2:longitud) {
    sec[pos] <- sample(estados, size = 1, prob = matriz_P[sec[pos - 1], ])
  }
  sec
}

frec_por_N   <- list()
medias       <- matrix(0, nrow = 3, ncol = 3, dimnames = list(longitudes, estados))
desviaciones <- matrix(0, nrow = 3, ncol = 3, dimnames = list(longitudes, estados))

for (k in seq_along(longitudes)) {
  N_len <- longitudes[k]
  acum  <- replicate(3, matrix(0, nrow = N_len, ncol = M), simplify = FALSE)
  for (m in seq_len(M)) {
    sec <- simular_secuencia(N_len, P, p_hat)
    for (j in 1:3) {
      acum[[j]][, m] <- cumsum(sec == estados[j]) / seq_len(N_len)
    }
  }
  frec_por_N[[as.character(N_len)]] <- acum
  for (j in 1:3) {
    finales <- acum[[j]][N_len, ]
    medias[k, j]       <- mean(finales)
    desviaciones[k, j] <- sd(finales)
  }
}

cat("\n=== APARTADO 1e: RESUMEN DE LAS M = 30 SIMULACIONES ===\n")
cat("Medias de las frecuencias relativas finales:\n")
print(round(medias, 4))
cat("\nDesviaciones típicas de las frecuencias relativas finales:\n")
print(round(desviaciones, 4))

sink()

# ==============================================================================
# GRÁFICOS DE ALTA RESOLUCIÓN PARA LA MEMORIA Y APÉNDICE
# ==============================================================================
col_urjc  <- "#C8102E"
col_dark  <- "#1F2937"
col_slate <- "#4B5563"
col_cats  <- c("#2563EB", "#C8102E", "#4B5563")

# --- Figura 1 (Ej. 1b, 1c y 1d): Panel 1x3 compacto para la memoria ----------
png("assets/imagenes/ej1_2/ej1_descriptiva_mle_grafo.png", width = 3000, height = 1050, res = 300)
par(mfrow = c(1, 3), bg = "white", family = "sans",
    col.axis = col_dark, col.lab = col_dark, col.main = col_dark)

# Panel 1: Frecuencias relativas
par(mar = c(4.2, 4.2, 3.2, 1.2))
bp <- barplot(f_rel, col = col_cats, border = NA, ylim = c(0, 0.58),
              ylab = "Frecuencia relativa", main = "(a) Distribución de caracteres",
              cex.main = 1.0, cex.lab = 0.92, cex.axis = 0.85)
grid(nx = NA, ny = NULL, col = "#E5E7EB", lty = 1)
bp <- barplot(f_rel, col = col_cats, border = NA, ylim = c(0, 0.58),
              add = TRUE, axes = FALSE, axisnames = FALSE)
text(bp, f_rel + 0.025, labels = sprintf("%.4f\n(%.1f%%)", f_rel, 100 * f_rel),
     cex = 0.78, font = 2, col = col_dark)

# Panel 2: Log-verosimilitud relativa cerca del máximo
par(mar = c(4.2, 4.2, 3.2, 1.2))
vals_v <- seq(p_hat[1] - 0.10, p_hat[1] + 0.10, length.out = 80)
vals_c <- seq(p_hat[2] - 0.10, p_hat[2] + 0.10, length.out = 80)
z_mat  <- outer(vals_v, vals_c, Vectorize(function(a, b) log_verosimilitud(a, b) - val_max))
image(vals_v, vals_c, z_mat, col = hcl.colors(40, "YlOrRd", rev = FALSE),
      xlab = expression(p[V]~"(Vocales)"), ylab = expression(p[C]~"(Consonantes)"),
      main = "(b) Log-verosimilitud relativa",
      cex.main = 1.0, cex.lab = 0.92, cex.axis = 0.85)
contour(vals_v, vals_c, z_mat, add = TRUE, drawlabels = TRUE, labcex = 0.65, col = col_dark)
points(p_hat[1], p_hat[2], pch = 19, col = "#1D4ED8", cex = 1.4)
legend("topright", legend = sprintf("EMV (%.3f, %.3f)", p_hat[1], p_hat[2]),
       pch = 19, col = "#1D4ED8", bty = "o", bg = "white", box.col = "#D1D5DB", cex = 0.76)

# Panel 3: Grafo dirigido ponderado (con espacio suficiente para auto-bucles)
par(mar = c(0.8, 0.6, 3.2, 0.6))
grafo <- graph_from_adjacency_matrix(as.matrix(P), mode = "directed", weighted = TRUE)
E(grafo)$label <- sprintf("%.2f", E(grafo)$weight)
E(grafo)$width <- 0.8 + 5.0 * E(grafo)$weight
lay <- matrix(c(0, 0.72, -0.75, -0.50, 0.75, -0.50), ncol = 2, byrow = TRUE)
# Ángulo de cada auto-bucle hacia el exterior (en igraph: -pi/2=Norte, 3pi/4=SO, pi/4=SE)
loop_ang <- rep(0, ecount(grafo))
ends_e <- ends(grafo, E(grafo), names = FALSE)
for (e_i in seq_len(ecount(grafo))) {
  if (ends_e[e_i, 1] == ends_e[e_i, 2]) {
    v_id <- ends_e[e_i, 1]
    loop_ang[e_i] <- c(-pi / 2, 3 * pi / 4, pi / 4)[v_id]
  }
}
plot(grafo, layout = lay, rescale = FALSE,
     xlim = c(-1.45, 1.45), ylim = c(-1.18, 1.48),
     vertex.size = 44, vertex.color = c("#DBEAFE", "#FDE8EC", "#E5E7EB"),
     vertex.frame.color = col_dark, vertex.label.color = col_dark,
     vertex.label.cex = 0.78, vertex.label.font = 2,
     edge.arrow.size = 0.42, edge.curved = 0.25,
     edge.color = col_slate, edge.label.color = col_dark,
     edge.label.cex = 0.74, edge.loop.angle = loop_ang,
     main = "(c) Grafo dirigido de transición")
dev.off()

# --- Figura 2 (Ej. 1e): Evolución de frecuencias relativas acumuladas (3x3) ---
png("assets/imagenes/ej1_2/ej1_simulaciones.png", width = 2850, height = 2100, res = 300)
par(mfrow = c(3, 3), mar = c(3.8, 4.0, 2.8, 1.0), bg = "white",
    family = "sans", col.axis = col_dark, col.lab = col_dark, col.main = col_dark)
for (k in 1:3) {
  N_len <- longitudes[k]
  for (j in 1:3) {
    matplot(seq_len(N_len), frec_por_N[[as.character(N_len)]][[j]],
            type = "l", lty = 1, col = adjustcolor("#6B7280", alpha.f = 0.55),
            ylim = c(0, 0.85),
            xlab = ifelse(k == 3, "Paso (t)", ""),
            ylab = ifelse(j == 1, "Frec. relativa acum.", ""),
            main = sprintf("%s (N = %s)", estados[j],
                           format(N_len, big.mark = ".", decimal.mark = ",")),
            cex.main = 0.95, cex.lab = 0.88, cex.axis = 0.82)
    abline(h = p_hat[j], col = col_urjc, lty = 2, lwd = 2.0)
  }
}
dev.off()

# --- Figura 3 (Ej. 2): Evolución de medias y desviaciones típicas (2x3) -------
png("assets/imagenes/ej1_2/ej2_medias_dt.png", width = 2700, height = 1500, res = 300)
par(mfrow = c(2, 3), mar = c(4.0, 4.2, 3.0, 1.2), bg = "white",
    family = "sans", col.axis = col_dark, col.lab = col_dark, col.main = col_dark)
for (j in 1:3) {
  yr <- range(c(medias[, j], p_hat[j]))
  pad <- max(diff(yr) * 0.25, 0.005)
  plot(1:3, medias[, j], type = "b", pch = 19, col = "#1D4ED8", lwd = 2, xaxt = "n",
       ylim = c(yr[1] - pad, yr[2] + pad),
       xlab = "Longitud N", ylab = "Media de 30 sims.",
       main = paste("Media —", estados[j]), cex.main = 0.95, cex.lab = 0.88, cex.axis = 0.84)
  axis(1, at = 1:3, labels = c("100", "1.000", "10.000"))
  abline(h = p_hat[j], col = col_urjc, lty = 2, lwd = 1.8)
}
for (j in 1:3) {
  plot(1:3, desviaciones[, j], type = "b", pch = 19, col = col_urjc, lwd = 2, xaxt = "n",
       ylim = c(0, max(desviaciones[, j]) * 1.15),
       xlab = "Longitud N", ylab = "Desviación típica",
       main = paste("Desviación típica —", estados[j]), cex.main = 0.95, cex.lab = 0.88, cex.axis = 0.84)
  axis(1, at = 1:3, labels = c("100", "1.000", "10.000"))
}
dev.off()

cat("Figuras y salida de Ejercicios 1 y 2 generadas correctamente.\n")
