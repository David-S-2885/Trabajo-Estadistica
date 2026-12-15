# ==============================================================================
# Práctica: Estadística con R — Ejercicio 4: Inferencia estadística
# Dataset: Wholesale customers (Cardoso, 2013) — descarga directa desde UCI
# Variables cuantitativas: Grocery y Detergents_Paper
# Variables cualitativas: Channel (Horeca, Retail) y Region (Lisboa, Oporto, Otras)
# Muestra: la misma del Ejercicio 3 (estratificada por Channel, n = 220, seed = 2026)
# ==============================================================================

# 1. Descarga autocontenida del dataset desde UCI y validación de requisitos ---
url_datos <- "https://archive.ics.uci.edu/static/public/292/wholesale+customers.zip"

zipfile <- tempfile(fileext = ".zip")
download.file(url_datos, zipfile, mode = "wb", quiet = TRUE)

carpeta <- tempfile()
dir.create(carpeta)
unzip(zipfile, exdir = carpeta)

fichero <- list.files(
  carpeta,
  pattern = "Wholesale customers data\\.csv$",
  recursive = TRUE,
  full.names = TRUE
)
datos_orig <- read.csv(fichero[1], stringsAsFactors = FALSE)

# Etiquetado de factores según la ficha de UCI
datos_orig$Channel <- factor(datos_orig$Channel,
                             levels = 1:2,
                             labels = c("Horeca", "Retail"))
datos_orig$Region  <- factor(datos_orig$Region,
                             levels = 1:3,
                             labels = c("Lisboa", "Oporto", "Otras"))

vars_cuanti  <- c("Grocery", "Detergents_Paper")
datos_brutos <- datos_orig[, c("Channel", "Region", vars_cuanti)]
datos        <- datos_brutos[complete.cases(datos_brutos), ]
N            <- nrow(datos)

# 2. Muestreo estratificado por Channel (idéntico al Ejercicio 3) --------------
set.seed(2026)
N_h <- table(datos$Channel)
n   <- 220
n_h <- round(n * N_h / N) # 149 Horeca y 71 Retail

indices <- unlist(lapply(names(N_h), function(h) {
  sample(which(datos$Channel == h), size = n_h[h])
}))
muestra <- datos[sort(indices), ]

# Guardar salida en assets/salidas/ej4_salida_R.txt para el Apéndice C
dir.create("assets/salidas", recursive = TRUE, showWarnings = FALSE)
sink("assets/salidas/ej4_salida_R.txt", split = TRUE)

cat("=== EJERCICIO 4: INFERENCIA ESTADÍSTICA (n = 220) ===\n\n")
cat("Observaciones completas (N):", N, "| Valores perdidos (NA):", sum(is.na(datos)), "\n")
cat("Reparto en la muestra:\n")
tabla_cr <- table(Canal = muestra$Channel, Region = muestra$Region)
print(addmargins(tabla_cr))

# 3. Apartado (a): Intervalos de confianza al 95% para la media poblacional ----
cat("\n--- (a) INTERVALOS DE CONFIANZA AL 95% PARA LA MEDIA ---\n")
ic_res <- list()
for (v in vars_cuanti) {
  x      <- muestra[[v]]
  media  <- mean(x)
  desv   <- sd(x)
  ee     <- desv / sqrt(length(x))
  t_crit <- qt(0.975, df = length(x) - 1)
  me     <- t_crit * ee
  tt     <- t.test(x, conf.level = 0.95)
  ic     <- tt$conf.int

  ic_res[[v]] <- list(media = media, sd = desv, ee = ee, me = me,
                      lwr = ic[1], upr = ic[2], media_pob = mean(datos[[v]]))

  cat(sprintf("\nVariable: %s\n", v))
  cat(sprintf("  Media = %.2f | DT = %.2f | Error estándar = %.2f\n", media, desv, ee))
  cat(sprintf("  t_crit (gl=%d) = %.4f | Margen de error = %.2f (%.1f%% de la media)\n",
              length(x) - 1, t_crit, me, 100 * me / media))
  cat(sprintf("  IC 95%% = [%.2f, %.2f]\n", ic[1], ic[2]))
  cat(sprintf("  Media del fichero completo (N=440) = %.2f\n", mean(datos[[v]])))
}

# IC con el estimador del muestreo estratificado (diseño del Ejercicio 3).
# Sin corrección por población finita: la población de referencia no son los 440.
cat("\nIC 95% con el estimador estratificado (EE = sqrt(sum(W_h^2 s_h^2 / n_h)), gl = n - 2):\n")
W_h <- as.numeric(N_h) / N
for (v in vars_cuanti) {
  x     <- muestra[[v]]
  s_h   <- tapply(x, muestra$Channel, sd)
  m_st  <- sum(W_h * tapply(x, muestra$Channel, mean))
  ee_st <- sqrt(sum(W_h^2 * s_h^2 / as.numeric(n_h)))
  me_st <- qt(0.975, df = n - length(n_h)) * ee_st
  cat(sprintf("  %s: media = %.2f | EE = %.2f | margen = %.2f (%.1f%%) | IC 95%% = [%.2f, %.2f]\n",
              v, m_st, ee_st, me_st, 100 * me_st / m_st, m_st - me_st, m_st + me_st))
}

# 4. Apartado (b.1): Comparación de medias entre DOS grupos (Channel) ----------
cat("\n--- (b.1) COMPARACIÓN DE MEDIAS POR CHANNEL (2 GRUPOS) ---\n")
for (v in vars_cuanti) {
  cat(sprintf("\n>> %s según Channel\n", v))
  f_form <- as.formula(paste(v, "~ Channel"))

  # Comprobación de igualdad de varianzas (test F)
  vt <- var.test(f_form, data = muestra)
  print(vt)

  # Prueba t de Welch (varianzas desiguales) e IC 95% para la diferencia
  tt <- t.test(f_form, data = muestra, var.equal = FALSE, conf.level = 0.95)
  print(tt)
}

# 5. Apartado (b.2): Comparación de medias entre MÁS DE DOS grupos (Region) ----
cat("\n--- (b.2) COMPARACIÓN DE MEDIAS POR REGION (3 GRUPOS - ANOVA) ---\n")
for (v in vars_cuanti) {
  cat(sprintf("\n>> %s según Region\n", v))
  f_form <- as.formula(paste(v, "~ Region"))

  # Comprobación de homocedasticidad (Bartlett)
  print(bartlett.test(f_form, data = muestra))

  # ANOVA de un factor
  modelo_aov <- aov(f_form, data = muestra)
  print(summary(modelo_aov))

  # Post-hoc de Tukey solo si el ANOVA es significativo (p < 0.05)
  p_aov <- summary(modelo_aov)[[1]][["Pr(>F)"]][1]
  if (p_aov < 0.05) {
    print(TukeyHSD(modelo_aov))
  } else {
    cat("ANOVA no significativo (p =", round(p_aov, 4), ">= 0.05): no procede Tukey.\n")
  }
}

# Bartlett rechaza la homocedasticidad en escala original: se repite en logaritmos
cat("\n--- (b.2') REGION EN ESCALA LOGARÍTMICA Y COMPROBACIONES DE ROBUSTEZ ---\n")
for (v in vars_cuanti) {
  cat(sprintf("\n>> log(%s) según Region\n", v))
  f_log <- as.formula(paste0("log(", v, ") ~ Region"))
  print(bartlett.test(f_log, data = muestra))
  aov_log <- aov(f_log, data = muestra)
  print(summary(aov_log))
  cat("Medias geométricas por región (u.m.):\n")
  print(round(exp(tapply(log(muestra[[v]]), muestra$Region, mean)), 0))
  if (summary(aov_log)[[1]][["Pr(>F)"]][1] < 0.05) {
    tk <- TukeyHSD(aov_log)
    print(tk)
    cat("Cocientes de medias geométricas e IC 95% simultáneos:\n")
    print(round(exp(tk$Region[, c("diff", "lwr", "upr")]), 3))
  } else {
    cat("ANOVA en log no significativo: no procede Tukey.\n")
  }
  print(oneway.test(as.formula(paste(v, "~ Region")), data = muestra))   # ANOVA de Welch
  print(kruskal.test(as.formula(paste(v, "~ Region")), data = muestra))  # Kruskal-Wallis
  cat("Efecto de Region controlando por Channel (escala log):\n")
  print(anova(lm(as.formula(paste0("log(", v, ") ~ Channel + Region")), data = muestra)))
}

# 6. Apartado (c): Contrastes chi-cuadrado -------------------------------------
cat("\n--- (c.1) CONTRASTE CHI-CUADRADO DE BONDAD DE AJUSTE (Region) ---\n")
obs_region <- table(muestra$Region)
chi_gof <- chisq.test(obs_region, p = c(1/3, 1/3, 1/3))
print(chi_gof)
cat("Frecuencias observadas:\n"); print(chi_gof$observed)
cat("Frecuencias esperadas:\n");  print(round(chi_gof$expected, 2))

cat("\n--- (c.2) CONTRASTE CHI-CUADRADO DE INDEPENDENCIA (Channel x Region) ---\n")
chi_ind <- chisq.test(tabla_cr, correct = FALSE)
print(chi_ind)
cat("Frecuencias observadas:\n"); print(chi_ind$observed)
cat("Frecuencias esperadas:\n");  print(round(chi_ind$expected, 2))
cat("Mínima frecuencia esperada:", round(min(chi_ind$expected), 2), "\n")

# Referencia con los 440 clientes completos del fichero
cat("\nReferencia sobre el fichero completo (N = 440):\n")
print(chisq.test(table(datos$Channel, datos$Region), correct = FALSE))

sink()

# ==============================================================================
# 7. GRÁFICOS PARA LA MEMORIA
# ==============================================================================
dir.create("assets/imagenes", recursive = TRUE, showWarnings = FALSE)

col_urjc <- "#C8102E"
col_dark <- "#1F2937"

# --- Figura 1: Intervalos de confianza al 95% ---
png("assets/imagenes/ej4_ic_medias.png", width = 2700, height = 1120, res = 300)
par(mfrow = c(1, 2), mar = c(4.5, 4.4, 3.4, 1.8), bg = "white",
    family = "sans", col.axis = col_dark, col.lab = col_dark, col.main = col_dark)

plot_ic <- function(var_name, titulo, res_obj, xlim_max) {
  x_vals <- muestra[[var_name]]
  hist(x_vals, breaks = 25, freq = FALSE, col = "#F3F4F6", border = "#D1D5DB",
       main = titulo, xlab = "Gasto anual (u.m.)", ylab = "Densidad",
       xlim = c(0, xlim_max), cex.main = 0.95, cex.lab = 0.90, cex.axis = 0.82)
  usr <- par("usr")
  rect(res_obj$lwr, usr[3], res_obj$upr, usr[4],
       col = adjustcolor(col_urjc, alpha.f = 0.16), border = NA)
  abline(v = c(res_obj$lwr, res_obj$upr), col = col_urjc, lty = 2, lwd = 1.6)
  abline(v = res_obj$media, col = col_urjc, lwd = 2.4)
  abline(v = res_obj$media_pob, col = col_dark, lty = 3, lwd = 2.0)

  y_bar <- usr[4] * 0.82
  arrows(res_obj$lwr, y_bar, res_obj$upr, y_bar,
         angle = 90, code = 3, length = 0.06, col = col_urjc, lwd = 2.2)
  points(res_obj$media, y_bar, pch = 19, col = col_urjc, cex = 1.15)

  legend("topright",
         legend = c(
           sprintf("Media muestral: %.1f", res_obj$media),
           sprintf("IC 95%%: [%.1f, %.1f]", res_obj$lwr, res_obj$upr),
           sprintf("Media fichero (N=440): %.1f", res_obj$media_pob)
         ),
         col = c(col_urjc, col_urjc, col_dark),
         lty = c(1, 2, 3), lwd = c(2.2, 1.6, 2.0),
         bty = "o", bg = "white", box.col = "#D1D5DB", cex = 0.74)
}

plot_ic("Grocery", "IC 95% para la media: Grocery (n = 220)",
        ic_res$Grocery, xlim_max = 60000)
plot_ic("Detergents_Paper", "IC 95% para la media: Detergents_Paper (n = 220)",
        ic_res$Detergents_Paper, xlim_max = 30000)
dev.off()

# --- Figura 2: Comparación de medias por Channel (t de Welch) y Region (ANOVA) ---
png("assets/imagenes/ej4_comparacion_grupos.png", width = 2700, height = 1950, res = 300)
par(mfrow = c(2, 2), mar = c(4.3, 4.6, 4.1, 1.6), bg = "white",
    family = "sans", col.axis = col_dark, col.lab = col_dark, col.main = col_dark)

add_means <- function(y, g) {
  ms <- tapply(y, g, mean)
  points(seq_along(ms), ms, pch = 18, col = col_urjc, cex = 1.6)
}

boxplot(Grocery ~ Channel, data = muestra,
        col = c("#E5E7EB", "#F9C6D0"), border = col_dark,
        outline = TRUE, pch = 16, cex = 0.6,
        main = "Grocery según Channel\n(t de Welch = -7,12; p = 5,57e-10)",
        xlab = "Canal", ylab = "Gasto anual en Grocery (u.m.)",
        cex.main = 0.92, cex.lab = 0.90, cex.axis = 0.85)
grid(nx = NA, ny = NULL, col = "#E5E7EB", lty = 1)
add_means(muestra$Grocery, muestra$Channel)
legend("topleft", legend = "Media de grupo", pch = 18, col = col_urjc,
       pt.cex = 1.4, bty = "n", cex = 0.80)

boxplot(Grocery ~ Region, data = muestra,
        col = c("#E5E7EB", "#D1D5DB", "#F3F4F6"), border = col_dark,
        outline = TRUE, pch = 16, cex = 0.6,
        main = "Grocery según Region\n(ANOVA: F = 2,89; p = 0,058)",
        xlab = "Región", ylab = "Gasto anual en Grocery (u.m.)",
        cex.main = 0.92, cex.lab = 0.90, cex.axis = 0.85)
grid(nx = NA, ny = NULL, col = "#E5E7EB", lty = 1)
add_means(muestra$Grocery, muestra$Region)

boxplot(Detergents_Paper ~ Channel, data = muestra,
        col = c("#E5E7EB", "#F9C6D0"), border = col_dark,
        outline = TRUE, pch = 16, cex = 0.6,
        main = "Detergents_Paper según Channel\n(t de Welch = -7,70; p = 5,91e-11)",
        xlab = "Canal", ylab = "Gasto anual en Detergents_Paper (u.m.)",
        cex.main = 0.92, cex.lab = 0.90, cex.axis = 0.85)
grid(nx = NA, ny = NULL, col = "#E5E7EB", lty = 1)
add_means(muestra$Detergents_Paper, muestra$Channel)

boxplot(Detergents_Paper ~ Region, data = muestra,
        col = c("#E5E7EB", "#D1D5DB", "#F3F4F6"), border = col_dark,
        outline = TRUE, pch = 16, cex = 0.6,
        main = "Detergents_Paper según Region\n(ANOVA: F = 2,92; p = 0,056)",
        xlab = "Región", ylab = "Gasto anual en Detergents_Paper (u.m.)",
        cex.main = 0.92, cex.lab = 0.90, cex.axis = 0.85)
grid(nx = NA, ny = NULL, col = "#E5E7EB", lty = 1)
add_means(muestra$Detergents_Paper, muestra$Region)
dev.off()

# --- Figura 3: Contrastes Chi-cuadrado ---
png("assets/imagenes/ej4_chi2_categoricas.png", width = 2700, height = 1200, res = 300)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 4.2, 1.8), bg = "white",
    family = "sans", col.axis = col_dark, col.lab = col_dark, col.main = col_dark)

mat_gof <- rbind(Observada = as.numeric(chi_gof$observed),
                 Esperada  = as.numeric(chi_gof$expected))
colnames(mat_gof) <- names(obs_region)
bp1 <- barplot(mat_gof, beside = TRUE, col = c(col_urjc, col_dark),
               border = NA, ylim = c(0, 198),
               main = "Bondad de ajuste de Region\n(Chi2 = 191,57; gl = 2; p < 2,2e-16)",
               xlab = "Región", ylab = "Frecuencia (n = 220)",
               cex.main = 0.92, cex.lab = 0.90, cex.axis = 0.85)
grid(nx = NA, ny = NULL, col = "#E5E7EB", lty = 1)
bp1 <- barplot(mat_gof, beside = TRUE, col = c(col_urjc, col_dark),
               border = NA, ylim = c(0, 198), add = TRUE, axes = FALSE, axisnames = FALSE)
text(bp1, mat_gof + 7, labels = round(mat_gof, 1), cex = 0.78, col = col_dark, font = 2)
legend("topleft", legend = c("Observada", "Esperada (1/3 cada una)"),
       fill = c(col_urjc, col_dark), border = NA, bty = "n", cex = 0.80)

prop_cond <- prop.table(tabla_cr, margin = 2) * 100
bp2 <- barplot(prop_cond, beside = FALSE, col = c(col_dark, col_urjc),
               border = "white", ylim = c(0, 118),
               main = "Independencia Channel x Region\n(Chi2 = 6,92; gl = 2; p = 0,031)",
               xlab = "Región", ylab = "Porcentaje de clientes (%)",
               cex.main = 0.92, cex.lab = 0.90, cex.axis = 0.85)
abline(h = 67.7, col = "white", lty = 2, lwd = 1.6)
text(bp2, prop_cond[1, ] / 2,
     labels = sprintf("%.1f%%", prop_cond[1, ]), col = "white", font = 2, cex = 0.82)
text(bp2, prop_cond[1, ] + prop_cond[2, ] / 2,
     labels = sprintf("%.1f%%", prop_cond[2, ]), col = "white", font = 2, cex = 0.82)
legend("top", legend = c("Horeca (67,7%)", "Retail (32,3%)"),
       fill = c(col_dark, col_urjc), border = NA, horiz = TRUE, bty = "n", cex = 0.80)
dev.off()
