# ==============================================================================
# Práctica: Estadística con R — Ejercicio 4: Inferencia estadística
# Universidad Rey Juan Carlos | Grado en Matemáticas | Curso 2026-2027
# Dataset: Wholesale customers (Cardoso, 2013) — descarga autocontenida desde UCI
# Variables cuantitativas: Grocery y Detergents_Paper
# Variables cualitativas: Channel (Horeca, Retail) y Region (Lisboa, Oporto, Otras)
# Muestra: Idéntica a la del Ejercicio 3 — estratificada proporcional por Channel,
#          n = 220 (149 Horeca, 71 Retail), set.seed(2026)
# ==============================================================================

# 1. Descarga autocontenida desde UCI y validación de requisitos (estilo paddy.pdf)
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

# Codificación oficial de factores (ficha UCI)
datos_orig$Channel <- factor(datos_orig$Channel,
                             levels = 1:2,
                             labels = c("Horeca", "Retail"))
datos_orig$Region  <- factor(datos_orig$Region,
                             levels = 1:3,
                             labels = c("Lisboa", "Oporto", "Otras"))

# Selección de las 4 variables del estudio y filtrado de filas completas
vars_cuanti  <- c("Grocery", "Detergents_Paper")
datos_brutos <- datos_orig[, c("Channel", "Region", vars_cuanti)]

n_inicial <- nrow(datos_brutos)
datos     <- datos_brutos[complete.cases(datos_brutos), ]
N         <- nrow(datos)

# 2. Muestreo aleatorio estratificado proporcional por Channel (IDÉNTICO al Ej. 3)
set.seed(2026)
N_h <- table(datos$Channel)
n   <- 220
n_h <- round(n * N_h / N) # 149 Horeca y 71 Retail (f = 1/2 exacto)

indices <- unlist(lapply(names(N_h), function(h) {
  sample(which(datos$Channel == h), size = n_h[h])
}))
muestra <- datos[sort(indices), ]

# Guardar salida completa en assets/salidas/ej4_salida_R.txt para el Apéndice
dir.create("assets/salidas", recursive = TRUE, showWarnings = FALSE)
sink("assets/salidas/ej4_salida_R.txt", split = TRUE)

cat("======================================================================\n")
cat("EJERCICIO 4: INFERENCIA ESTADÍSTICA — WHOLESALE CUSTOMERS (n = 220)\n")
cat("======================================================================\n\n")

cat("--- VALIDACIÓN AUTOCONTENIDA DEL DATASET (UCI) ---\n")
cat("Observaciones iniciales:", n_inicial, "| Completas (N):", N, "| N >= 300:", N >= 300, "\n")
valores_distintos <- sapply(datos[vars_cuanti], function(x) length(unique(x)))
prop_maxima       <- sapply(datos[vars_cuanti], function(x) max(table(x)) / length(x))
cat("Valores distintos (>= 5):\n"); print(valores_distintos)
cat("Proporción máxima de un único valor (<= 0.50):\n"); print(round(prop_maxima, 4))
freq_region <- table(datos$Region)
freq_canal  <- table(datos$Channel)
cat("Region (>= 3 niveles, >= 30/nivel):\n"); print(freq_region)
cat("Channel (>= 2 niveles, >= 20/nivel):\n"); print(freq_canal)
cat("Valores perdidos (NA):", sum(is.na(datos)), "\n\n")

cat("--- MUESTRA ESTRATIFICADA (IDÉNTICA AL EJ. 3, set.seed(2026)) ---\n")
print(table(Canal = muestra$Channel))
print(table(Region = muestra$Region))
tabla_cr <- table(Canal = muestra$Channel, Region = muestra$Region)
cat("\nTabla cruzada Channel x Region:\n")
print(addmargins(tabla_cr))

# 3. Apartado 4a: Intervalos de confianza al 95% para la media poblacional -----
cat("\n=== APARTADO 4a: INTERVALOS DE CONFIANZA AL 95% ===\n")
ic_res <- list()
for (v in vars_cuanti) {
  x <- muestra[[v]]
  n_v   <- length(x)
  media <- mean(x)
  desv  <- sd(x)
  ee    <- desv / sqrt(n_v)
  t_crit <- qt(0.975, df = n_v - 1)
  me    <- t_crit * ee
  tt_1  <- t.test(x, conf.level = 0.95)
  ic    <- tt_1$conf.int
  sw    <- shapiro.test(x)
  media_pob <- mean(datos[[v]])

  fpc    <- sqrt((N - n_v) / (N - 1))
  me_fpc <- me * fpc
  W_h    <- as.numeric(N_h) / N
  s2_h   <- as.numeric(tapply(x, muestra$Channel, var))
  ee_st  <- sqrt(sum((W_h^2) * (1 - as.numeric(n_h) / as.numeric(N_h)) * s2_h / as.numeric(n_h)))
  me_st  <- t_crit * ee_st

  ic_res[[v]] <- list(media = media, sd = desv, ee = ee, me = me,
                      lwr = ic[1], upr = ic[2], media_pob = media_pob)

  cat(sprintf("\nVariable: %s\n", v))
  cat(sprintf("  n = %d | Media = %.2f | DE = %.2f | CV = %.2f%% | EE = %.2f\n",
              n_v, media, desv, 100 * desv / media, ee))
  cat(sprintf("  t_crit (gl=%d) = %.4f | Margen de error = %.2f (%.2f%% de la media)\n",
              n_v - 1, t_crit, me, 100 * me / media))
  cat(sprintf("  IC 95%% (t estándar) = [%.2f, %.2f]\n", ic[1], ic[2]))
  cat(sprintf("  Con FPC (FPC=%.4f): ME_fpc = %.2f, IC = [%.2f, %.2f]\n",
              fpc, me_fpc, media - me_fpc, media + me_fpc))
  cat(sprintf("  Varianza estratificada + FPC: EE_st = %.2f, ME_st = %.2f, IC = [%.2f, %.2f]\n",
              ee_st, me_st, media - me_st, media + me_st))
  cat(sprintf("  Media dataset completo (N=440) = %.2f (¿en IC estándar? %s)\n",
              media_pob, ifelse(media_pob >= ic[1] & media_pob <= ic[2], "SÍ", "NO")))
  cat(sprintf("  Shapiro-Wilk: W = %.4f, p-valor = %.4e\n", sw$statistic, sw$p.value))
}

# 4. Apartado 4b (i): Comparación de medias entre DOS grupos (Channel) ---------
cat("\n=== APARTADO 4b (i): COMPARACIÓN POR CHANNEL (2 GRUPOS) ===\n")
for (v in vars_cuanti) {
  cat(sprintf("\n--- Variable: %s por Channel ---\n", v))
  f_form <- as.formula(paste(v, "~ Channel"))

  medias <- tapply(muestra[[v]], muestra$Channel, mean)
  sds    <- tapply(muestra[[v]], muestra$Channel, sd)
  ns     <- tapply(muestra[[v]], muestra$Channel, length)
  print(data.frame(n = ns, Media = round(medias, 2), DE = round(sds, 2)))

  vt <- var.test(f_form, data = muestra)
  fk <- fligner.test(f_form, data = muestra)
  cat(sprintf("Test F homocedasticidad: F = %.4f (gl = %d, %d), p = %.4e\n",
              vt$statistic, vt$parameter[1], vt$parameter[2], vt$p.value))
  cat(sprintf("Test Fligner-Killeen: chi2 = %.4f (gl = %d), p = %.4e\n",
              fk$statistic, fk$parameter, fk$p.value))

  tt <- t.test(f_form, data = muestra, var.equal = FALSE, conf.level = 0.95)
  cat(sprintf("Welch t = %.4f | gl = %.3f | p-valor = %.4e\n",
              tt$statistic, tt$parameter, tt$p.value))
  cat(sprintf("Diferencia de medias (Horeca - Retail) = %.2f\n",
              tt$estimate[1] - tt$estimate[2]))
  cat(sprintf("IC 95%% diferencia = [%.2f, %.2f]\n", tt$conf.int[1], tt$conf.int[2]))

  wt <- wilcox.test(f_form, data = muestra)
  tt_log <- t.test(as.formula(paste("log10(", v, ") ~ Channel")),
                   data = muestra, var.equal = FALSE)
  cat(sprintf("Wilcoxon-Mann-Whitney: W = %.1f, p-valor = %.4e\n",
              wt$statistic, wt$p.value))
  cat(sprintf("Welch en log10: t = %.4f (gl = %.2f), p-valor = %.4e\n",
              tt_log$statistic, tt_log$parameter, tt_log$p.value))
}

# 5. Apartado 4b (ii): Comparación de medias entre MÁS DE DOS grupos (Region) --
cat("\n=== APARTADO 4b (ii): COMPARACIÓN POR REGION (3 GRUPOS - ANOVA) ===\n")
for (v in vars_cuanti) {
  cat(sprintf("\n--- Variable: %s por Region ---\n", v))
  f_form <- as.formula(paste(v, "~ Region"))

  medias <- tapply(muestra[[v]], muestra$Region, mean)
  sds    <- tapply(muestra[[v]], muestra$Region, sd)
  ns     <- tapply(muestra[[v]], muestra$Region, length)
  print(data.frame(n = ns, Media = round(medias, 2), DE = round(sds, 2)))

  bt <- bartlett.test(f_form, data = muestra)
  fk <- fligner.test(f_form, data = muestra)
  cat(sprintf("Bartlett: K2 = %.4f (gl = %d), p = %.4e\n",
              bt$statistic, bt$parameter, bt$p.value))
  cat(sprintf("Fligner-Killeen: chi2 = %.4f (gl = %d), p = %.4f\n",
              fk$statistic, fk$parameter, fk$p.value))

  modelo_aov <- aov(f_form, data = muestra)
  tab_aov <- summary(modelo_aov)[[1]]
  cat(sprintf("ANOVA clásico: F(%d, %d) = %.4f | p-valor = %.4f\n",
              tab_aov$Df[1], tab_aov$Df[2],
              tab_aov[["F value"]][1], tab_aov[["Pr(>F)"]][1]))
  print(tab_aov)

  sw_res <- shapiro.test(residuals(modelo_aov))
  cat(sprintf("Shapiro-Wilk residuos: W = %.4f, p = %.4e\n",
              sw_res$statistic, sw_res$p.value))

  ow <- oneway.test(f_form, data = muestra, var.equal = FALSE)
  kw <- kruskal.test(f_form, data = muestra)
  mod_log <- aov(as.formula(paste("log10(", v, ") ~ Region")), data = muestra)
  tab_log <- summary(mod_log)[[1]]
  cat(sprintf("ANOVA de Welch: F(%.2f, %.2f) = %.4f, p = %.4f\n",
              ow$parameter[1], ow$parameter[2], ow$statistic, ow$p.value))
  cat(sprintf("Kruskal-Wallis: H = %.4f (gl = %d), p = %.4f\n",
              kw$statistic, kw$parameter, kw$p.value))
  cat(sprintf("ANOVA en log10: F(%d, %d) = %.4f, p = %.4f\n",
              tab_log$Df[1], tab_log$Df[2],
              tab_log[["F value"]][1], tab_log[["Pr(>F)"]][1]))

  if (tab_log[["Pr(>F)"]][1] < 0.05 || ow$p.value < 0.05) {
    cat("\nPost-hoc Tukey HSD (escala log10):\n")
    print(TukeyHSD(mod_log))
    cat("Post-hoc Wilcoxon por pares (ajuste Holm):\n")
    print(pairwise.wilcox.test(muestra[[v]], muestra$Region, p.adjust.method = "holm"))
  }
}

# 6. Apartado 4c: Contrastes Chi-cuadrado --------------------------------------
cat("\n=== APARTADO 4c (i): CHI-CUADRADO DE BONDAD DE AJUSTE (Region) ===\n")
obs_region <- table(muestra$Region)
chi_gof <- chisq.test(obs_region, p = c(1/3, 1/3, 1/3))
cat(sprintf("Chi2 = %.4f | gl = %d | p-valor = %.4e\n",
            chi_gof$statistic, chi_gof$parameter, chi_gof$p.value))
cat("Observadas:\n"); print(chi_gof$observed)
cat("Esperadas (uniforme 1/3):\n"); print(round(chi_gof$expected, 2))
cat("Residuos estandarizados:\n"); print(round(chi_gof$stdres, 3))

cat("\n=== APARTADO 4c (ii): CHI-CUADRADO DE INDEPENDENCIA (Channel x Region) ===\n")
chi_ind <- chisq.test(tabla_cr, correct = FALSE)
cat(sprintf("Muestra (n=220): Chi2 = %.4f | gl = %d | p-valor = %.4f\n",
            chi_ind$statistic, chi_ind$parameter, chi_ind$p.value))
cat("Observadas:\n"); print(chi_ind$observed)
cat("Esperadas:\n"); print(round(chi_ind$expected, 2))
cat("Mínima frecuencia esperada (Cochran >= 5):", round(min(chi_ind$expected), 3), "\n")
cat("Residuos estandarizados:\n"); print(round(chi_ind$stdres, 3))

# Comprobación en el dataset completo (N = 440) para contextualizar la fluctuación muestral
chi_ind_pob <- chisq.test(table(datos$Channel, datos$Region), correct = FALSE)
cat(sprintf("\nReferencia dataset completo (N=440): Chi2 = %.4f | gl = %d | p-valor = %.4f\n",
            chi_ind_pob$statistic, chi_ind_pob$parameter, chi_ind_pob$p.value))

sink()

# ==============================================================================
# 7. GENERACIÓN DE GRÁFICOS DE ALTA RESOLUCIÓN PARA LA MEMORIA (n = 220)
# ==============================================================================
dir.create("assets/imagenes", recursive = TRUE, showWarnings = FALSE)

col_urjc  <- "#C8102E"
col_dark  <- "#1F2937"

# --- Figura 1: Intervalos de confianza al 95% para la media poblacional -------
png("assets/imagenes/ej4_ic_medias.png", width = 2700, height = 1120, res = 300)
par(mfrow = c(1, 2), mar = c(4.5, 4.4, 3.4, 1.8), bg = "white",
    family = "sans", col.axis = col_dark, col.lab = col_dark, col.main = col_dark)

plot_ic_panel <- function(var_name, titulo, res_obj, xlim_max) {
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
           sprintf("Media dataset (N=440): %.1f", res_obj$media_pob)
         ),
         col = c(col_urjc, col_urjc, col_dark),
         lty = c(1, 2, 3), lwd = c(2.2, 1.6, 2.0),
         bty = "o", bg = "white", box.col = "#D1D5DB", cex = 0.74)
}

plot_ic_panel("Grocery", "IC 95% para la media: Grocery (n = 220)",
              ic_res$Grocery, xlim_max = 60000)
plot_ic_panel("Detergents_Paper", "IC 95% para la media: Detergents_Paper (n = 220)",
              ic_res$Detergents_Paper, xlim_max = 30000)
dev.off()

# --- Figura 2: Comparación de medias por Channel (Welch) y Region (ANOVA) -----
png("assets/imagenes/ej4_comparacion_grupos.png", width = 2700, height = 1950, res = 300)
par(mfrow = c(2, 2), mar = c(4.3, 4.6, 4.1, 1.6), bg = "white",
    family = "sans", col.axis = col_dark, col.lab = col_dark, col.main = col_dark)

add_means_points <- function(y, g) {
  ms <- tapply(y, g, mean)
  points(seq_along(ms), ms, pch = 18, col = col_urjc, cex = 1.6)
}

boxplot(Grocery ~ Channel, data = muestra,
        col = c("#E5E7EB", "#F9C6D0"), border = col_dark,
        outline = TRUE, pch = 16, cex = 0.6,
        main = "Grocery según Channel\n(Welch: t = -7,12; p = 5,57e-10)",
        xlab = "Canal de distribución", ylab = "Gasto anual en Grocery (u.m.)",
        cex.main = 0.92, cex.lab = 0.90, cex.axis = 0.85)
grid(nx = NA, ny = NULL, col = "#E5E7EB", lty = 1)
add_means_points(muestra$Grocery, muestra$Channel)
legend("topleft", legend = "Media de grupo", pch = 18, col = col_urjc,
       pt.cex = 1.4, bty = "n", cex = 0.80)

boxplot(Grocery ~ Region, data = muestra,
        col = c("#E5E7EB", "#D1D5DB", "#F3F4F6"), border = col_dark,
        outline = TRUE, pch = 16, cex = 0.6,
        main = "Grocery según Region\n(ANOVA: p = 0,058 | Welch: p = 0,026)",
        xlab = "Región geográfica", ylab = "Gasto anual en Grocery (u.m.)",
        cex.main = 0.92, cex.lab = 0.90, cex.axis = 0.85)
grid(nx = NA, ny = NULL, col = "#E5E7EB", lty = 1)
add_means_points(muestra$Grocery, muestra$Region)

boxplot(Detergents_Paper ~ Channel, data = muestra,
        col = c("#E5E7EB", "#F9C6D0"), border = col_dark,
        outline = TRUE, pch = 16, cex = 0.6,
        main = "Detergents_Paper según Channel\n(Welch: t = -7,70; p = 5,91e-11)",
        xlab = "Canal de distribución", ylab = "Gasto anual en Detergents_Paper (u.m.)",
        cex.main = 0.92, cex.lab = 0.90, cex.axis = 0.85)
grid(nx = NA, ny = NULL, col = "#E5E7EB", lty = 1)
add_means_points(muestra$Detergents_Paper, muestra$Channel)

boxplot(Detergents_Paper ~ Region, data = muestra,
        col = c("#E5E7EB", "#D1D5DB", "#F3F4F6"), border = col_dark,
        outline = TRUE, pch = 16, cex = 0.6,
        main = "Detergents_Paper según Region\n(ANOVA: p = 0,056 | Welch: p = 0,145)",
        xlab = "Región geográfica", ylab = "Gasto anual en Detergents_Paper (u.m.)",
        cex.main = 0.92, cex.lab = 0.90, cex.axis = 0.85)
grid(nx = NA, ny = NULL, col = "#E5E7EB", lty = 1)
add_means_points(muestra$Detergents_Paper, muestra$Region)
dev.off()

# --- Figura 3: Contrastes Chi-cuadrado (Bondad de ajuste e Independencia) -----
png("assets/imagenes/ej4_chi2_categoricas.png", width = 2700, height = 1200, res = 300)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 4.2, 1.8), bg = "white",
    family = "sans", col.axis = col_dark, col.lab = col_dark, col.main = col_dark)

mat_gof <- rbind(Observada = as.numeric(chi_gof$observed),
                 Esperada  = as.numeric(chi_gof$expected))
colnames(mat_gof) <- names(obs_region)
bp1 <- barplot(mat_gof, beside = TRUE, col = c(col_urjc, col_dark),
               border = NA, ylim = c(0, 198),
               main = "Bondad de ajuste de Region\n(Chi2 = 191,57; gl = 2; p = 2,51e-42)",
               xlab = "Región", ylab = "Frecuencia (n = 220)",
               cex.main = 0.92, cex.lab = 0.90, cex.axis = 0.85)
grid(nx = NA, ny = NULL, col = "#E5E7EB", lty = 1)
bp1 <- barplot(mat_gof, beside = TRUE, col = c(col_urjc, col_dark),
               border = NA, ylim = c(0, 198), add = TRUE, axes = FALSE, axisnames = FALSE)
text(bp1, mat_gof + 7, labels = round(mat_gof, 1), cex = 0.78, col = col_dark, font = 2)
legend("topleft", legend = c("Observada", "Esperada (uniforme 1/3)"),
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

cat("Salida guardada en assets/salidas/ej4_salida_R.txt y gráficos actualizados.\n")
