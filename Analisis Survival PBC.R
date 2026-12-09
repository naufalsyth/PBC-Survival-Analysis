# Efektivitas D-penicillamine dan Faktor Prognostik Kematian 
# pada Pasien Primary Biliary Cholangitis: Analisis Survival dengan Kaplan-Meier dan Regresi Cox

# 0. PERSIAPAN --------------------------------------------------------
library(survival)
library(survminer)
library(dplyr)
library(tidyr)
library(ggplot2)
library(gtsummary)
library(mice)
library(cmprsk)

set.seed(2026)
dir.create("output", showWarnings = FALSE)
dir.create("data",   showWarnings = FALSE)

simpan_png <- function(file, expr, w = 8, h = 7) {
  png(file, width = w, height = h, units = "in", res = 300)
  on.exit(dev.off())
  print(expr)
}
simpan_csv <- function(x, file) write.csv(x, file, row.names = FALSE)

# 1. DATA ---------------------------------------------------------------
data(pbc, package = "survival")
simpan_csv(pbc, "data/pbc.csv")   

# 2. PRA-PEMROSESAN -----------------------------------------------------
# Event: kematian (status = 2). Transplantasi (1) dan sensor (0) = sensor.
pbc_all <- pbc %>%
  mutate(
    event     = ifelse(status == 2, 1, 0),
    time_year = time / 365.25,
    trt_f     = factor(trt, levels = c(2, 1),
                       labels = c("Plasebo", "D-penicillamine")),
    sex_f     = factor(sex, levels = c("m", "f"),
                       labels = c("Laki-laki", "Perempuan")),
    edema_f   = factor(edema, levels = c(0, 0.5, 1),
                       labels = c("Tanpa edema", "Edema terkendali",
                                  "Edema refrakter")),
    stage_f   = factor(stage, levels = 1:4, labels = paste("Stadium", 1:4)),
    stage_g   = factor(case_when(stage <= 2 ~ "Stadium 1-2",
                                 stage == 3 ~ "Stadium 3",
                                 stage == 4 ~ "Stadium 4"),
                       levels = c("Stadium 1-2", "Stadium 3", "Stadium 4")),
    ascites_f = factor(ascites, levels = 0:1, labels = c("Tidak", "Ya")),
    hepato_f  = factor(hepato,  levels = 0:1, labels = c("Tidak", "Ya")),
    spiders_f = factor(spiders, levels = 0:1, labels = c("Tidak", "Ya")),
    age_year    = age,
    log_bili    = log(bili),
    log_albumin = log(albumin),
    log_protime = log(protime),
    log_copper  = log(copper),
    log_ast     = log(ast)
  )

pbc_rct <- pbc_all %>% dplyr::filter(!is.na(trt_f))   # 312 pasien RCT
cat("Total:", nrow(pbc_all), "| RCT:", nrow(pbc_rct), "\n")

# 3. DATA HILANG --------------------------------------------------------
vis_vars <- c("age", "sex", "edema", "bili", "albumin", "protime", "copper",
              "ast", "chol", "alk.phos", "trig", "platelet", "stage",
              "ascites", "hepato", "spiders")
missing_table <- pbc_rct %>%
  dplyr::select(all_of(vis_vars)) %>%
  summarise(across(everything(), ~sum(is.na(.)))) %>%
  pivot_longer(everything(), names_to = "variabel", values_to = "n_missing") %>%
  mutate(persen = round(100 * n_missing / nrow(pbc_rct), 2)) %>%
  arrange(desc(n_missing)) %>%
  dplyr::filter(n_missing > 0)
print(missing_table)
simpan_csv(missing_table, "output/tabel_data_hilang.csv")

# 4. STATISTIK DESKRIPTIF -----------------------------------------------
tabel1 <- pbc_rct %>%
  dplyr::select(trt_f, age_year, sex_f, edema_f, stage_f, ascites_f, hepato_f,
                spiders_f, bili, albumin, protime, copper, ast, chol,
                alk.phos, platelet, time_year, event) %>%
  mutate(event = factor(event, levels = 0:1,
                        labels = c("Hidup/sensor/transplantasi", "Meninggal"))) %>%
  tbl_summary(
    by = trt_f,
    statistic = list(all_continuous() ~ "{median} ({p25}, {p75})",
                     all_categorical() ~ "{n} ({p}%)"),
    digits = all_continuous() ~ 1,
    missing_text = "Data hilang",
    label = list(age_year ~ "Usia (tahun)", sex_f ~ "Jenis kelamin",
                 edema_f ~ "Edema", stage_f ~ "Stadium histologis",
                 ascites_f ~ "Asites", hepato_f ~ "Hepatomegali",
                 spiders_f ~ "Spider angioma", bili ~ "Bilirubin (mg/dL)",
                 albumin ~ "Albumin (g/dL)", protime ~ "Protrombin time (detik)",
                 copper ~ "Tembaga urin (ug/hari)", ast ~ "AST (U/mL)",
                 chol ~ "Kolesterol (mg/dL)", alk.phos ~ "Alk. fosfatase (U/L)",
                 platelet ~ "Trombosit (x1000/mL)",
                 time_year ~ "Waktu pengamatan (tahun)", event ~ "Status akhir")
  ) %>%
  add_overall() %>%
  bold_labels()
tabel1
simpan_csv(as_tibble(tabel1), "output/tabel1_deskriptif.csv")

# Median follow-up (reverse Kaplan-Meier)
fu <- survfit(Surv(time_year, 1 - event) ~ 1, data = pbc_rct)
print(summary(fu)$table[c("median", "0.95LCL", "0.95UCL")])

# Insidens kematian per 100 orang-tahun (CI Poisson)
insidens <- pbc_rct %>%
  group_by(trt_f) %>%
  summarise(kematian = sum(event), orang_tahun = sum(time_year), .groups = "drop") %>%
  rowwise() %>%
  mutate(insidens_100py = 100 * kematian / orang_tahun,
         lcl = 100 * poisson.test(kematian, orang_tahun)$conf.int[1],
         ucl = 100 * poisson.test(kematian, orang_tahun)$conf.int[2]) %>%
  ungroup()
print(insidens)
simpan_csv(insidens, "output/tabel_insidens.csv")

# 5. KAPLAN-MEIER DAN LOG-RANK -------------------------------------------
km_trt <- survfit(Surv(time_year, event) ~ trt_f, data = pbc_rct)
print(km_trt)
print(summary(km_trt, times = c(1, 2, 5, 7, 10)))

lr <- survdiff(Surv(time_year, event) ~ trt_f, data = pbc_rct)
print(lr)
cat("P-value log-rank:",
    round(pchisq(lr$chisq, df = 1, lower.tail = FALSE), 4), "\n")

p_km_trt <- ggsurvplot(km_trt, data = pbc_rct, pval = TRUE, conf.int = TRUE,
                       risk.table = TRUE, risk.table.height = 0.25,
                       xlab = "Waktu (tahun)", ylab = "Probabilitas survival",
                       legend.title = "Terapi", legend.labs = levels(pbc_rct$trt_f),
                       palette = c("#E69F00", "#0072B2"),
                       ggtheme = theme_bw(base_size = 12), break.time.by = 2)
p_km_trt
simpan_png("output/gambar1_km_terapi.png", p_km_trt)

km_stage <- survfit(Surv(time_year, event) ~ stage_f, data = pbc_rct)
print(survdiff(Surv(time_year, event) ~ stage_f, data = pbc_rct))
p_km_stage <- ggsurvplot(km_stage, data = pbc_rct, pval = TRUE,
                         risk.table = TRUE, risk.table.height = 0.25,
                         xlab = "Waktu (tahun)", ylab = "Probabilitas survival",
                         legend.title = "Stadium", legend.labs = levels(pbc_rct$stage_f),
                         ggtheme = theme_bw(base_size = 12), break.time.by = 2)
simpan_png("output/gambar2_km_stadium.png", p_km_stage)

# 6. DATA MODEL ---------------------------------------------------------
vars_model <- c("time_year", "event", "trt_f", "age_year", "sex_f", "edema_f",
                "log_bili", "log_albumin", "log_protime", "log_copper",
                "log_ast", "stage_f", "stage_g")
dat_model <- pbc_rct %>% dplyr::select(all_of(vars_model))
print(colSums(is.na(dat_model)))

# Analisis utama: complete-case (2 pasien hilang pada tembaga urin)
dat_cc <- na.omit(dat_model)
cat("N complete-case:", nrow(dat_cc), "| kejadian:", sum(dat_cc$event), "\n")

lab_cox <- list(trt_f ~ "Terapi", age_year ~ "Usia (per tahun)",
                sex_f ~ "Jenis kelamin", edema_f ~ "Edema",
                log_bili ~ "log Bilirubin", log_albumin ~ "log Albumin",
                log_protime ~ "log Protrombin time", log_copper ~ "log Tembaga urin",
                log_ast ~ "log AST", stage_f ~ "Stadium histologis")

# 7. REGRESI COX --------------------------------------------------------
# 7a. Efek terapi kasar (ITT, n = 312)
cox_crude <- coxph(Surv(time_year, event) ~ trt_f, data = pbc_rct)
print(summary(cox_crude))

# 7b. Model multivariabel utama (complete-case)
f_utama <- Surv(time_year, event) ~ trt_f + age_year + sex_f + edema_f +
  log_bili + log_albumin + log_protime + log_copper + log_ast + stage_f
cox_cc <- coxph(f_utama, data = dat_cc)
print(summary(cox_cc))

# 7c. Tabel gabungan crude (univariabel) vs adjusted (sampel sama, n = 310)
tbl_crude <- tbl_uvregression(
  data = dat_cc, method = coxph, y = Surv(time_year, event),
  include = c(trt_f, age_year, sex_f, edema_f, log_bili, log_albumin,
              log_protime, log_copper, log_ast, stage_f),
  exponentiate = TRUE, label = lab_cox
)
tbl_adjusted <- tbl_regression(cox_cc, exponentiate = TRUE, label = lab_cox)
tbl_gabung <- tbl_merge(list(tbl_crude, tbl_adjusted),
                        tab_spanner = c("**Crude**", "**Adjusted (Complete-Case)**"))
tbl_gabung
simpan_csv(as_tibble(tbl_gabung), "output/tabel2_cox_crude_adjusted.csv")

# 7d. HR dengan skala yang mudah diinterpretasi
b <- coef(cox_cc); ci <- confint(cox_cc)
hr_fun <- function(v, k, label) {
  data.frame(Variabel = label,
             HR = exp(b[v] * log(k)),
             CI_low = exp(ci[v, 1] * log(k)),
             CI_high = exp(ci[v, 2] * log(k)),
             row.names = NULL)
}
hr_tafsir <- bind_rows(
  hr_fun("log_bili", 2, "Bilirubin, per penggandaan"),
  hr_fun("log_copper", 2, "Tembaga urin, per penggandaan"),
  hr_fun("log_ast", 2, "AST, per penggandaan"),
  hr_fun("log_albumin", 1.1, "Albumin, per kenaikan 10%"),
  hr_fun("log_protime", 1.1, "Protrombin time, per kenaikan 10%")
) %>% mutate(across(where(is.numeric), ~round(., 2)))
print(hr_tafsir)
simpan_csv(hr_tafsir, "output/tabel_hr_tafsir.csv")

# 8. ASUMSI PROPORTIONAL HAZARDS -----------------------------------------
ph <- cox.zph(cox_cc)
print(ph)
ggcoxzph(ph)
simpan_csv(data.frame(variabel = rownames(ph$table), ph$table),
           "output/tabel_zph.csv")
simpan_png("output/gambar3_schoenfeld.png",
           ggcoxzph(ph, font.main = 9, font.x = 9, font.y = 9, font.tickslab = 8),
           w = 11, h = 9)

# 9. ANALISIS SENSITIVITAS ------------------------------------------------
# 9a. Imputasi ganda (hanya log_copper)
dat_model$na_haz <- nelsonaalen(dat_model, time_year, event)
inisiasi <- mice(dat_model, maxit = 0, printFlag = FALSE)
meth <- inisiasi$method; meth[] <- ""; meth["log_copper"] <- "pmm"
pred <- inisiasi$predictorMatrix; pred[, ] <- 0
pred["log_copper", c("time_year", "event", "trt_f", "age_year", "sex_f",
                     "edema_f", "log_bili", "log_albumin", "log_protime",
                     "log_ast", "stage_f", "na_haz")] <- 1
imp <- mice(dat_model, m = 20, maxit = 10, method = meth,
            predictorMatrix = pred, seed = 2026, printFlag = FALSE)
fit_mi <- with(imp, coxph(Surv(time_year, event) ~ trt_f + age_year + sex_f +
                            edema_f + log_bili + log_albumin + log_protime +
                            log_copper + log_ast + stage_f))
hasil_mi <- summary(pool(fit_mi), conf.int = TRUE, exponentiate = TRUE)
print(hasil_mi)

# 9b. Stadium digabung (1-2, 3, 4)
cox_stage_g <- coxph(Surv(time_year, event) ~ trt_f + age_year + sex_f +
                       edema_f + log_bili + log_albumin + log_protime +
                       log_copper + log_ast + stage_g, data = dat_cc)

# 9c. Koefisien protrombin time bergantung waktu
cox_tt <- coxph(Surv(time_year, event) ~ trt_f + age_year + sex_f + edema_f +
                  log_bili + log_albumin + log_protime + tt(log_protime) +
                  log_copper + log_ast + stage_f,
                data = dat_cc,
                tt = function(x, t, ...) x * log(t))
print(summary(cox_tt))

# 9d. Event gabungan: kematian atau transplantasi (efek terapi kasar)
pbc_rct$event_comp <- ifelse(pbc_rct$status >= 1, 1, 0)
cox_comp <- coxph(Surv(time_year, event_comp) ~ trt_f, data = pbc_rct)

# 9e. Risiko bersaing: transplantasi (1) vs kematian (2), uji Gray
cif <- cuminc(ftime = pbc_rct$time_year, fstatus = pbc_rct$status,
              group = pbc_rct$trt_f, cencode = 0)
print(cif$Tests)   # baris "1" = transplantasi, "2" = kematian

png("output/gambar4_cif_kematian.png", width = 8, height = 6, units = "in", res = 300)
plot(cif[["Plasebo 2"]]$time, cif[["Plasebo 2"]]$est, type = "s", lwd = 2,
     col = "#E69F00", ylim = c(0, 0.8),
     xlab = "Waktu (tahun)", ylab = "Cumulative incidence kematian",
     main = "CIF kematian (transplantasi sebagai risiko bersaing)")
lines(cif[["D-penicillamine 2"]]$time, cif[["D-penicillamine 2"]]$est,
      type = "s", lwd = 2, col = "#0072B2")
legend("topleft", legend = c("Plasebo", "D-penicillamine"),
       col = c("#E69F00", "#0072B2"), lwd = 2, bty = "n")
dev.off()

# 9f. Uji interaksi terapi x bilirubin (heterogenitas efek terapi)
cox_int_bili <- coxph(Surv(time_year, event) ~ trt_f * log_bili + age_year +
                        sex_f + edema_f + log_albumin + log_protime +
                        log_copper + log_ast + stage_f, data = dat_cc)
print(anova(cox_cc, cox_int_bili, test = "LRT"))

# 9g. Tabel ringkasan sensitivitas: HR terapi (D-penicillamine vs plasebo)
hr_row <- function(label, fit, n, term = "trt_fD-penicillamine") {
  cc <- summary(fit)$conf.int[term, c(1, 3, 4)]
  data.frame(Analisis = label, n = n, HR = cc[1], CI_low = cc[2], CI_high = cc[3],
             row.names = NULL)
}
mi_trt <- hasil_mi[hasil_mi$term == "trt_fD-penicillamine", ]
tabel_sens <- bind_rows(
  hr_row("Crude (ITT)", cox_crude, nrow(pbc_rct)),
  hr_row("Adjusted, complete-case (utama)", cox_cc, nrow(dat_cc)),
  data.frame(Analisis = "Adjusted, imputasi ganda", n = nrow(dat_model),
             HR = mi_trt$estimate, CI_low = mi_trt$conf.low,
             CI_high = mi_trt$conf.high),
  hr_row("Adjusted, stadium digabung", cox_stage_g, nrow(dat_cc)),
  hr_row("Adjusted, protrombin time tergantung waktu", cox_tt, nrow(dat_cc)),
  hr_row("Crude, event gabungan (kematian/transplantasi)", cox_comp, nrow(pbc_rct))
) %>% mutate(across(where(is.numeric), ~round(., 3)))
print(tabel_sens)
simpan_csv(tabel_sens, "output/tabel3_sensitivitas.csv")

cat("Uji Gray, kematian: p =", round(cif$Tests["2", "pv"], 3),
    "| transplantasi: p =", round(cif$Tests["1", "pv"], 3), "\n")

# 10. DIAGNOSTIK RINGKAS ------------------------------------------------
# Justifikasi transformasi log bilirubin 
dat_cc$bili_raw <- exp(dat_cc$log_bili)
print(AIC(coxph(Surv(time_year, event) ~ bili_raw, data = dat_cc),
          coxph(Surv(time_year, event) ~ log_bili, data = dat_cc)))

# Kolinearitas
vif_fit <- lm(time_year ~ trt_f + age_year + sex_f + edema_f + log_bili +
                log_albumin + log_protime + log_copper + log_ast + stage_f,
              data = dat_cc)
vif_hasil <- car::vif(vif_fit)
print(vif_hasil)
cat("GVIF^(1/(2Df)) maksimum:", round(max(vif_hasil[, 3]), 2), "\n")

# C-index (apparent, tanpa koreksi optimisme)
cidx <- summary(cox_cc)$concordance
cat("C-index:", round(cidx[1], 3), "| SE:", round(cidx[2], 3), "\n")

# 11. INFORMASI SESI (reprodusibilitas) ---------------------------------
writeLines(capture.output(sessionInfo()), "output/sessionInfo.txt")
sessionInfo()