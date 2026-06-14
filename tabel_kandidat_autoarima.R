# =============================================================================
# TABEL PERBANDINGAN KANDIDAT MODEL AUTO.ARIMA
# Menghasilkan tabel seperti contoh: Model | AIC | BIC | RMSE | MAE | MAPE | AllSig
#
# Prasyarat: Jalankan terlebih dahulu skrip utama "analisis_wisman_deret_waktu.R"
#            sehingga objek berikut sudah tersedia di environment:
#              - wisman_in   (ts in-sample Jan 2013 – Des 2023)
#              - wisman_out  (ts out-sample Jan 2024 – Des 2025)
#              - lam         (lambda Box-Cox)
#              - eval_metrics() (fungsi hitung RMSE/MAE/MAPE)
#
# Bila ingin menjalankan file ini SECARA MANDIRI, hapus komentar pada blok
# "== JALANKAN MANDIRI ==" di bawah ini.
# =============================================================================


# == JALANKAN MANDIRI (hapus tanda # jika tidak menjalankan skrip utama) =====
# source("analisis_wisman_deret_waktu.R")   # muat semua objek dari skrip utama
# =============================================================================


# -----------------------------------------------------------------------------
# INSTALASI PACKAGE TAMBAHAN (gt untuk tabel HTML/PDF yang rapi)
# -----------------------------------------------------------------------------
for (pkg in c("gt", "forecast", "tseries", "dplyr")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
  library(pkg, character.only = TRUE)
}


# =============================================================================
# LANGKAH 1: Definisikan semua kandidat model yang akan dibandingkan
# =============================================================================
# Setiap entri berisi: label nama model, orde non-musiman, orde musiman.
# Anda bisa menambah atau mengurangi baris sesuai kebutuhan.

kandidat_model <- list(
  list(label = "SARIMA(1,1,1)(1,1,1)12", p=1, d=1, q=1, P=1, D=1, Q=1),
  list(label = "SARIMA(0,1,1)(1,1,1)12", p=0, d=1, q=1, P=1, D=1, Q=1),
  list(label = "SARIMA(1,1,0)(1,1,1)12", p=1, d=1, q=0, P=1, D=1, Q=1),
  list(label = "SARIMA(1,1,2)(1,1,1)12", p=1, d=1, q=2, P=1, D=1, Q=1),
  list(label = "SARIMA(0,1,1)(0,1,1)12", p=0, d=1, q=1, P=0, D=1, Q=1)
  # Tambahkan model lain di sini bila diperlukan, contoh:
  # list(label = "SARIMA(2,1,1)(1,1,1)12", p=2, d=1, q=1, P=1, D=1, Q=1),
)


# =============================================================================
# LANGKAH 2: Fungsi bantu
# =============================================================================

# 2a. Fungsi untuk menentukan apakah SEMUA koefisien signifikan (|t| > 1.96)
#     Mengembalikan TRUE jika semua signifikan, FALSE jika ada yang tidak
cek_all_sig <- function(model, alpha = 0.05) {
  koef <- coef(model)
  se   <- sqrt(diag(vcov(model)))
  
  # Hindari pembagian dengan nol (koefisien tanpa SE, misal fixed)
  valid <- se > 0
  t_val <- abs(koef[valid] / se[valid])
  
  # Nilai kritis dua sisi: z_{alpha/2} ≈ 1.96 untuk alpha = 0.05
  z_kritis <- qnorm(1 - alpha / 2)
  
  # TRUE hanya jika SEMUA koefisien memenuhi |t| > z_kritis
  semua_sig <- all(t_val > z_kritis)
  return(semua_sig)
}

# 2b. Fungsi untuk mendapatkan label nama model dari objek Arima secara dinamis
#     Berguna agar label model otomatis sesuai dengan yang dipilih auto.arima
label_dari_model <- function(model) {
  ar  <- model$arma   # [p, q, P, Q, S, d, D]
  sprintf("SARIMA(%d,%d,%d)(%d,%d,%d)%d",
          ar[1], ar[6], ar[2],
          ar[3], ar[7], ar[4],
          ar[5])
}

# 2c. Fungsi hitung metrik akurasi (RMSE, MAE, MAPE)
#     Didefinisikan ulang di sini agar file ini bisa berdiri sendiri
eval_metrics_lokal <- function(actual, forecast_val) {
  error <- actual - forecast_val
  rmse  <- sqrt(mean(error ^ 2))
  mae   <- mean(abs(error))
  mape  <- mean(abs(error / actual)) * 100
  return(c(RMSE = rmse, MAE = mae, MAPE = mape))
}


# =============================================================================
# LANGKAH 3: Fit semua kandidat model & kumpulkan metrik ke dalam data frame
# =============================================================================

n_out      <- length(wisman_out)
actual_out <- as.numeric(wisman_out)

# Inisialisasi list untuk menampung hasil setiap model
hasil_list <- vector("list", length(kandidat_model))

cat("Memfit", length(kandidat_model), "kandidat model...\n\n")

for (i in seq_along(kandidat_model)) {
  km <- kandidat_model[[i]]
  
  cat(sprintf("[%d/%d] Memfit %s ...\n", i, length(kandidat_model), km$label))
  
  # Fit model pada data in-sample dengan transformasi Box-Cox
  model_fit <- tryCatch(
    Arima(
      wisman_in,
      order            = c(km$p, km$d, km$q),
      seasonal         = list(order = c(km$P, km$D, km$Q), period = 12),
      lambda           = lam,
      include.constant = FALSE
    ),
    error = function(e) {
      cat("  GAGAL:", conditionMessage(e), "\n")
      return(NULL)
    }
  )
  
  # Lewati model yang gagal diestimasi
  if (is.null(model_fit)) {
    hasil_list[[i]] <- data.frame(
      Model  = km$label,
      AIC    = NA, BIC = NA,
      RMSE   = NA, MAE = NA, MAPE = NA,
      AllSig = NA
    )
    next
  }
  
  # Forecast pada periode out-sample
  fc_out  <- forecast(model_fit, h = n_out, lambda = lam)
  met     <- eval_metrics_lokal(actual_out, as.numeric(fc_out$mean))
  all_sig <- cek_all_sig(model_fit)
  
  hasil_list[[i]] <- data.frame(
    Model  = km$label,
    AIC    = round(model_fit$aic, 2),
    BIC    = round(model_fit$bic, 2),
    RMSE   = round(met["RMSE"],   3),
    MAE    = round(met["MAE"],    3),
    MAPE   = round(met["MAPE"],   2),
    AllSig = all_sig
  )
}

# Gabungkan semua hasil ke satu data frame
tabel_kandidat <- do.call(rbind, hasil_list)
rownames(tabel_kandidat) <- NULL

cat("\n")


# =============================================================================
# LANGKAH 4: Tandai baris Model Terbaik (RMSE terkecil)
# =============================================================================

# Temukan indeks model dengan RMSE terkecil (abaikan NA)
idx_terbaik <- which.min(tabel_kandidat$RMSE)

cat("=== TABEL KANDIDAT MODEL AUTO.ARIMA ===\n\n")
print(tabel_kandidat)

cat("\n>>> Model Terbaik (RMSE terkecil):", tabel_kandidat$Model[idx_terbaik], "\n\n")


# =============================================================================
# LANGKAH 5: Tampilkan dengan gt (tabel HTML rapi, mirip gambar referensi)
# =============================================================================
# package 'gt' menghasilkan tabel berformat HTML/LaTeX yang bisa di-export.

tabel_gt <- gt(tabel_kandidat) |>

  # --- Judul tabel ---
  tab_header(
    title    = md("**Perbandingan Kandidat Model SARIMA**"),
    subtitle = md("Evaluasi Out-sample: Januari 2024 – Desember 2025")
  ) |>

  # --- Label kolom (header) ---
  cols_label(
    Model  = md("**Model**"),
    AIC    = md("**AIC**"),
    BIC    = md("**BIC**"),
    RMSE   = md("**RMSE**"),
    MAE    = md("**MAE**"),
    MAPE   = md("**MAPE**"),
    AllSig = md("**AllSig**")
  ) |>

  # --- Format angka: AIC & BIC pakai 2 desimal dengan koma sebagai pemisah ribuan ---
  fmt_number(
    columns  = c(AIC, BIC),
    decimals = 2,
    dec_mark = ",",    # koma sebagai desimal (konvensi Indonesia)
    sep_mark = "."     # titik sebagai pemisah ribuan
  ) |>

  # --- Format angka: RMSE, MAE pakai 3 desimal ---
  fmt_number(
    columns  = c(RMSE, MAE),
    decimals = 3,
    dec_mark = ",",
    sep_mark = "."
  ) |>

  # --- Format angka: MAPE pakai 2 desimal ---
  fmt_number(
    columns  = MAPE,
    decimals = 2,
    dec_mark = ",",
    sep_mark = "."
  ) |>

  # --- Tampilkan TRUE/FALSE sebagai teks (AllSig) ---
  fmt(
    columns = AllSig,
    fns     = function(x) ifelse(is.na(x), "—",
                                  ifelse(x, "TRUE", "FALSE"))
  ) |>

  # --- Sorot baris model terbaik dengan BOLD dan background kuning ---
  tab_style(
    style = list(
      cell_text(weight = "bold"),
      cell_fill(color = "#FFFACD")   # warna kuning muda
    ),
    locations = cells_body(rows = idx_terbaik)
  ) |>

  # --- Warna AllSig: TRUE = hijau, FALSE = merah muda ---
  tab_style(
    style     = cell_fill(color = "#D4EDDA"),   # hijau muda
    locations = cells_body(
      columns = AllSig,
      rows    = tabel_kandidat$AllSig == TRUE & !is.na(tabel_kandidat$AllSig)
    )
  ) |>
  tab_style(
    style     = cell_fill(color = "#F8D7DA"),   # merah muda
    locations = cells_body(
      columns = AllSig,
      rows    = tabel_kandidat$AllSig == FALSE & !is.na(tabel_kandidat$AllSig)
    )
  ) |>

  # --- Garis pemisah antar kolom ---
  tab_style(
    style     = cell_borders(sides = "all", color = "#CCCCCC", weight = px(1)),
    locations = cells_body()
  ) |>
  tab_style(
    style     = cell_borders(sides = "all", color = "#999999", weight = px(1.5)),
    locations = cells_column_labels()
  ) |>

  # --- Rata tengah untuk kolom angka & AllSig ---
  cols_align(align = "center", columns = c(AIC, BIC, RMSE, MAE, MAPE, AllSig)) |>
  cols_align(align = "left",   columns = Model) |>

  # --- Lebar kolom agar proporsional ---
  cols_width(
    Model  ~ px(230),
    AIC    ~ px(90),
    BIC    ~ px(90),
    RMSE   ~ px(90),
    MAE    ~ px(90),
    MAPE   ~ px(75),
    AllSig ~ px(75)
  ) |>

  # --- Catatan kaki ---
  tab_footnote(
    footnote  = "AllSig = TRUE jika semua koefisien signifikan pada α = 5% (|t| > 1,96)",
    locations = cells_column_labels(columns = AllSig)
  ) |>
  tab_footnote(
    footnote  = md("**Baris kuning** = model terbaik (RMSE terkecil)"),
    locations = cells_column_labels(columns = RMSE)
  ) |>

  # --- Tema tabel: warna header abu-abu gelap, mirip gambar referensi ---
  tab_options(
    heading.background.color          = "#FFFFFF",
    column_labels.background.color    = "#F2F2F2",
    column_labels.font.weight         = "bold",
    table.border.top.color            = "#333333",
    table.border.top.width            = px(2),
    table.border.bottom.color         = "#333333",
    table.border.bottom.width         = px(2),
    column_labels.border.top.color    = "#333333",
    column_labels.border.bottom.color = "#333333",
    column_labels.border.bottom.width = px(1.5),
    row.striping.include_table_body   = TRUE,
    row.striping.background_color     = "#FAFAFA",
    table.font.size                   = px(13),
    data_row.padding                  = px(7)
  )

# Cetak tabel di RStudio Viewer / browser
print(tabel_gt)

# --- Opsional: Simpan sebagai file HTML (buka di browser untuk melihat) ---
# gt::gtsave(tabel_gt, filename = "tabel_kandidat_autoarima.html")

# --- Opsional: Simpan sebagai file PNG (butuh package webshot2) ---
# if (requireNamespace("webshot2", quietly = TRUE)) {
#   gt::gtsave(tabel_gt, filename = "tabel_kandidat_autoarima.png")
# }


# =============================================================================
# LANGKAH 6: Versi knitr::kable() – alternatif jika gt tidak tersedia
# =============================================================================
# Tampilkan kolom AllSig sebagai karakter "TRUE"/"FALSE"

tabel_kable <- tabel_kandidat
tabel_kable$AllSig <- ifelse(is.na(tabel_kable$AllSig), "—",
                              ifelse(tabel_kable$AllSig, "TRUE", "FALSE"))

cat("=== Versi kable (fallback tanpa package gt) ===\n\n")
print(knitr::kable(
  tabel_kable,
  align     = c("l", "r", "r", "r", "r", "r", "c"),
  col.names = c("Model", "AIC", "BIC", "RMSE", "MAE", "MAPE", "AllSig"),
  caption   = "Perbandingan Kandidat Model SARIMA (Out-sample Jan 2024 – Des 2025)"
))


# =============================================================================
# LANGKAH 7: Integrasi dengan skrip utama – tambahkan auto.arima ke tabel
# =============================================================================
# Blok ini menambahkan Model 1 (auto.arima) ke tabel kandidat yang sudah ada
# di skrip utama. Jalankan setelah skrip utama selesai.

if (exists("model1_auto") && exists("tabel_perbandingan")) {
  
  cat("\n=== Menambahkan kolom AllSig ke tabel_perbandingan utama ===\n\n")
  
  # Daftar model yang sudah ada di skrip utama
  model_list_utama <- list(
    model1_auto,
    model2_airline,
    model3,
    model4,
    model5
  )
  
  # Hitung AllSig untuk setiap model utama
  allsig_utama <- sapply(model_list_utama, cek_all_sig)
  
  # Tambahkan kolom AllSig ke tabel perbandingan utama
  tabel_perbandingan$AllSig <- allsig_utama
  
  cat("Tabel perbandingan utama dengan kolom AllSig:\n")
  tabel_tampil <- tabel_perbandingan
  tabel_tampil$AllSig <- ifelse(tabel_tampil$AllSig, "TRUE", "FALSE")
  
  print(knitr::kable(
    tabel_tampil,
    align     = c("l", "r", "r", "r", "r", "r", "c"),
    col.names = c("Model", "AIC", "BIC", "RMSE", "MAE", "MAPE (%)", "AllSig"),
    caption   = "Tabel Utama + AllSig – Semua Model (Out-sample Jan 2024 – Des 2025)"
  ))
  
  # Buat versi gt untuk tabel utama + AllSig
  idx_terbaik_utama <- which.min(tabel_perbandingan$RMSE)
  
  tabel_gt_utama <- gt(tabel_tampil) |>
    tab_header(
      title    = md("**Perbandingan Semua Model SARIMA**"),
      subtitle = md("In-sample: 2013–2023 | Out-sample: Januari 2024 – Desember 2025")
    ) |>
    cols_label(
      Model  = md("**Model**"),
      AIC    = md("**AIC**"),
      BIC    = md("**BIC**"),
      RMSE   = md("**RMSE**"),
      MAE    = md("**MAE**"),
      MAPE   = md("**MAPE (%)**"),
      AllSig = md("**AllSig**")
    ) |>
    fmt_number(columns = c(AIC, BIC), decimals = 2,
               dec_mark = ",", sep_mark = ".") |>
    fmt_number(columns = c(RMSE, MAE), decimals = 3,
               dec_mark = ",", sep_mark = ".") |>
    fmt_number(columns = MAPE, decimals = 2,
               dec_mark = ",", sep_mark = ".") |>
    tab_style(
      style = list(
        cell_text(weight = "bold"),
        cell_fill(color = "#FFFACD")
      ),
      locations = cells_body(rows = idx_terbaik_utama)
    ) |>
    tab_style(
      style     = cell_fill(color = "#D4EDDA"),
      locations = cells_body(
        columns = AllSig,
        rows    = tabel_tampil$AllSig == "TRUE"
      )
    ) |>
    tab_style(
      style     = cell_fill(color = "#F8D7DA"),
      locations = cells_body(
        columns = AllSig,
        rows    = tabel_tampil$AllSig == "FALSE"
      )
    ) |>
    tab_style(
      style     = cell_borders(sides = "all", color = "#CCCCCC", weight = px(1)),
      locations = cells_body()
    ) |>
    tab_style(
      style     = cell_borders(sides = "all", color = "#999999", weight = px(1.5)),
      locations = cells_column_labels()
    ) |>
    cols_align(align = "center", columns = c(AIC, BIC, RMSE, MAE, MAPE, AllSig)) |>
    cols_align(align = "left",   columns = Model) |>
    cols_width(
      Model  ~ px(260),
      AIC    ~ px(90),
      BIC    ~ px(90),
      RMSE   ~ px(90),
      MAE    ~ px(90),
      MAPE   ~ px(80),
      AllSig ~ px(75)
    ) |>
    tab_footnote(
      footnote  = "AllSig = TRUE jika semua koefisien signifikan pada α = 5% (|t| > 1,96)",
      locations = cells_column_labels(columns = AllSig)
    ) |>
    tab_footnote(
      footnote  = md("**Baris kuning** = model terbaik (RMSE terkecil)"),
      locations = cells_column_labels(columns = RMSE)
    ) |>
    tab_options(
      column_labels.background.color    = "#F2F2F2",
      column_labels.font.weight         = "bold",
      table.border.top.color            = "#333333",
      table.border.top.width            = px(2),
      table.border.bottom.color         = "#333333",
      table.border.bottom.width         = px(2),
      column_labels.border.bottom.color = "#333333",
      column_labels.border.bottom.width = px(1.5),
      row.striping.include_table_body   = TRUE,
      row.striping.background_color     = "#FAFAFA",
      table.font.size                   = px(13),
      data_row.padding                  = px(7)
    )
  
  print(tabel_gt_utama)
  
  # Simpan ke HTML (opsional)
  # gt::gtsave(tabel_gt_utama, "tabel_semua_model.html")
  
} else {
  cat("\nINFO: Objek 'model1_auto' atau 'tabel_perbandingan' tidak ditemukan.\n")
  cat("      Jalankan skrip utama terlebih dahulu, atau hapus komentar pada:\n")
  cat("      source('analisis_wisman_deret_waktu.R')\n\n")
}

# =============================================================================
# AKHIR SKRIP
# =============================================================================
