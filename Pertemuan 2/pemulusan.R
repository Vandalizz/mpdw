# =========================================================
# Pemulusan Time Series - Suhu (T degC), data per jam
# Metode: SMA, DMA, SES, DES, Holt-Winters
# =========================================================

data <- read.csv("/mnt/user-data/outputs/jena_hourly_obs100-200.csv")
data$Date.Time <- as.POSIXct(data$Date.Time, format="%Y-%m-%d %H:%M:%S")
y <- data$T..degC.   # kolom T (degC), titik diganti otomatis oleh R jadi T..degC.
n <- length(y)
cat("Jumlah observasi:", n, "\n")

# --------------------------------------------
# 1. SMA (Simple Moving Average), window = 3
# --------------------------------------------
w <- 3
sma <- rep(NA, n)
for (i in (w+1):n) {
  sma[i] <- mean(y[(i-w):(i-1)])   # fitted = rata2 3 titik sebelumnya
}

# --------------------------------------------
# 2. DMA (Double Moving Average), window = 3
# --------------------------------------------
sma_raw <- rep(NA, n)
for (i in w:n) sma_raw[i] <- mean(y[(i-w+1):i])

dma_raw <- rep(NA, n)
for (i in (2*w-1):n) dma_raw[i] <- mean(sma_raw[(i-w+1):i])

a_t <- 2*sma_raw - dma_raw
b_t <- (2/(w-1)) * (sma_raw - dma_raw)
dma_fitted <- rep(NA, n)
dma_fitted[2:n] <- (a_t + b_t)[1:(n-1)]   # shift 1 (fitted utk t = forecast dari t-1)

# --------------------------------------------
# 3. SES (Simple Exponential Smoothing)
# --------------------------------------------
ses_model <- HoltWinters(y, beta = FALSE, gamma = FALSE)
ses_fitted <- c(NA, fitted(ses_model)[, "xhat"])   # HoltWinters fitted mulai dari titik ke-2
cat("SES alpha:", round(ses_model$alpha, 4), "\n")

# --------------------------------------------
# 4. DES (Double Exponential Smoothing / Holt Linear Trend)
# --------------------------------------------
des_model <- HoltWinters(y, gamma = FALSE)
des_fitted <- c(NA, NA, fitted(des_model)[, "xhat"])
cat("DES alpha, beta:", round(des_model$alpha, 4), round(des_model$beta, 4), "\n")

# --------------------------------------------
# 5. Holt-Winters (Triple Exponential Smoothing, musiman 24 jam)
# --------------------------------------------
y_ts <- ts(y, frequency = 24)
hw_model <- HoltWinters(y_ts)
hw_fitted_raw <- fitted(hw_model)[, "xhat"]
hw_fitted <- c(rep(NA, n - length(hw_fitted_raw)), hw_fitted_raw)
cat("HW alpha, beta, gamma:", round(hw_model$alpha, 4), round(hw_model$beta, 4), round(hw_model$gamma, 4), "\n")

# --------------------------------------------
# Fungsi metrik akurasi: SSE, MSE, RMSE, MAPE
# --------------------------------------------
hitung_metrik <- function(actual, fitted) {
  idx <- !is.na(fitted) & !is.na(actual)
  err <- actual[idx] - fitted[idx]
  sse  <- sum(err^2)
  mse  <- mean(err^2)
  rmse <- sqrt(mse)
  mape <- mean(abs(err / actual[idx])) * 100
  c(N = sum(idx), SSE = sse, MSE = mse, RMSE = rmse, MAPE = mape)
}

hasil <- rbind(
  SMA          = hitung_metrik(y, sma),
  DMA          = hitung_metrik(y, dma_fitted),
  SES          = hitung_metrik(y, ses_fitted),
  DES          = hitung_metrik(y, des_fitted),
  Holt_Winters = hitung_metrik(y, hw_fitted)
)

hasil <- round(hasil, 4)
hasil_df <- as.data.frame(hasil)
hasil_df <- hasil_df[order(hasil_df$RMSE), ]

cat("\n=== Perbandingan Metode Pemulusan ===\n")
print(hasil_df)

metode_terbaik <- rownames(hasil_df)[1]
cat("\nMetode terbaik berdasarkan RMSE terkecil:", metode_terbaik, "\n")

write.csv(hasil_df, "/home/claude/hasil_metrik_R.csv")

# --------------------------------------------
# Plot perbandingan
# --------------------------------------------
png("/home/claude/plot_pemulusan_R.png", width = 1000, height = 600)
plot(y, type = "l", col = "black", lwd = 2, ylab = "Suhu (°C)", xlab = "Observasi ke-",
     main = "Perbandingan Aktual vs Hasil Pemulusan")
lines(sma, col = "blue", lty = 2)
lines(dma_fitted, col = "green", lty = 2)
lines(ses_fitted, col = "orange", lty = 2)
lines(des_fitted, col = "purple", lty = 2)
lines(hw_fitted, col = "red", lwd = 2)
legend("topright", legend = c("Aktual", "SMA", "DMA", "SES", "DES", "Holt-Winters"),
       col = c("black", "blue", "green", "orange", "purple", "red"),
       lty = c(1,2,2,2,2,1), lwd = c(2,1,1,1,1,2))
dev.off()

cat("\nSelesai. Plot disimpan di plot_pemulusan_R.png\n")
