# STA 137 Final Project: complete reproducible analysis for Questions 1-10.
# Run this file from the Final Submission folder. It uses only base R.

find_project_file <- function(name) {
  candidates <- c(
    file.path(getwd(), name),
    file.path(getwd(), "..", "Instruction", name),
    file.path(getwd(), "Instruction", name),
    file.path(getwd(), "..", "..", "Instruction", name)
  )
  found <- candidates[file.exists(candidates)]
  if (!length(found)) stop("Could not find ", name, ". Run from the Final Submission folder.")
  normalizePath(found[[1]], winslash = "/", mustWork = TRUE)
}

dir.create("figures", showWarnings = FALSE)
dir.create("tables", showWarnings = FALSE)

# Q1: load and prepare the supplied monthly state-series data.
alldata <- read.csv(find_project_file("STAT137_Gun_Sales_2000_2015.csv"))
cat("Data dimensions:", nrow(alldata), "rows x", ncol(alldata), "columns\n")
cat("Missing values:", sum(is.na(alldata)), "\n")

national <- subset(alldata, state == "Totals")
national <- national[order(national$year, national$month.num), ]
national$y <- with(national, 1.1 * (handgun + longgun) + 2 * multiple_corrected)
national$date <- as.Date(sprintf("%04d-%02d-01", national$year, national$month.num))
national$t <- seq_len(nrow(national))
national$month <- factor(national$month.num, levels = 1:12)
train <- subset(national, year < 2015)
test <- subset(national, year == 2015)

# Q2: complete national time-series plot and unusual high months.
png("figures/Q2_national_sales.png", width = 1400, height = 620, res = 140, type = "cairo")
plot(national$date, national$y / 1e6, type = "l", lwd = 1.7, col = "#263746",
     main = "Estimated U.S. firearm sales, 2000-2015",
     xlab = "Year", ylab = "Estimated firearms sold (millions)")
dev.off()
top_months <- head(national[order(-national$y), c("date", "y")], 5)
write.csv(top_months, "tables/Q2_high_months.csv", row.names = FALSE)

# Q3: calendar-month means, using the 2000-2014 training period only.
monthly_means <- data.frame(
  month = month.name,
  mean_estimated_sales = as.numeric(tapply(train$y, train$month, mean))
)
write.csv(monthly_means, "tables/Q3_monthly_means.csv", row.names = FALSE)
png("figures/Q3_monthly_means.png", width = 1400, height = 600, res = 140, type = "cairo")
barplot(monthly_means$mean_estimated_sales / 1e6, names.arg = month.abb,
        col = "#577A8A", border = NA,
        main = "Mean estimated sales by calendar month, 2000-2014",
        xlab = "Calendar month", ylab = "Mean estimated firearms sold (millions)")
dev.off()

# Q4: linear time trend and fixed calendar-month effects.
trend_fit <- lm(y ~ t + month, data = train,
                contrasts = list(month = "contr.treatment"))
r_train <- residuals(trend_fit)
png("figures/Q4_training_residuals.png", width = 1400, height = 620, res = 140, type = "cairo")
plot(train$date, r_train / 1e6, type = "l", lwd = 1.4, col = "#263746",
     main = "Residuals after trend and month effects, 2000-2014",
     xlab = "Year", ylab = "Residual (millions of firearms)")
abline(h = 0, col = "gray45", lty = 2)
dev.off()

# Q5: residual ACF and PACF.
png("figures/Q5_residual_acf_pacf.png", width = 1400, height = 650, res = 140, type = "cairo")
par(mfrow = c(1, 2))
acf(r_train, lag.max = 24, main = "ACF of regression residuals")
pacf(r_train, lag.max = 24, main = "PACF of regression residuals")
dev.off()

# Q6-Q7: three low-order candidates, all fit to the same training residuals.
models <- list(
  AR2 = arima(r_train, order = c(2, 0, 0)),
  MA1 = arima(r_train, order = c(0, 0, 1)),
  ARMA11 = arima(r_train, order = c(1, 0, 1))
)
orders <- list(AR2 = c(2, 0), MA1 = c(0, 1), ARMA11 = c(1, 1))
model_table <- do.call(rbind, lapply(names(models), function(nm) {
  model <- models[[nm]]
  order <- orders[[nm]]
  lb <- Box.test(residuals(model), lag = 24, type = "Ljung-Box", fitdf = sum(order))
  data.frame(
    model = nm,
    coefficients = paste(names(model$coef), sprintf("%.6f", model$coef),
                         sep = "=", collapse = "; "),
    innovation_variance = model$sigma2,
    AIC = model$aic,
    Ljung_Box_Q24 = unname(lb$statistic),
    df = unname(lb$parameter),
    p_value = lb$p.value,
    row.names = NULL
  )
}))
write.csv(model_table, "tables/Q6_Q7_model_comparison.csv", row.names = FALSE)

selected_model <- models$ARMA11
arma_residuals <- residuals(selected_model)
png("figures/Q7_ARMA11_diagnostics.png", width = 1400, height = 650, res = 140, type = "cairo")
par(mfrow = c(1, 2))
plot(train$date, arma_residuals / 1e6, type = "l", lwd = 1.2, col = "#263746",
     main = "ARMA(1,1) residuals", xlab = "Year", ylab = "Residual (millions)")
abline(h = 0, col = "gray45", lty = 2)
acf(arma_residuals, lag.max = 24, main = "ACF after ARMA(1,1)")
dev.off()

# Q8: 2015 forecasts use only the 2000-2014 regression and ARMA fits.
trend_forecast <- as.numeric(predict(trend_fit, newdata = test))
residual_forecast <- as.numeric(predict(selected_model, n.ahead = nrow(test))$pred)
model_forecast <- trend_forecast + residual_forecast
same_month_2014 <- train$y[train$year == 2014]
actual <- test$y
mae <- function(actual, forecast) mean(abs(actual - forecast))
rmse <- function(actual, forecast) sqrt(mean((actual - forecast)^2))
forecast_metrics <- data.frame(
  method = c("Regression + ARMA(1,1)", "Same month in 2014"),
  MAE = c(mae(actual, model_forecast), mae(actual, same_month_2014)),
  RMSE = c(rmse(actual, model_forecast), rmse(actual, same_month_2014))
)
forecast_table <- data.frame(
  month = month.name,
  actual = actual,
  regression_component = trend_forecast,
  ARMA_residual_component = residual_forecast,
  regression_plus_ARMA = model_forecast,
  same_month_2014 = same_month_2014
)
write.csv(forecast_metrics, "tables/Q8_forecast_metrics.csv", row.names = FALSE)
write.csv(forecast_table, "tables/Q8_2015_forecasts.csv", row.names = FALSE)
png("figures/Q8_2015_forecasts.png", width = 1400, height = 650, res = 140, type = "cairo")
plot(test$date, actual / 1e6, type = "o", pch = 16, lwd = 2,
     ylim = range(c(actual, model_forecast, same_month_2014)) / 1e6,
     main = "Actual and forecast estimated sales, 2015",
     xlab = "Month", ylab = "Estimated firearms sold (millions)")
lines(test$date, model_forecast / 1e6, type = "o", pch = 17, lwd = 2, col = "#0072B2")
lines(test$date, same_month_2014 / 1e6, type = "o", pch = 15, lwd = 2, col = "#D55E00")
legend("topleft", c("Actual", "Regression + ARMA(1,1)", "Same month in 2014"),
       col = c("black", "#0072B2", "#D55E00"), pch = c(16, 17, 15), lty = 1,
       bty = "n", cex = 0.9)
dev.off()

# Q9: Missouri monthly estimates around the 2007 permit-to-purchase repeal.
missouri <- subset(alldata, state == "Missouri")
missouri <- missouri[order(missouri$year, missouri$month.num), ]
missouri$estimated_sales <- with(
  missouri, 1.1 * (handgun + longgun) + 2 * multiple_corrected
)
missouri$date <- as.Date(sprintf("%04d-%02d-01", missouri$year, missouri$month.num))
event_date <- as.Date("2007-08-28")
event_window <- subset(missouri, date >= as.Date("2005-01-01") & date <= as.Date("2010-12-01"))
pre_event <- subset(missouri, date >= as.Date("2004-09-01") & date <= as.Date("2007-08-01"))
post_event <- subset(missouri, date >= as.Date("2007-09-01") & date <= as.Date("2010-08-01"))
missouri_summary <- data.frame(
  period = c("36 months before event month", "36 months after event month"),
  start = c("2004-09", "2007-09"),
  end = c("2007-08", "2010-08"),
  months = c(nrow(pre_event), nrow(post_event)),
  mean_estimated_sales = c(mean(pre_event$estimated_sales), mean(post_event$estimated_sales))
)
missouri_summary$difference_vs_pre <- c(NA, diff(missouri_summary$mean_estimated_sales))
write.csv(missouri_summary, "tables/Q9_Missouri_pre_post_summary.csv", row.names = FALSE)
png("figures/Q9_Missouri_2007_event.png", width = 1400, height = 650, res = 140, type = "cairo")
plot(event_window$date, event_window$estimated_sales, type = "o", pch = 16, cex = 0.65,
     col = "#263746", lwd = 1.2,
     main = "Missouri estimated monthly firearm sales, 2005-2010",
     xlab = "Month", ylab = "Estimated firearms sold")
abline(v = event_date, col = "#D55E00", lwd = 2, lty = 2)
text(event_date, max(event_window$estimated_sales) * 0.95,
     "Permit-to-purchase repeal\nAug. 28, 2007", pos = 4,
     col = "#A23E00", cex = 0.9, xpd = NA)
legend("topleft", c("Estimated monthly sales", "Policy effective date"),
       col = c("#263746", "#D55E00"), lty = c(1, 2), pch = c(16, NA),
       bty = "n", cex = 0.9)
dev.off()

# Print the main values for a reproducible run log.
cat("\nTrend coefficient (estimated firearms/month):", coef(trend_fit)["t"], "\n")
cat("December effect relative to January:", coef(trend_fit)["month12"], "\n")
cat("Residual ACF at lags 1, 12, 24:",
    paste(round(acf(r_train, plot = FALSE, lag.max = 24)$acf[c(2, 13, 25)], 3),
          collapse = ", "), "\n\n")
cat("Model comparison:\n")
print(model_table, row.names = FALSE, digits = 6)
cat("\n2015 forecast accuracy:\n")
print(forecast_metrics, row.names = FALSE, digits = 7)
cat("\nMissouri event-window summary:\n")
print(missouri_summary, row.names = FALSE, digits = 7)

# Create the five-page submission PDF using R's built-in vector PDF device.
# The plots below are redrawn as vector graphics so this script has no extra
# document-generation package requirements.
library(grid)
pdf("Final_STA137_Project.pdf", width = 8.5, height = 11,
    family = "serif", pointsize = 9, useDingbats = FALSE,
    title = "Trends, Seasonality, and ARMA Models in Estimated Gun Sales")

draw_text <- function(x, y, label, size = 9, width = 112, face = "plain",
                      color = "#20262b", lineheight = 1.25) {
  wrapped <- paste(strwrap(label, width = width), collapse = "\n")
  grid.text(wrapped, x = unit(x, "npc"), y = unit(y, "npc"),
            just = c("left", "top"),
            gp = gpar(fontfamily = "serif", fontsize = size,
                      fontface = face, col = color, lineheight = lineheight))
}

draw_heading <- function(y, label, size = 11.2) {
  draw_text(0.075, y, label, size = size, width = 110,
            face = "bold", color = "#163446")
}

draw_footer <- function(page) {
  grid.text(paste("STA 137 Final Project - Fall 2026", page, sep = "    |    "),
            x = unit(0.5, "npc"), y = unit(0.018, "npc"),
            gp = gpar(fontfamily = "sans", fontsize = 7, col = "#66737a"))
}

draw_panel <- function(series, title, xlab, ylab, xlim, ylim,
                       x_ticks, x_labels, y_ticks, y_labels,
                       x0 = 0.08, y0 = 0.08, w = 0.84, h = 0.28,
                       hline = NULL, vline = NULL, legend = NULL,
                       y_format = NULL) {
  pushViewport(viewport(x = unit(x0, "npc"), y = unit(y0, "npc"),
                        width = unit(w, "npc"), height = unit(h, "npc"),
                        just = c("left", "bottom"), clip = "off"))
  left <- 0.14; right <- 0.985; bottom <- 0.25; top <- 0.83
  xm <- function(z) left + (z - xlim[1]) / diff(xlim) * (right - left)
  ym <- function(z) bottom + (z - ylim[1]) / diff(ylim) * (top - bottom)
  grid.text(title, x = unit(0.55, "npc"), y = unit(0.90, "npc"),
            gp = gpar(fontfamily = "serif", fontsize = 8.4, fontface = "bold", col = "#263746"))
  grid.rect(x = unit((left + right) / 2, "npc"), y = unit((bottom + top) / 2, "npc"),
            width = unit(right - left, "npc"), height = unit(top - bottom, "npc"),
            gp = gpar(fill = NA, col = "#74828a", lwd = 0.55))
  for (i in seq_along(y_ticks)) {
    yy <- ym(y_ticks[i])
    grid.lines(x = unit(c(left, right), "npc"), y = unit(c(yy, yy), "npc"),
               gp = gpar(col = "#e4e8ea", lwd = 0.45))
    grid.text(y_labels[i], x = unit(left - 0.018, "npc"), y = unit(yy, "npc"),
              just = c("right", "centre"),
              gp = gpar(fontfamily = "sans", fontsize = 6.5, col = "#3e4a50"))
  }
  for (i in seq_along(x_ticks)) {
    xx <- xm(x_ticks[i])
    grid.lines(x = unit(c(xx, xx), "npc"), y = unit(c(bottom, bottom - 0.018), "npc"),
               gp = gpar(col = "#74828a", lwd = 0.55))
    grid.text(x_labels[i], x = unit(xx, "npc"), y = unit(bottom - 0.065, "npc"),
              just = c("centre", "top"),
              gp = gpar(fontfamily = "sans", fontsize = 6.5, col = "#3e4a50"))
  }
  grid.text(xlab, x = unit((left + right) / 2, "npc"), y = unit(0.025, "npc"),
            gp = gpar(fontfamily = "sans", fontsize = 7, col = "#263746"))
  grid.text(ylab, x = unit(0.018, "npc"), y = unit((bottom + top) / 2, "npc"),
            rot = 90,
            gp = gpar(fontfamily = "sans", fontsize = 7, col = "#263746"))
  if (!is.null(hline)) for (value in hline) {
    yy <- ym(value)
    grid.lines(x = unit(c(left, right), "npc"), y = unit(c(yy, yy), "npc"),
               gp = gpar(col = "#777777", lwd = 0.6, lty = 2))
  }
  if (!is.null(vline)) {
    xx <- xm(vline)
    grid.lines(x = unit(c(xx, xx), "npc"), y = unit(c(bottom, top), "npc"),
               gp = gpar(col = "#d55e00", lwd = 1.2, lty = 2))
    grid.text("Aug. 28, 2007", x = unit(min(xx + 0.012, right - 0.02), "npc"),
              y = unit(top - 0.025, "npc"), just = c("left", "top"),
              gp = gpar(fontfamily = "sans", fontsize = 6.5, col = "#a23e00"))
  }
  for (s in series) {
    xx <- xm(s$x); yy <- ym(s$y)
    if (isTRUE(s$stem)) {
      yzero <- ym(0)
      grid.segments(x0 = unit(xx, "npc"), x1 = unit(xx, "npc"),
                    y0 = unit(rep(yzero, length(yy)), "npc"), y1 = unit(yy, "npc"),
                    gp = gpar(col = s$col, lwd = 1.0))
      grid.points(x = unit(xx, "npc"), y = unit(yy, "npc"), pch = 16,
                  size = unit(0.65, "mm"), gp = gpar(col = s$col))
    }
    if (isTRUE(s$line) && length(xx) > 1)
      grid.lines(x = unit(xx, "npc"), y = unit(yy, "npc"),
                 gp = gpar(col = s$col, lwd = if (is.null(s$lwd)) 1.2 else s$lwd))
    if (isTRUE(s$points))
      grid.points(x = unit(xx, "npc"), y = unit(yy, "npc"), pch = 16,
                  size = unit(0.8, "mm"), gp = gpar(col = s$col))
  }
  if (!is.null(legend)) {
    lx <- left + 0.025; ly <- top - 0.03
    for (i in seq_along(legend$labels)) {
      grid.lines(x = unit(c(lx, lx + 0.045), "npc"), y = unit(c(ly, ly), "npc"),
                 gp = gpar(col = legend$colors[i], lwd = 1.5))
      grid.text(legend$labels[i], x = unit(lx + 0.052, "npc"), y = unit(ly, "npc"),
                just = c("left", "centre"),
                gp = gpar(fontfamily = "sans", fontsize = 6.2, col = "#263746"))
      ly <- ly - 0.055
    }
  }
  popViewport()
}

draw_bars <- function(values, labels, title, x0 = 0.08, y0 = 0.07, w = 0.84, h = 0.22) {
  pushViewport(viewport(x = unit(x0, "npc"), y = unit(y0, "npc"),
                        width = unit(w, "npc"), height = unit(h, "npc"),
                        just = c("left", "bottom"), clip = "off"))
  left <- 0.12; right <- 0.99; bottom <- 0.24; top <- 0.82
  grid.text(title, x = unit(0.55, "npc"), y = unit(0.98, "npc"),
            gp = gpar(fontfamily = "serif", fontsize = 8.3, fontface = "bold", col = "#263746"))
  grid.rect(x = unit((left + right) / 2, "npc"), y = unit((bottom + top) / 2, "npc"),
            width = unit(right - left, "npc"), height = unit(top - bottom, "npc"),
            gp = gpar(fill = NA, col = "#74828a", lwd = 0.55))
  maxv <- max(values) * 1.05
  for (tick in c(0, 0.5, 1.0, 1.5)) {
    val <- tick * 1e6
    if (val <= maxv) {
      yy <- bottom + val / maxv * (top - bottom)
      grid.lines(x = unit(c(left, right), "npc"), y = unit(c(yy, yy), "npc"),
                 gp = gpar(col = "#e4e8ea", lwd = 0.45))
      grid.text(sprintf("%.1f", tick), x = unit(left - 0.015, "npc"), y = unit(yy, "npc"),
                just = c("right", "centre"), gp = gpar(fontfamily = "sans", fontsize = 6.2, col = "#3e4a50"))
    }
  }
  n <- length(values); gap <- (right - left) / n; bw <- gap * 0.68
  for (i in seq_len(n)) {
    bx <- left + (i - 0.5) * gap
    bh <- values[i] / maxv * (top - bottom)
    grid.rect(x = unit(bx, "npc"), y = unit(bottom + bh / 2, "npc"),
              width = unit(bw, "npc"), height = unit(bh, "npc"),
              gp = gpar(fill = "#577a8a", col = NA))
    grid.text(labels[i], x = unit(bx, "npc"), y = unit(bottom - 0.06, "npc"),
              gp = gpar(fontfamily = "sans", fontsize = 6.2, col = "#3e4a50"))
  }
  grid.text("Calendar month", x = unit((left + right) / 2, "npc"), y = unit(0.02, "npc"),
            gp = gpar(fontfamily = "sans", fontsize = 7, col = "#263746"))
  grid.text("Mean estimates (millions)", x = unit(0.018, "npc"), y = unit((bottom + top) / 2, "npc"),
            rot = 90, gp = gpar(fontfamily = "sans", fontsize = 7, col = "#263746"))
  popViewport()
}

draw_table <- function(x, y, widths, headers, rows, row_h = 0.034, size = 7.3) {
  total_w <- sum(widths)
  grid.rect(x = unit(x + total_w / 2, "npc"), y = unit(y - row_h / 2, "npc"),
            width = unit(total_w, "npc"), height = unit(row_h, "npc"),
            gp = gpar(fill = "#eaf0f3", col = NA))
  xpos <- x
  for (j in seq_along(headers)) {
    grid.text(headers[j], x = unit(xpos + 0.004, "npc"), y = unit(y, "npc"),
              just = c("left", "centre"),
              gp = gpar(fontfamily = "sans", fontsize = size, fontface = "bold", col = "#163446"))
    xpos <- xpos + widths[j]
  }
  grid.lines(x = unit(c(x, x + total_w), "npc"), y = unit(c(y - row_h, y - row_h), "npc"),
             gp = gpar(col = "#aebac0", lwd = 0.6))
  for (i in seq_along(rows)) {
    yy <- y - i * row_h
    xpos <- x
    for (j in seq_along(headers)) {
      grid.text(rows[[i]][j], x = unit(xpos + 0.004, "npc"), y = unit(yy, "npc"),
                just = c("left", "centre"),
                gp = gpar(fontfamily = "sans", fontsize = size, col = "#20262b"))
      xpos <- xpos + widths[j]
    }
    grid.lines(x = unit(c(x, x + total_w), "npc"), y = unit(c(yy - row_h / 2, yy - row_h / 2), "npc"),
               gp = gpar(col = "#d7dde0", lwd = 0.45))
  }
}

acf_raw <- as.numeric(acf(r_train, plot = FALSE, lag.max = 24)$acf[-1])
pacf_raw <- as.numeric(pacf(r_train, plot = FALSE, lag.max = 24)$acf)
arma_acf <- as.numeric(acf(arma_residuals, plot = FALSE, lag.max = 24)$acf[-1])
dates_numeric <- as.numeric(train$date)
test_x <- seq_len(nrow(test))
mo_x <- as.numeric(event_window$date)

# Page 1: data, raw series, and month averages.
grid.newpage()
grid.text("Trends, Seasonality, and ARMA Models in Estimated Gun Sales",
          x = unit(0.075, "npc"), y = unit(0.965, "npc"), just = c("left", "top"),
          gp = gpar(fontfamily = "serif", fontsize = 17, fontface = "bold", col = "#163446"))
grid.text("STA 137: Applied Time Series Analysis - Fall 2026",
          x = unit(0.077, "npc"), y = unit(0.925, "npc"), just = c("left", "top"),
          gp = gpar(fontfamily = "sans", fontsize = 8.4, col = "#596873"))
draw_heading(0.875, "1. Data and measurement")
draw_text(0.078, 0.847,
  "The supplied file has 768 rows, six variables, and no missing values. Each row is one geographic series in one month from January 2000 through December 2015. Totals is the national aggregate and already includes the listed states; it is not a fifth independent state series. We estimate monthly sales as 1.1 times handgun plus long-gun checks, plus twice corrected multiple-firearm checks. These are FBI NICS checks, not a direct count of completed sales, and the multipliers are assumptions.",
  size = 8.1, width = 126)
draw_heading(0.757, "2. Initial time-series plot")
draw_panel(list(list(x = as.numeric(national$date), y = national$y / 1e6,
                     col = "#263746", line = TRUE, points = FALSE, lwd = 1.25)),
           "Estimated U.S. monthly firearm sales, 2000 to 2015", "Year",
           "Millions", range(as.numeric(national$date)), c(0, 2.6),
           x_ticks = as.numeric(as.Date(paste0(seq(2000, 2015, by = 3), "-01-01"))),
           x_labels = as.character(seq(2000, 2015, by = 3)),
           y_ticks = c(0, 0.5, 1, 1.5, 2, 2.5), y_labels = c("0", ".5", "1.0", "1.5", "2.0", "2.5"),
           x0 = 0.08, y0 = 0.47, w = 0.84, h = 0.255)
draw_text(0.078, 0.455,
  "Sales fall in the early 2000s and then rise, with a year-end peak and lower summer values. December 2012 (2.39 million), December 2015 (2.35 million), and January 2013 (1.90 million) stand out. The changing level and seasonal pattern make a stationary ARMA model inappropriate for the raw series.",
  size = 7.8, width = 128)
draw_heading(0.367, "3. Seasonality")
draw_text(0.078, 0.339,
  "Monthly means use the 15 training years only. December averages 1,250,268 estimated firearms, followed by November at 1,012,161; June and July are lowest at 589,620 and 590,387. A seasonal effect repeats by month, while December 2012 is one unusually high observation.",
  size = 7.8, width = 128)
draw_bars(monthly_means$mean_estimated_sales, month.abb,
          "Mean estimated sales by calendar month, 2000 to 2014", y0 = 0.055, h = 0.22)
draw_footer(1)

# Page 2: deterministic trend, residuals, stationarity.
grid.newpage()
draw_heading(0.95, "4. Removing trend and seasonality")
draw_text(0.078, 0.921,
  "Using only 2000 to 2014, fit Y_t = beta_0 + beta_1 t + sum of month indicators + R_t, with January as the reference. The time coefficient is 3,668.15 firearms per month, holding month fixed. December is 436,979.94 above January after adjusting for trend.",
  size = 8.4, width = 125)
draw_panel(list(list(x = dates_numeric, y = r_train / 1e6,
                     col = "#263746", line = TRUE, points = FALSE, lwd = 1.1)),
           "Training residuals after trend and month effects", "Year",
           "Millions", range(dates_numeric), c(-0.7, 0.7),
           x_ticks = as.numeric(as.Date(paste0(seq(2000, 2014, by = 2), "-01-01"))),
           x_labels = as.character(seq(2000, 2014, by = 2)),
           y_ticks = c(-0.6, -0.3, 0, 0.3, 0.6), y_labels = c("-.6", "-.3", "0", ".3", ".6"),
           x0 = 0.08, y0 = 0.625, w = 0.84, h = 0.245, hline = 0)
draw_text(0.078, 0.608,
  "The fitted trend and regular year-end rise are less visible, though long runs above or below zero and the 2012 to 2013 spikes remain.",
  size = 7.8, width = 128)
draw_heading(0.535, "5. Stationarity and correlation")
draw_text(0.078, 0.507,
  "Weak stationarity requires a constant mean, finite constant variance, and autocovariance depending only on lag. Residual ACF values are 0.846 at lag 1, 0.288 at lag 12, and 0.052 at lag 24. The approximate pointwise 95% bounds are plus or minus 1.96/sqrt(180), or plus or minus 0.146. Lag 12 remains above the bounds; the PACF is strongest at lag 1 and is smaller and negative at lag 2.",
  size = 7.8, width = 128)
bound <- 1.96 / sqrt(length(r_train))
draw_panel(list(list(x = 1:24, y = acf_raw, col = "#263746", stem = TRUE)),
           "Residual ACF", "Lag", "ACF", c(0.5, 24.5), c(-0.3, 1),
           x_ticks = c(1, 4, 8, 12, 16, 20, 24), x_labels = c("1", "4", "8", "12", "16", "20", "24"),
           y_ticks = c(-0.25, 0, 0.25, 0.5, 0.75, 1), y_labels = c("-.25", "0", ".25", ".50", ".75", "1"),
           x0 = 0.06, y0 = 0.105, w = 0.43, h = 0.29, hline = c(-bound, 0, bound))
draw_panel(list(list(x = 1:24, y = pacf_raw, col = "#263746", stem = TRUE)),
           "Residual PACF", "Lag", "PACF", c(0.5, 24.5), c(-0.3, 1),
           x_ticks = c(1, 4, 8, 12, 16, 20, 24), x_labels = c("1", "4", "8", "12", "16", "20", "24"),
           y_ticks = c(-0.25, 0, 0.25, 0.5, 0.75, 1), y_labels = c("-.25", "0", ".25", ".50", ".75", "1"),
           x0 = 0.51, y0 = 0.105, w = 0.43, h = 0.29, hline = c(-bound, 0, bound))
draw_footer(2)

# Page 3: candidate models and diagnostics.
grid.newpage()
draw_heading(0.95, "6. ARMA model fitting")
draw_text(0.078, 0.921,
  "The gradual ACF decay and strongest PACF values at the first two lags motivate AR(2). We compare it with a simple MA(1) and ARMA(1,1), each fit to the same 180 training residuals with integration order zero. Equations are centered on the fitted residual mean mu.",
  size = 8.2, width = 126)
draw_text(0.09, 0.856, "AR(2): R_t - mu = 1.0439(R_(t-1) - mu) - 0.2300(R_(t-2) - mu) + e_t; mu = 4,885.", size = 7.7, width = 122)
draw_text(0.09, 0.823, "MA(1): R_t - mu = e_t + 0.7509 e_(t-1); mu = 756.", size = 7.7, width = 122)
draw_text(0.09, 0.790, "ARMA(1,1): R_t - mu = 0.7668(R_(t-1) - mu) + e_t + 0.3085 e_(t-1); mu = 5,234.", size = 7.7, width = 122)
draw_table(0.085, 0.738,
           widths = c(0.12, 0.34, 0.25, 0.10),
           headers = c("Model", "AR / MA coefficients", "Innovation variance", "AIC"),
           rows = list(
             c("AR(2)", "1.0439, -0.2300", "6.165 x 10^9", "4577.77"),
             c("MA(1)", "0.7509", "1.034 x 10^10", "4668.23"),
             c("ARMA(1,1)", "0.7668, 0.3085", "6.111 x 10^9", "4576.23")
           ), row_h = 0.036, size = 7.2)
draw_text(0.09, 0.594,
  "Innovation variance is in squared estimated firearms. The intercept returned by arima() is the mean in these centered equations.",
  size = 7.4, width = 125)
draw_heading(0.54, "7. Model diagnostics")
draw_text(0.078, 0.512,
  "The Ljung-Box null is that residual autocorrelations through lag 24 are jointly zero. Degrees of freedom are 24 - (p + q). AR(2): Q=23.20, df=22, p=0.391; MA(1): Q=219.19, df=23, p<0.001; ARMA(1,1): Q=23.00, df=22, p=0.402. ARMA(1,1) has the lowest AIC and no broad residual ACF pattern, so it is selected. Isolated spikes remain; this test does not explain their causes.",
  size = 7.8, width = 128)
draw_panel(list(list(x = dates_numeric, y = arma_residuals / 1e6,
                     col = "#263746", line = TRUE, points = FALSE, lwd = 1.0)),
           "ARMA(1,1) residuals", "Year", "Millions",
           range(dates_numeric), c(-0.4, 0.6),
           x_ticks = as.numeric(as.Date(paste0(seq(2000, 2014, by = 2), "-01-01"))),
           x_labels = as.character(seq(2000, 2014, by = 2)),
           y_ticks = c(-0.3, 0, 0.3, 0.6), y_labels = c("-.3", "0", ".3", ".6"),
           x0 = 0.06, y0 = 0.11, w = 0.43, h = 0.27, hline = 0)
draw_panel(list(list(x = 1:24, y = arma_acf, col = "#263746", stem = TRUE)),
           "ACF after ARMA(1,1)", "Lag", "ACF", c(0.5, 24.5), c(-0.3, 1),
           x_ticks = c(1, 4, 8, 12, 16, 20, 24), x_labels = c("1", "4", "8", "12", "16", "20", "24"),
           y_ticks = c(-0.25, 0, 0.25, 0.5, 0.75, 1), y_labels = c("-.25", "0", ".25", ".50", ".75", "1"),
           x0 = 0.51, y0 = 0.11, w = 0.43, h = 0.27, hline = c(-bound, 0, bound))
draw_footer(3)

# Page 4: forecasts and Missouri event comparison.
grid.newpage()
draw_heading(0.95, "8. Out-of-sample forecasts")
draw_text(0.078, 0.921,
  "For each month of 2015, add the training-only trend and month prediction to the ARMA(1,1) forecast of the residual component. The benchmark repeats the observed value from the same month in 2014. Fitting and model selection use 2000 to 2014 only.",
  size = 8.1, width = 126)
forecast_series <- list(
  list(x = test_x, y = actual / 1e6, col = "#20262b", line = TRUE, points = TRUE, lwd = 1.4),
  list(x = test_x, y = model_forecast / 1e6, col = "#0072b2", line = TRUE, points = TRUE, lwd = 1.4),
  list(x = test_x, y = same_month_2014 / 1e6, col = "#d55e00", line = TRUE, points = TRUE, lwd = 1.4)
)
draw_panel(forecast_series, "Actual and forecast estimated sales, 2015", "Month", "Millions",
           c(1, 12), c(0.7, 2.5), x_ticks = c(1, 4, 7, 10, 12),
           x_labels = c("Jan", "Apr", "Jul", "Oct", "Dec"),
           y_ticks = c(0.8, 1.2, 1.6, 2.0, 2.4), y_labels = c(".8", "1.2", "1.6", "2.0", "2.4"),
           x0 = 0.08, y0 = 0.68, w = 0.84, h = 0.23,
           legend = list(labels = c("Actual", "Regression + ARMA", "Same month in 2014"),
                         colors = c("#20262b", "#0072b2", "#d55e00")))
draw_table(0.18, 0.645, widths = c(0.42, 0.16, 0.16),
           headers = c("Forecast method", "MAE", "RMSE"),
           rows = list(c("Trend + month + ARMA(1,1)", "134,478", "230,478"),
                       c("Same month in 2014", "108,228", "199,316")),
           row_h = 0.033, size = 7.5)
draw_text(0.078, 0.535,
  "The same-month benchmark performs better. Both methods miss the exceptional December rise, so the one-year error is strongly affected by that single shock.",
  size = 7.8, width = 128)
draw_heading(0.475, "9. Missouri and the 2007 policy event")
draw_text(0.078, 0.447,
  "Missouri repealed its handgun permit-to-purchase requirement effective August 28, 2007. The 36-month mean before the event month (September 2004 to August 2007) is 18,394 estimated firearms per month; the following 36-month mean is 27,975, a difference of 9,581. This descriptive comparison has no control group and does not adjust for national demand, seasonality, or other state changes, so it cannot establish a policy effect.",
  size = 7.7, width = 128)
draw_panel(list(list(x = mo_x, y = event_window$estimated_sales / 1000,
                     col = "#263746", line = TRUE, points = TRUE, lwd = 0.9)),
           "Missouri estimates around the 2007 permit-to-purchase repeal", "Year",
           "Thousands", range(mo_x), c(8, 42),
           x_ticks = as.numeric(as.Date(paste0(seq(2005, 2010, by = 1), "-01-01"))),
           x_labels = as.character(seq(2005, 2010, by = 1)),
           y_ticks = c(10, 20, 30, 40), y_labels = c("10", "20", "30", "40"),
           x0 = 0.08, y0 = 0.08, w = 0.84, h = 0.235,
           vline = as.numeric(event_date))
draw_footer(4)

# Page 5: 200-300 word conclusion and sources.
grid.newpage()
draw_heading(0.95, "10. Conclusions")
conclusion <- paste(
  "The analysis estimates monthly U.S. firearm sales from FBI NICS background-check counts and separates the series into a linear time trend, calendar-month effects, and serial dependence. Estimated sales generally rise over the sample and have clear annual seasonality: December has the largest training-period average, while June and July are among the lowest. The fitted trend is about 3,668 estimated firearms per month. After removing trend and month effects, residuals remain persistent: the lag-1 autocorrelation is 0.846 and lag 12 is 0.288. Among the candidate models, ARMA(1,1) has the lowest AIC (4576.23); its Ljung-Box test at lag 24 does not reject the joint no-autocorrelation null at 5 percent (p = 0.402), although isolated shocks remain. For 2015, the regression-plus-ARMA forecast has MAE 134,478 and RMSE 230,478. The same-month-2014 benchmark performs better, with MAE 108,228 and RMSE 199,316; neither anticipates the exceptional December 2015 peak. In Missouri, the unadjusted three-year mean after the 2007 permit repeal is about 9,581 estimates per month higher than before. This pattern is descriptive and does not establish a policy effect. Two limitations matter. First, NICS checks are only a proxy for completed firearm sales, and the multipliers are assumptions. Second, the simple before-after event comparison has no control group and cannot separate the policy from concurrent national or state changes. Forecast conclusions are also limited by the single 12-month test year and its unusually large year-end spike.",
  sep = " "
)
draw_text(0.078, 0.916, conclusion, size = 9.0, width = 116, lineheight = 1.3)
draw_heading(0.47, "References")
draw_text(0.078, 0.44,
  "Aisch, Gregor, and Josh Keller. 2016. What Happens After Calls for New Gun Restrictions? Sales Go Up. The New York Times, June 13. https://www.nytimes.com/interactive/2015/12/10/us/gun-sales-terrorism-obama-restrictions.html",
  size = 7.6, width = 125)
draw_text(0.078, 0.35,
  "Webster, Daniel W., Cassandra Kercher Crifasi, and Jon S. Vernick. 2014. Effects of the Repeal of Missouri's Handgun Purchaser Licensing Law on Homicides. Journal of Urban Health 91(2): 293-302. https://pmc.ncbi.nlm.nih.gov/articles/PMC3978146/",
  size = 7.6, width = 125)
draw_text(0.078, 0.25,
  "Data: STAT137_Gun_Sales_2000_2015.csv, supplied with the course project. All analyses and forecasts were generated by the accompanying R script.",
  size = 7.6, width = 125, color = "#505a60")
draw_footer(5)

dev.off()
