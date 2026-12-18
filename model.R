# 02 — Random forest and model assessment
library(randomForest)
library(tidyverse)
library(zoo)
load("CT_Wetland_Forecast/outputs/methane_model_data.RDATA")

# Prepare the modeling table and collapse rare IGBP classes.
model_data_org <- methane_model_data %>%
  ungroup() %>%
  drop_na(FCH4_F_gC, TA_F, soil_nitrogen, moisture_prev3, IGBP,
          soil_ph, month_sin, month_cos)
common_igbp <- model_data_org %>%
  distinct(SITE_ID, IGBP) %>%
  count(IGBP, name = "n_sites") %>%
  filter(n_sites >= 3) %>%
  pull(IGBP)
model_data <- model_data_org %>%
  mutate(IGBP_model = as.factor(if_else(IGBP %in% common_igbp, IGBP, "Other")),
         row_id = row_number())
print(model_data %>% distinct(SITE_ID, IGBP_model) %>% count(IGBP_model))

# 80/20 split and class evaluation metrics.
set.seed(111)
train <- model_data %>% sample_frac(0.80)
test <- model_data %>% anti_join(select(train, row_id), by = "row_id")
model_metrics <- function(observed, predicted) {
  tibble(rmse = sqrt(mean((observed - predicted)^2, na.rm = TRUE)),
         mae = mean(abs(observed - predicted), na.rm = TRUE),
         r2 = cor(observed, predicted, use = "complete.obs")^2,
         bias = mean(predicted - observed, na.rm = TRUE))
}

# Final predictors
final_predictors <- c("TA_F", "soil_nitrogen", "moisture_prev3", "IGBP_model",
                      "soil_ph", "month_sin", "month_cos")
final_formula <- reformulate(final_predictors, response = "FCH4_F_gC")
set.seed(111)
temp_only <- randomForest(FCH4_F_gC ~ TA_F, data = train, ntree = 600, mtry = 1)
set.seed(111)
fch4_rf <- randomForest(final_formula, data = train, ntree = 600, mtry = 3,
                        nodesize = 1, importance = TRUE, keep.forest = TRUE)
test$pred_final <- predict(fch4_rf, test)
row_metrics <- bind_rows(
  temperature_only = model_metrics(test$FCH4_F_gC, predict(temp_only, test)),
  seven_predictors = model_metrics(test$FCH4_F_gC, test$pred_final), .id = "assessment")
varImpPlot(fch4_rf)
observed_plot <- ggplot(test, aes(FCH4_F_gC, pred_final)) +
  geom_point(alpha = 0.65) + geom_abline(slope = 1, intercept = 0, color = "red") +
  labs(x = "Observed flux (g C/m²/month)", y = "Predicted flux (g C/m²/month)")
ggsave("CT_Wetland_Forecast/outputs/observed_vs_predicted.png", observed_plot, width = 6, height = 5)


# LOSO
set.seed(111)

held_out <- map_dfr(sort(unique(model_data$SITE_ID)), function(site_id) {
  train_site <- model_data %>% filter(SITE_ID != site_id)
  test_site <- model_data %>% filter(SITE_ID == site_id)
  
  fit <- randomForest(final_formula, data = train_site,
                      ntree = 600, mtry = 3,
                      nodesize = 1, keep.forest = TRUE)
  
  tower_prediction <- predict(fit, test_site)
  
  test_site %>% 
    transmute(SITE_ID, YearMon, IGBP_model, LOCATION_LONG,
              LOCATION_LAT, observed = FCH4_F_gC,
              tower_prediction)
})

wetland_test <- held_out %>% filter(IGBP_model == "WET")

loso_metrics <- bind_rows(
  all_sites_LOSO = model_metrics(
    held_out$observed, held_out$tower_prediction),
  wetland_LOSO = model_metrics(
    wetland_test$observed, wetland_test$tower_prediction),
  .id = "assessment")

final_metrics <- bind_rows(row_metrics, loso_metrics)
print(final_metrics)

write_csv(final_metrics,
          "CT_Wetland_Forecast/outputs/validation_metrics.csv")
write_csv(held_out,
          "CT_Wetland_Forecast/outputs/held_out_tower_predictions.csv")


# Refit on all observations after validation, for spatial application.
set.seed(111)
fch4_rf <- randomForest(final_formula, data = model_data, ntree = 600, mtry = 3,
                        nodesize = 1, importance = TRUE, keep.forest = TRUE)
importance(fch4_rf)
save(fch4_rf, model_data, train, test, final_formula, final_predictors, final_metrics,
     file = "CT_Wetland_Forecast/outputs/ct_wetland_model.RDATA")

