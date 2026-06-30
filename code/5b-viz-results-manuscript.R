# libraries ----
pacman::p_load(dplyr,
               tidyr,
               ggplot2,
               scales,
               purrr,
               openxlsx,
               stringr,
               ggokabeito)

# data ----
ss.df <- readRDS(here::here("clean data","sens_spec_results.RDS"))
inc_df <- readRDS(here::here("clean data","inc_results3.RDS"))
risk_df <- readRDS(here::here("clean data","risk_results3.RDS"))
ve_df <- readRDS(here::here("clean data","ve_results3.RDS"))
sample.df <- readRDS(here::here("clean data","sample_sizes3.RDS"))

# main data ----
main_results <- readRDS(here::here("clean data","scenario ve results","Main_v2.RDS"))
inc_main  <- main_results$incidence
risk_main <- main_results$risk
ve_main   <- main_results$ve

# update severity variable label for severity score ----
# List of dataset names as strings
datasets <- c("ss.df", "inc_df", "risk_df", "ve_df", "sample.df", "inc_main", "risk_main", "ve_main")

for (d in datasets) {
  # Get the dataset from the global environment
  temp <- get(d)
  
  # Replace the string in the 'severity' column (assuming it's a character vector)
  temp$severity[temp$severity == "MAL-ED Score >=6"] <- "Severity score >=6"
  
  # Assign the modified dataset back to the global environment
  assign(d, temp)
}

################################################################################
########### Figures for manuscript #############################################
################################################################################
# Figure: Sensitivity and specificity ----
ggplot(ss.df |>
         filter(scenario == "Main"),
       aes(x = country_id, y = mean, color = country_id, shape = severity)) +
  geom_point(position = position_dodge(width = 0.5), size = 2) +  
  geom_errorbar(aes(ymin = lower, ymax = upper), 
                position = position_dodge(width = 0.5), width = 0.2) + 
  facet_grid(measure ~ endpoint, scales = "free", switch = "y") +  
  labs(x = "Country", y = NULL, 
       shape = "Severity", color = "Country") +
  scale_y_continuous(labels = percent_format(scale = 100)) + 
  scale_color_brewer(palette = "Dark2") +  
  theme_minimal() + 
  theme(legend.position = "bottom",
        axis.text.x = element_text(angle = 45, hjust = 1),
        strip.placement = "outside") +
  guides(color = guide_legend(ncol = 1),
         shape = guide_legend(ncol = 1))

ggsave(here::here("figures","manuscript","sens_spec.jpg"),width = 14, height = 7)

# Figure: VE bias ----
ggplot(ve_main |>
         filter(measure == "VE Bias"), 
       aes(x = country_id, y = mean, color = country_id, shape = severity)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey", size = 0.8) +
  geom_point(position = position_dodge(width = 0.5), size = 1.5) +  
  geom_errorbar(aes(ymin = lower, ymax = upper), 
                position = position_dodge(width = 0.5), width = 0.2,
                linewidth = 0.35) + 
  facet_grid(. ~ endpoint) +  
  scale_y_continuous(labels = scales::percent_format(scale = 100), 
                     # limits = c(-1, 1),
                     breaks = seq(-0.5,0.5,by = 0.1)) + 
  labs(x = "Country", y = "Bias in observed VE",
       shape = NULL) +
  scale_color_brewer(palette = "Dark2") +  
  theme_minimal() + 
  theme(legend.position = "bottom",
        axis.text.x = element_text(angle = 45, hjust = 1),
        strip.placement = "outside") +
  guides(color = "none") # Hide the legend for color

ggsave(here::here("figures","manuscript","ve_bias.jpg"),width = 16, height = 4)

# Figure: VE bias vs sample size ----
bias.sample <- ve_main |>
  filter(measure == "VE Bias") |>
  left_join(sample.df %>% 
              filter(scenario == "Main"), 
            by = c("country_id","endpoint","severity","scenario")) |>
 filter(!(endpoint %in% c("Endpoint 2B:\nShigella Ct<30.4", "Endpoint 4B:\nShigella Ct<30.4 +\nno other pathogen Ct<30"))) |> 
  mutate(endpoint = factor(endpoint,
                           levels = c("Endpoint 1:\nAny Shigella",
                                      "Endpoint 2A:\nShigella Ct<28.8",
                                      "Endpoint 2B:\nShigella Ct<30.4",
                                      "Endpoint 3:\nAny Shigella +\nno other pathogen",
                                      "Endpoint 4A:\nShigella Ct<28.8 +\nno other pathogen Ct<30",
                                      "Endpoint 4B:\nShigella Ct<30.4 +\nno other pathogen Ct<30",
                                      "Endpoint Culture:\nCulture positive"),
                           labels = c("Endpoint 1: Any Shigella",
                                      "Endpoint 2A: Shigella Ct<28.8",
                                      "Endpoint 2B: Shigella Ct<30.4",
                                      "Endpoint 3: Any Shigella + no other pathogen",
                                      "Endpoint 4A: Shigella Ct<28.8 + no other pathogen Ct<30",
                                      "Endpoint 4B: Shigella Ct<30.4 + no other pathogen Ct<30",
                                      "Endpoint Culture: Culture positive"))) |> 
#   group_by(severity) |> 
  mutate(min.sample = min(ntotal),
         p.diff.sample = (ntotal - min.sample)/((ntotal+min.sample)/2))

ggplot(data = bias.sample, aes(x = p.diff.sample,y = mean, shape = country_id,color = endpoint))+
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey", size = 0.8) +
  geom_point(alpha = 0.8)+
  geom_errorbar(aes(ymin = lower, ymax = upper), 
                width = 0.05,
                linewidth = 0.35, alpha = 0.8) + 
  facet_wrap(vars(severity),ncol = 1)+
  theme_linedraw() +  
  labs(x = "Percent Difference in Sample size", y = "Bias in observed VE", 
       shape = "Country", color = "Endpoint") +
  scale_y_continuous(labels = percent_format(scale = 100)) + 
  scale_x_continuous(labels = scales::percent) +
#   ggokabeito::scale_color_okabe_ito() +
  scale_color_manual(values = c("#E69F00", "#56B4E9", "#009E73", "#D55E00", "#CC79A7"))+
  scale_shape_manual(values = c(16,17,15,18))+
  theme_linedraw() + 
  theme(legend.position = "right",
        strip.background = element_rect(fill = "white"),
        strip.text = element_text(color = "black"))

ggsave(here::here("figures","manuscript","ve_bias_vs_sample.jpg"),height = 5, width = 7)
