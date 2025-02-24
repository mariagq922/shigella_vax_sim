# libraries ----
pacman::p_load(dplyr,
               tidyr,
               ggplot2,
               scales)

# data ----
ss.df <- readRDS(here::here("clean data","sens_spec_results.RDS"))
inc_df <- readRDS(here::here("sim data","inc_results.RDS"))
risk_df <- readRDS(here::here("sim data","risk_results.RDS"))
ve_df <- readRDS(here::here("clean data","ve_results.RDS"))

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
  theme(legend.position = "right",
        axis.text.x = element_text(angle = 45, hjust = 1),
        strip.placement = "outside") 

ggsave(here::here("figures","sens_spec.jpg"),width = 10, height = 6)

# Figure: All diarrhea incidence ----

ggplot(inc_df |> 
         filter(scenario == "Main") |>
         filter(severity == "All diarrhea",
                        measure %in% c("True","Observed")), 
       aes(x = country_id, y = mean, color = country_id, shape = measure)) +
  geom_point(position = position_dodge(width = 0.5), size = 2) +  
  geom_errorbar(aes(ymin = lower, ymax = upper), 
                position = position_dodge(width = 0.5), width = 0.2) + 
  facet_grid(vax ~ endpoint, switch = "y") +  
  labs(x = "Country", y = "Incidence per 100 child-years", 
       shape = NULL, color = "Country") +
  scale_color_brewer(palette = "Dark2") +  
  theme_minimal() + 
  theme(legend.position = "right",
        axis.text.x = element_text(angle = 45, hjust = 1),
        strip.placement = "outside") 

ggsave(here::here("figures","inc_all_diarrhea.jpg"),width = 8, height = 5)

# Figure: Severe diarrhea (MAL-ED Score >=6) incidence ----

ggplot(inc_df |> 
         filter(scenario == "Main") |>
         filter(severity == "MAL-ED Score >=6",
                        measure %in% c("True","Observed")), 
       aes(x = country_id, y = mean, color = country_id, shape = measure)) +
  geom_point(position = position_dodge(width = 0.5), size = 2) +  
  geom_errorbar(aes(ymin = lower, ymax = upper), 
                position = position_dodge(width = 0.5), width = 0.2) + 
  facet_grid(vax ~ endpoint, switch = "y") +  
  labs(x = "Country", y = "Incidence per 100 child-years", 
       shape = NULL, color = "Country") +
  scale_color_brewer(palette = "Dark2") +  
  theme_minimal() + 
  theme(legend.position = "right",
        axis.text.x = element_text(angle = 45, hjust = 1),
        strip.placement = "outside") 

ggsave(here::here("figures","inc_sev_score_diarrhea.jpg"),width = 8, height = 5)

# Figure: Severe diarrhea (GEMS MSD) incidence ----

ggplot(inc_df |> 
         filter(scenario == "Main") |>
         filter(severity == "GEMS MSD",
                        measure %in% c("True","Observed")), 
       aes(x = country_id, y = mean, color = country_id, shape = measure)) +
  geom_point(position = position_dodge(width = 0.5), size = 2) +  
  geom_errorbar(aes(ymin = lower, ymax = upper), 
                position = position_dodge(width = 0.5), width = 0.2) + 
  facet_grid(vax ~ endpoint, switch = "y") +  
  labs(x = "Country", y = "Incidence per 100 child-years", 
       shape = NULL, color = "Country") +
  scale_color_brewer(palette = "Dark2") +  
  theme_minimal() + 
  theme(legend.position = "right",
        axis.text.x = element_text(angle = 45, hjust = 1),
        strip.placement = "outside") 

ggsave(here::here("figures","inc_sev_gems_diarrhea.jpg"),width = 8, height = 5)

# Figure: VE ----

ggplot(ve_df |>
         filter(scenario == "Main") |>
         filter(measure %in% c("True VE","Observed VE")) |>
         mutate(lower = ifelse(lower < 0,0,lower)), 
       aes(x = country_id, y = mean, color = country_id, shape = measure)) +
  geom_point(position = position_dodge(width = 0.5), size = 2) +  
  geom_errorbar(aes(ymin = lower, ymax = upper), 
                position = position_dodge(width = 0.5), width = 0.2) + 
  facet_grid(severity ~ endpoint, switch = "y") +  
  labs(x = "Country", y = "Vaccine Efficacy (VE)", 
       shape = NULL, color = "Country") +
  scale_y_continuous(labels = percent_format(scale = 100),limits = c(0,1),
                     breaks = c(0,0.2,0.4,0.6,0.8,1)) + 
  scale_color_brewer(palette = "Dark2") +  
  theme_minimal() + 
  theme(legend.position = "right",
        axis.text.x = element_text(angle = 45, hjust = 1),
        strip.placement = "outside") 

ggsave(here::here("figures","ve_obs_true.jpg"),width = 8, height = 8)


# Figure VE bias ----
ggplot(ve_df |> 
         filter(measure == "VE Bias"), 
       aes(x = country_id, y = mean, color = country_id, shape = severity)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey", size = 0.8) +
  geom_point(position = position_dodge(width = 0.5), size = 2) +  
  geom_errorbar(aes(ymin = lower, ymax = upper), 
                position = position_dodge(width = 0.5), width = 0.2) + 
  facet_grid(. ~ endpoint) +  
  scale_y_continuous(labels = scales::percent_format(scale = 100), 
                     limits = c(-1, 1),
                     breaks = c(-0.8, -0.6, -0.4, -0.2, 0, 0.2, 0.4, 0.6, 0.8)) + 
  labs(x = "Country", y = "Bias in observed VE",
       shape = NULL) +
  scale_color_brewer(palette = "Dark2") +  
  theme_minimal() + 
  theme(legend.position = "bottom",
        axis.text.x = element_text(angle = 45, hjust = 1),
        strip.placement = "outside") +
  guides(color = "none") # Hide the legend for color

ggsave(here::here("figures","ve_bias.jpg"),width = 10, height = 5)


