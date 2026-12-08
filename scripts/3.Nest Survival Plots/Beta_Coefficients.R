# Load libraries ----------------------------------------------------------


library(tidyverse)
library(RMark)
library(MuMIn)
library(ggpattern)
library(ggtext)
library(ggplot2)

windowsFonts(my_font = windowsFont("Tahoma"))


# Read in Data ------------------------------------------------------------


nest <- read.csv("working/RMarknesting.csv")


# Data Wrangling ----------------------------------------------------------


nest$Nestling <- factor(nest$Nestling,
                        levels = c("0", "1"))

nest$Year <- factor(nest$Year,
                    levels = c("2021", "2022", "2023", "2024"))

# This loop creates a new data frame for each species and removes any
# dataframes from the environment that aren"t over 30 observations.


for (i in unique(nest$Spec)) {
  
  #Create a dataframe name based on the cleaned species name with ".surv" appended
  df_name <- paste0(i, ".surv")
  
  # Filter the data based on the condition for the current species
  current_df <- filter(nest, Spec == i & Stage != "Laying")
  
  # Remove NA values from the dataframe
  MISSING <- is.na(current_df$AgeFound)
  
  sum(MISSING)
  
  current_df <- subset(current_df, 
                       subset = !MISSING)
  
  # Assign the cleaned and filtered dataframe to the dynamically generated name
  assign(df_name, current_df)
}


# List all objects in the environment
all_objects <- ls()

# Identify dataframes ending with ".surv" and having more than 30 observations
surv_dataframes_to_keep <- all_objects[sapply(all_objects, function(df) {
  inherits(get(df), "data.frame") && grepl("\\.surv$", df) && nrow(get(df)) > 30
})]

# Remove all objects except those meeting the criteria
objects_to_remove <- setdiff(all_objects, surv_dataframes_to_keep)
if (length(objects_to_remove) > 0) {
  rm(list = objects_to_remove)
}


# Run the top models ------------------------------------------------------


WEME.trt <- mark(WEME.surv, 
                 nocc = max(WEME.surv$LastChecked), 
                 model = "Nest", 
                 groups = "Nestling",
                 adjust = FALSE,
                 delete = TRUE, 
                 model.parameters = list(S = list(formula =  ~1 + Nestling)))

BRBL.trt <- mark(BRBL.surv, 
                 nocc = max(BRBL.surv$LastChecked), 
                 model = "Nest", 
                 groups = c("Year",
                            "Nestling"),
                 adjust = FALSE,
                 delete = TRUE, 
                 model.parameters = list(S = list(formula =  ~1 + Year + Nestling + Litter)))

CCSP.trt <- mark(CCSP.surv, 
                 nocc = max(CCSP.surv$LastChecked), 
                 model = "Nest", 
                 groups = c("Year",
                            "Nestling"),
                 adjust = FALSE,
                 delete = TRUE, 
                 model.parameters = list(S = list(formula =  ~1 + Year + Nestling + LitterD + Bare)))

MODO.trt <- mark(MODO.surv, 
                 nocc = max(MODO.surv$LastChecked), 
                 model = "Nest", 
                 groups = c("Year",
                            "Nestling"),
                 adjust = FALSE,
                 delete = TRUE, 
                 model.parameters = list(S = list(formula =  ~1 + Year + Time + I(Time^2) + Nestling + KBG)))

RWBL.trt <- mark(RWBL.surv, 
                 nocc = max(RWBL.surv$LastChecked), 
                 model = "Nest", 
                 groups = "Nestling",
                 adjust = FALSE,
                 delete = TRUE, 
                 model.parameters = list(S = list(formula =  ~1 + Time + Nestling + BHCONum)))

GADW.trt <- mark(GADW.surv, 
                 nocc = max(GADW.surv$LastChecked), 
                 model = "Nest", 
                 groups = "Year",
                 adjust = FALSE,
                 delete = TRUE, 
                 model.parameters = list(S = list(formula =  ~1 + Year + NestAge + grazed + pDoD + Forb)))

NOPI.trt <- mark(NOPI.surv, 
                 nocc = max(NOPI.surv$LastChecked), 
                 model = "Nest",
                 adjust = FALSE,
                 delete = TRUE, 
                 model.parameters = list(S = list(formula =  ~1 + Litter + VOR)))

BWTE.trt <- mark(BWTE.surv, 
                 nocc = max(BWTE.surv$LastChecked), 
                 model = "Nest",
                 groups = "Year",
                 adjust = FALSE,
                 delete = TRUE, 
                 model.parameters = list(S = list(formula =  ~1 + Year + NestAge + Veg.Height)))

MALL.trt <- mark(MALL.surv, 
                 nocc = max(MALL.surv$LastChecked), 
                 model = "Nest",
                 groups = "Year",
                 adjust = FALSE,
                 delete = TRUE, 
                 model.parameters = list(S = list(formula =  ~1 + Litter)))

NSHO.trt <- mark(NSHO.surv, 
                 nocc = max(NSHO.surv$LastChecked), 
                 model = "Nest",
                 groups = "Year",
                 adjust = FALSE,
                 delete = TRUE, 
                 model.parameters = list(S = list(formula =  ~1 + SmoothB)))


# Pull out Beta coefficients ----------------------------------------------


WEME.beta <- coef(WEME.trt) |>
  cbind(confint(WEME.trt, level = 0.85)) |> 
  dplyr::select(estimate, `7.5 %`, `92.5 %`) |> 
  rownames_to_column(var = "Variable") |> 
  rename(c("Coefficient" = "estimate",
           "lcl" = "7.5 %",
           "ucl" = "92.5 %")) |> 
  mutate(Species = "WEME")

BRBL.beta <- coef(BRBL.trt) |>
  cbind(confint(BRBL.trt, level = 0.85)) |> 
  dplyr::select(estimate, `7.5 %`, `92.5 %`) |> 
  rownames_to_column(var = "Variable") |> 
  rename(c("Coefficient" = "estimate",
           "lcl" = "7.5 %",
           "ucl" = "92.5 %")) |> 
  mutate(Species = "BRBL")

CCSP.beta <- coef(CCSP.trt) |>
  cbind(confint(CCSP.trt, level = 0.85)) |> 
  dplyr::select(estimate, `7.5 %`, `92.5 %`) |> 
  rownames_to_column(var = "Variable") |> 
  rename(c("Coefficient" = "estimate",
           "lcl" = "7.5 %",
           "ucl" = "92.5 %")) |> 
  mutate(Species = "CCSP")

MODO.beta <- coef(MODO.trt) |>
  cbind(confint(MODO.trt, level = 0.85)) |> 
  dplyr::select(estimate, `7.5 %`, `92.5 %`) |> 
  rownames_to_column(var = "Variable") |> 
  rename(c("Coefficient" = "estimate",
           "lcl" = "7.5 %",
           "ucl" = "92.5 %")) |> 
  mutate(Species = "MODO")

RWBL.beta <- coef(RWBL.trt) |>
  cbind(confint(RWBL.trt, level = 0.85)) |> 
  dplyr::select(estimate, `7.5 %`, `92.5 %`) |> 
  rownames_to_column(var = "Variable") |> 
  rename(c("Coefficient" = "estimate",
           "lcl" = "7.5 %",
           "ucl" = "92.5 %")) |> 
  mutate(Species = "RWBL")

GADW.beta <- coef(GADW.trt) |>
  cbind(confint(GADW.trt, level = 0.85)) |> 
  dplyr::select(estimate, `7.5 %`, `92.5 %`) |> 
  rownames_to_column(var = "Variable") |> 
  rename(c("Coefficient" = "estimate",
           "lcl" = "7.5 %",
           "ucl" = "92.5 %")) |> 
  mutate(Species = "GADW")

NOPI.beta <- coef(NOPI.trt) |>
  cbind(confint(NOPI.trt, level = 0.85)) |> 
  dplyr::select(estimate, `7.5 %`, `92.5 %`) |> 
  rownames_to_column(var = "Variable") |> 
  rename(c("Coefficient" = "estimate",
           "lcl" = "7.5 %",
           "ucl" = "92.5 %")) |> 
  mutate(Species = "NOPI")

BWTE.beta <- coef(BWTE.trt) |>
  cbind(confint(BWTE.trt, level = 0.85)) |> 
  dplyr::select(estimate, `7.5 %`, `92.5 %`) |> 
  rownames_to_column(var = "Variable") |> 
  rename(c("Coefficient" = "estimate",
           "lcl" = "7.5 %",
           "ucl" = "92.5 %")) |> 
  mutate(Species = "BWTE")

MALL.beta <- coef(MALL.trt) |>
  cbind(confint(MALL.trt, level = 0.85)) |> 
  dplyr::select(estimate, `7.5 %`, `92.5 %`) |> 
  rownames_to_column(var = "Variable") |> 
  rename(c("Coefficient" = "estimate",
           "lcl" = "7.5 %",
           "ucl" = "92.5 %")) |> 
  mutate(Species = "MALL")

NSHO.beta <- coef(NSHO.trt) |>
  cbind(confint(NSHO.trt, level = 0.85)) |> 
  dplyr::select(estimate, `7.5 %`, `92.5 %`) |> 
  rownames_to_column(var = "Variable") |> 
  rename(c("Coefficient" = "estimate",
           "lcl" = "7.5 %",
           "ucl" = "92.5 %")) |> 
  mutate(Species = "NSHO")

beta <- bind_rows(WEME.beta,
                  BRBL.beta,
                  CCSP.beta, 
                  MODO.beta,
                  RWBL.beta,
                  GADW.beta,
                  NOPI.beta,
                  BWTE.beta,
                  MALL.beta,
                  NSHO.beta)

unique(beta$Variable)

beta$Variable <- case_match(beta$Variable,
                            "S:(Intercept)" ~ "Intercept",
                            "S:Nestling1" ~ "Nestling",
                            "S:Year2022" ~ "Year 2022",
                            "S:Year2023" ~ "Year 2023",
                            "S:Year2024" ~ "Year 2024",
                            "S:Litter" ~ "Litter Cover",
                            "S:LitterD" ~ "Litter Depth",
                            "S:Bare" ~ "Bare Ground Cover",
                            "S:Time" ~ "Time",
                            "S:I(Time^2)" ~ "Time^2",
                            "S:KBG" ~ "Kentucky Bluegrass Cover",
                            "S:BHCONum" ~ "BHCO Eggs",
                            "S:NestAge" ~ "Nest Age",
                            "S:grazed" ~ "Days Grazed",
                            "S:pDoD" ~ "Prior Grazing Intensity",
                            "S:Forb" ~ "Forb Cover",
                            "S:VOR" ~ "Visual Obstruction",
                            "S:Veg.Height" ~ "Veg Height",
                            "S:SmoothB" ~ "Smooth Brome Cover")

beta$Variable <- factor(beta$Variable,
                        levels = c("Intercept", "Year 2022", "Year 2023", "Year 2024", "Time",
                                   "Time^2", "BHCO Eggs", "Nest Age", "Nestling", "Prior Grazing Intensity", "Days Grazed",
                                   "Kentucky Bluegrass Cover", "Forb Cover", "Smooth Brome Cover", "Litter Cover",
                                   "Bare Ground Cover", "Litter Depth", "Veg Height", "Visual Obstruction"))


# Defining Themes --------------------------------------------------------


theme_pub <- theme(panel.grid.major = element_blank(),
                   panel.grid.minor = element_blank(),
                   panel.background = element_blank(), 
                   plot.background = element_blank(),
                   axis.line = element_line(color = "black"),
                   axis.ticks = element_line(color = "black"),
                   plot.title = element_text(family = "my_font",
                                             hjust = .5,
                                             vjust = 1,
                                             size = 30,
                                             color = "black"),
                   axis.title.x = element_text(family = "my_font",
                                               size = 20,
                                               color = "black",
                                               vjust = 1),
                   axis.title.y = element_text(family = "my_font",
                                               size = 20,
                                               color = "black",
                                               angle = 90,
                                               vjust = 1),
                   axis.text.x = element_text(family = "my_font",
                                              size = 20,
                                              color = "black"),
                   axis.text.y = element_text(family = "my_font",
                                              size = 20,
                                              color = "black"),
                   legend.background = element_blank(),
                   legend.position = "none")

theme_pres <- theme(panel.grid.major = element_blank(),
                    panel.grid.minor = element_blank(),
                    panel.background = element_blank(), 
                    plot.background = element_blank(),
                    axis.line = element_line(color = "white"),
                    axis.ticks = element_line(color = "white"),
                    plot.title = element_text(family = "my_font",
                                              hjust = .5,
                                              vjust = 1,
                                              size = 30,
                                              color = "black"),
                    axis.title.x = element_text(family = "my_font",
                                                size = 20,
                                                color = "white",
                                                vjust = 1),
                    axis.title.y = element_text(family = "my_font",
                                                size = 20,
                                                color = "white",
                                                angle = 90,
                                                vjust = 1),
                    axis.text.x = element_text(family = "my_font",
                                               size = 20,
                                               color = "black"),
                    axis.text.y = element_text(family = "my_font",
                                               size = 20,
                                               color = "white"),
                    legend.background = element_blank(),
                    legend.position = "none")


# Plot Data Separately ------------------------------------------------------------------------


beta_f <- filter(beta, Variable != "Intercept" & Variable != "Year 2022" & Variable != "Year 2023" & Variable != "Year 2024",
                   Variable != "Time" & Variable != "Time^2" & Variable != "BHCO Eggs" & Variable != "Nestling" & Variable != "Nest Age")

beta_f$Species <- factor(beta_f$Species,
                         levels = c("BRBL", "MODO", "CCSP",
                                    "GADW", "BWTE", "NOPI", "MALL", "NSHO"))

beta_f$Type <- ifelse(beta_f$Species == "GADW", "FAC",
                      ifelse(beta_f$Species == "BWTE", "FAC",
                             ifelse(beta_f$Species == "NOPI", "FAC",
                                    ifelse(beta_f$Species == "MALL", "FAC",
                                           ifelse(beta_f$Species == "NSHO", "FAC",
                                                  ifelse(beta_f$Species == "RWBL", "FAC",
                                                         ifelse(beta_f$Species == "MODO", "FAC",
                                                                ifelse(beta_f$Species == "BRBL", "OBL",
                                                                       ifelse(beta_f$Species == "CCSP", "FAC",
                                                                              ifelse(beta_f$Species == "WEME", "OBL",
                                                                                     NA))))))))))

beta_f$Type <- factor(beta_f$Type,
                      levels = c("FAC", "OBL"))

beta_f$Group <- ifelse(beta_f$Variable %in% c("Litter Cover", "Litter Depth", "Bare Ground Cover", "Veg Height", "Veg Density"),
                       "Structure",
                       ifelse(beta_f$Variable %in% c("Days Grazed", "Prior Grazing Intensity"),
                              "Grazing",
                              ifelse(beta_f$Variable %in% c("Kentucky Bluegrass Cover", "Forb Cover", "Smooth Brome Cover"),
                                     "Composition",
                                     NA)))


# Creating Point Plot -----------------------------------------------------


(beta_point <- ggplot(beta_f |> 
                        mutate(Species = factor(Species, levels = c("GADW", "CCSP", "BRBL", "MALL", "NOPI",
                                                                    "BWTE", "NSHO", "MODO"))), 
                      aes(x = Variable,
                          y = Coefficient)) +
   geom_hline(yintercept = 0,
              lty = 2,
              color = "black") +
   geom_point(aes(x = Variable,
                  y = Coefficient),
              size = 2,
              color = "black") +
   geom_errorbar(aes(x = Variable,
                     ymin = lcl,
                     ymax = ucl),
                 width = .5,
                 linewidth = .5,
                 color = "black") +
   scale_x_discrete(labels = c("Litter Cover" = "Litter<br>Cover",
                               "Bare Ground Cover" = "Bare<br>Ground",
                               "Litter Depth" = "Litter<br>Depth",
                               "Prior Grazing Intensity" = "Prior Grazing<br>Intensity",
                               "Days Grazed" = "Days<br>Grazed",
                               "Forb Cover" = "Forb<br>Cover",
                               "Veg Height" = "Vegetation<br>Height",
                               "Visual Obstruction" = "Visual<br>Obstruction",
                               "Smooth Brome Cover" = "*Bromus inermis*<br>Cover",
                               "Kentucky Bluegrass Cover" = "*Poa pratensis*<br>Cover")) +
   theme(panel.grid.major = element_blank(),
         panel.grid.minor = element_blank(),
         panel.background = element_blank(), 
         plot.background = element_blank(),
         axis.line = element_line(color = "black"),
         axis.ticks = element_line(color = "black"),
         plot.title = element_text(family = "my_font",
                                   hjust = .5,
                                   vjust = 1,
                                   size = 14,
                                   color = "black"),
         axis.title.x = element_blank(),
         axis.title.y = element_text(family = "my_font",
                                     size = 10,
                                     color = "black"),
         axis.text.x = element_markdown(family = "my_font",
                                        size = 10,
                                        color = "black"),
         axis.text.y = element_markdown(family = "my_font",
                                        size = 10,
                                        color = "black"),
         strip.text.x = element_text(family = "my_font", 
                                     size = 12, 
                                     face = "bold.italic", 
                                     color = "black"),
         strip.background = element_blank(),
         legend.background = element_blank()) +
   facet_wrap(~Species, 
              scales = "free",
              ncol = 2,
              labeller = labeller(Species = c("GADW" = "Mareca strepera",
                                              "CCSP" = "Spizella pallida",
                                              "BRBL" = "Euphagus cyanocephalus",
                                              "MALL" = "Anas platyrhynchos",
                                              "NOPI" = "Anas acuta", 
                                              "BWTE" = "Spatula discors",
                                              "MODO" = "Zenaida macroura",
                                              "NSHO" = "Spatula clypeata"))) +
   labs(title = NULL,
        x = NULL,
        y = expression("Beta " (beta))) +
   coord_flip())

ggsave(beta_point,
       filename = "outputs/figs/betaPoint.png",
       bg = "white",
       dpi = 600,
       height = 6.76,
       width = 7.0)

# If you want to clean up the mark*.inp, .vcv, .res and .out
#  and .tmp files created by RMark in the working directory,
#  execute "rm(list = ls(all = TRUE))" - see 2 lines below.
# NOTE: this will delete all objects in the R session.
rm(list = ls(all = TRUE))
# Then, execute "cleanup(ask = FALSE)" to delete orphaned output
#  files from MARK. Execute "?cleanup" to learn more
cleanup(ask = FALSE)

