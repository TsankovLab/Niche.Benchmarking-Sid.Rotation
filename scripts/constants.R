library(scales)
library(viridis)

CATEGORICAL_PATIENT_FEATURE_COLOR_MAPS <- 
    list(
        tissue  = 
            list(
                Vascular  = 'orange',
                Alveolar  = 'purple',
                Bronchial = 'green',
                None      = 'grey70'
            ),
        sex     = 
            list(
                'Male' = 'blue',
                'Female' = 'red'
            )
    )

NUMERICAL_PATIENT_FEATURE_COLOR_MAPS <- 
    list(
        # age     = viridis_pal(option = "C"), # blue‑green 
        # PMI     = scales::seq_gradient_pal("lightpink", "darkred"),   # pink → red 
        # n_cores = colorRampPalette(c("#fff5eb", "#7f2704")) # sequential orange‑brown
        age     = "viridis",
        PMI     = "magma", 
        n_cores = "cvidis"
    )

