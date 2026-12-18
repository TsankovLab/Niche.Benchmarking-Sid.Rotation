# where data and stuff is
source(here('scripts', 'paths.R'))
# usefull constants for formatting/options
source(here('scripts', 'constants.R'))
# load raw data + clean up patient outcomes + featurize medical histories across patients
source(here('scripts', 'utils.R'))
source(here('scripts', 'utils.analysis.R'))
# for making figures
source(here('scripts', 'utils.plot.R'))
# for parallelizing stuff in notebooks
library(furrr)
plan(multisession, workers=2)
