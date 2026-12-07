### Run to set up and start Geomorph Shiny App ###

## code copied from the gmshiny website (https://www.gmshiny.com) on May 20, 2022

install.packages("devtools")
devtools::install_github("hadley/devtools")
install.packages("remotes")

# This first chunk of code is only necessary for first time users or after the most recent update to gmShiny (most recent update: 2/17/22)
remotes::install_github("INWTlab/shiny-matrix", force = T)
devtools::install_version("RRPP", version = "1.1.2")
devtools::install_version("geomorph", version = "4.0.1")
devtools::install_version("shiny", version = "1.12.1")
devtools::install_version("shinyjs",version = "2.1.1")
devtools::install_version("shinyalert", version = "3.1.0")
devtools::install_version("shinyWidgets", version = "0.6.0")
devtools::install_version("shinydashboard", version = "0.7.3")
devtools::install_version("shinythemes", version = "1.2.0")
devtools::install_version("shinyMatrix", version = "0.8.0")
devtools::install_version("shinyjqui", version = "0.4.1")
devtools::install_version("shinymeta", version = "0.2.1")
devtools::install_version("prettycode", version = "1.1.0")
devtools::install_version("ape", version = "5.8-1")
devtools::install_version("stringr", version = "1.6.0")
devtools::install_version("stringi", version = "1.8.7")
devtools::install_version("RColorBrewer", version = "1.1-3")
devtools::install_version("reactlog", version = "1.1.1")
devtools::install_version("StereoMorph", version = "1.6.7")
devtools::install_version("shinybusy",version = "0.3.3")
devtools::install_version("plotly", version = "4.11.0")
## This will take a while and may prompt you to confirm updates to other packages that are
## required by the packages we want to install. Just say no to all of them.

# Returning users can run this line alone
shiny::runUrl("https://github.com/geomorphR/gmShiny/archive/master.tar.gz")

write('PATH="${RTOOLS40_HOME}\\usr\\bin;${PATH}"', file = "~/.Renviron", append = TRUE)

