# Run by Binder (mybinder.org) when the environment is built, from the top folder of this repository:
# installs the packages the scripts need, then the package manypred (folder pkg).
install.packages(c("remotes", "ggplot2", "ggtext", "patchwork"))
remotes::install_local("pkg", dependencies = TRUE, upgrade = "never")
stopifnot(requireNamespace("manypred", quietly = TRUE))     # stop the build if the package could not be installed
