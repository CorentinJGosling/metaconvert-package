.onAttach <- function(libname, pkgname) {
  installed_version <- utils::packageVersion("metaConvert")

  packageStartupMessage(
    paste0(
      "metaConvert v", installed_version, "\n",
      "-> Email us at corentin.gosling@parisnanterre.fr if you notice any bug. <-\n",
      "If you use the package in a publication, please cite the associated reference:\n",
      "Gosling CJ, Cortese S, Solmi M, et al. metaConvert: an automatic suite for estimation of 11 different effect size measures and flexible conversion across them. Research Synthesis Methods. 2025;16(3):575-586. doi:10.1017/rsm.2025.11."
    )
  )

  invisible()
}
