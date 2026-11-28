# Refresh the source fingerprints used by the numerical replication scripts.
# Run from the repository root after editing package modules.
package_dir <- normalizePath('eivGP', mustWork = TRUE)
definitions <- character()
for (path in list.files(file.path(package_dir, 'R'), '[.]R$', full.names = TRUE)) {
  for (expression in parse(path)) {
    if (!is.call(expression) || !is.symbol(expression[[1L]]) ||
        !as.character(expression[[1L]]) %in% c('<-', '=') ||
        !is.symbol(expression[[2L]]) || !is.call(expression[[3L]]) ||
        !identical(expression[[3L]][[1L]], as.name('function'))) next
    name <- as.character(expression[[2L]])
    if (name %in% definitions) stop('Duplicate package function: ', name, ' in ', path)
    definitions <- c(definitions, name)
  }
}
modules <- c(file.path(package_dir, 'R', c('helpers.R', 'mcmc.R', 'hmc.R',
                                          'RcppExports.R', 'plotting.R', 'disk.R')),
             list.files(file.path(package_dir, 'src'), '([.]cpp$|^Makevars)', full.names = TRUE))
utils::write.csv(data.frame(module = basename(modules), md5 = unname(tools::md5sum(modules))),
                 file.path(package_dir, 'inst', 'module-manifest.csv'), row.names = FALSE)
cat('R and native sampler sources parsed/hashed. Install with R CMD INSTALL eivGP.\n')
