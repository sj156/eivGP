#!/usr/bin/env Rscript
# Restore public versioned dependencies, then install this checkout's package.
args<-commandArgs(TRUE)
if(any(!args%in%c("--check","--install-local")))stop("Options: --check or --install-local (otherwise restore dependencies and install)")
script<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
root<-dirname(dirname(normalizePath(script)))
lib<-Sys.getenv("EIVGP_R_LIBRARY",file.path(root,".r-library"))
dir.create(lib,recursive=TRUE,showWarnings=FALSE);.libPaths(c(normalizePath(lib),.libPaths()))
install_dir<-normalizePath(lib,mustWork=TRUE)
check<-"--check"%in%args
if(!check && !"--install-local"%in%args) {
  options(repos=c(CRAN="https://cloud.r-project.org"))
  if(!requireNamespace("renv",quietly=TRUE))install.packages("renv",lib=install_dir)
  renv::restore(project=root,library=install_dir,lockfile=file.path(root,"renv.lock"),prompt=FALSE)
}
source(file.path(root, "tools/numerical-common.R"), local = TRUE)
lock <- numerical_check_dependencies()
if(as.character(getRversion())!=lock$R$Version)warning("Lockfile was tested with R ",lock$R$Version,"; this R is ",getRversion(),". Record and validate differences before pooling results")
if(!check) {
  status<-system2(file.path(R.home("bin"),"R"),c("CMD","INSTALL","--preclean",paste0("--library=",shQuote(install_dir)),shQuote(file.path(root,"eivGP"))))
  if(status!=0)stop("Local package installation failed")
}
numerical_check_installation()
cat("Numerical dependency versions and installed source identity match.\n")
capture.output(sessionInfo(),file=file.path(install_dir,"numerical-sessionInfo.txt"))
