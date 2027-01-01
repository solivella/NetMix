## What a process knows about itself from the moment it loaded the package: its process ID
## (a forked copy has another: see .parallelPlan()) and the build of the package that it
## loaded (see .readStamp())
.session <- new.env()

.onLoad <- function(libname, pkgname){
  .session$pid <- Sys.getpid()
  .session$stamp <- .readStamp(libname, pkgname)
}
