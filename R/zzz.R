.onLoad <- function(libname, pkgname) {
  S7::methods_register()

  invisible()
}

# Registering a method on an external generic leaves a placeholder in the
# namespace; this removes it when the package is built. It must run at the top
# level of the file that collates last, after every method registration.
S7::S7_on_build()
