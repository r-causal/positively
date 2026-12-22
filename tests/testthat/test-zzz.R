test_that("the package namespace loads and attaches", {
  expect_true("positively" %in% loadedNamespaces())
  expect_true("package:positively" %in% search())
})

test_that(".onLoad registers S7 methods without error", {
  # .onLoad() calls S7::methods_register(), which is idempotent, so invoking
  # it again on the loaded namespace is a genuine check that it runs cleanly.
  expect_no_error(
    .onLoad(
      libname = dirname(find.package("positively")),
      pkgname = "positively"
    )
  )
})

test_that("the re-exported generics are functions, not S7 placeholders", {
  # Registering a method on an external generic leaves a placeholder in the
  # namespace unless S7::S7_on_build() runs at build time, which would leave
  # these exports unusable in an installed package.
  expect_true(is.function(positively::tidy))
  expect_true(is.function(positively::glance))
  expect_true(is.function(positively::autoplot))
})
