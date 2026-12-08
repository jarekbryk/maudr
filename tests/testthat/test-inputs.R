# Bad inputs must stop with a clear error, not produce blank or wrong files.

test_that("assignReactions() needs an initialised project", {
  withr::local_options(maudr.project_path = NULL)
  empty <- withr::local_tempdir()

  expect_error(
    assignReactions(project_path = empty, verbose = FALSE),
    "initialiseProject"
  )
})

test_that("user files are copied to data/", {
  proj <- local_project()
  students <- system.file("extdata", "student_names.xlsx", package = "maudr")

  assignReactions(student_file = students, project_path = proj, verbose = FALSE)

  expect_true(file.exists(file.path(proj, "data", "student_names.xlsx")))
})

test_that("duplicate student IDs are rejected", {
  proj <- local_project()
  students <- file.path(withr::local_tempdir(), "students.xlsx")
  writexl::write_xlsx(
    tibble::tibble(
      student_no = c("u1", "u1", "u2"),
      first_name = c("Anna", "Anna", "Ben"),
      surname = c("A", "B", "C")
    ),
    students
  )

  expect_error(
    assignReactions(student_file = students, project_path = proj, verbose = FALSE),
    "U1_ANNA"
  )
})

test_that("a missing substrate/inhibition row in the enzyme file is rejected", {
  proj <- local_project()
  enzymes <- file.path(withr::local_tempdir(), "enzymes.xlsx")
  system.file("extdata", "reaction_parameters.xlsx", package = "maudr") |>
    readxl::read_excel() |>
    dplyr::filter(
      !(rxn_substrate == "ethanol" & inhibition_actual == "no_inhibition")
    ) |>
    writexl::write_xlsx(enzymes)

  expect_error(
    assignReactions(enzyme_file = enzymes, project_path = proj, verbose = FALSE),
    "ethanol \\+ no_inhibition"
  )
})

test_that("generateAnswers() stops if student files are missing", {
  proj <- local_project()
  setup <- assignReactions(project_path = proj, verbose = FALSE)

  expect_error(
    generateAnswers(setup$timestamp, project_path = proj, verbose = FALSE),
    "generateAssignments"
  )
})

test_that("a project folder still works after it is moved", {
  proj <- local_project()
  setup <- assignReactions(project_path = proj, verbose = FALSE)
  generateAssignments(setup$timestamp, project_path = proj, verbose = FALSE)

  moved <- file.path(withr::local_tempdir(), "moved")
  file.rename(proj, moved)

  expect_no_error(
    generateAnswers(setup$timestamp, project_path = moved, verbose = FALSE)
  )
})

test_that("the user's random number stream is left alone", {
  proj <- local_project()

  set.seed(42)
  expected <- runif(1)

  set.seed(42)
  setup <- assignReactions(project_path = proj, seed = 1, verbose = FALSE)
  generateAssignments(setup$timestamp, project_path = proj, verbose = FALSE)

  expect_equal(runif(1), expected)
})
