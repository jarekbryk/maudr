# A throwaway project folder, removed (and the registered project path
# restored) when the calling test finishes
local_project <- function(env = parent.frame()) {
  withr::local_options(
    maudr.project_path = getOption("maudr.project_path"),
    .local_envir = env
  )
  initialiseProject(
    path = withr::local_tempdir(.local_envir = env),
    verbose = FALSE
  )
}
