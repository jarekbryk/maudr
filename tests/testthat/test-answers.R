# answer_key.xlsx holds the fitted values from every answer sheet. With no
# noise, its Km must match the Km each student was assigned.

test_that("answer_key.xlsx is written and matches assigned Km without noise", {
	proj <- initialiseProject(
		path = tempdir(),
		name = basename(tempfile("proj")),
		verbose = FALSE
	)
	setup <- assignReactions(project_path = proj, verbose = FALSE)
	generateAssignments(
		run_timestamp = setup$timestamp,
		project_path = proj,
		use_jitter = FALSE,
		verbose = FALSE
	)
	generateAnswers(
		run_timestamp = setup$timestamp,
		project_path = proj,
		output_files = "single",
		verbose = FALSE
	)
	
	key_file <- file.path(
		proj,
		"output",
		"answers_output",
		setup$timestamp,
		"answer_key.xlsx"
	)
	expect_true(file.exists(key_file))
	
	key <- readxl::read_xlsx(key_file)
	
	expect_equal(nrow(key), nrow(setup$metadata) / 2)
	expect_equal(
		key$Km_uninhibited,
		key$Km_assigned_uninhibited,
		tolerance = 0.01
	)
	expect_equal(
		key$Km_inhibited,
		key$Km_assigned_inhibited,
		tolerance = 0.01
	)
})