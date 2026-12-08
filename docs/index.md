# maudr

## Introduction

**maudr** is an R package designed to generate, distribute, and evaluate
enzyme kinetics data for undergraduate teaching. A typical use scenario
of the package is for instructors to produce individual datasets for
students that contain absorbance values for an inhibited and
non-inhibited reaction of alcohol dehydrogenase over a range of
substrate concentrations and with different inhibitors. Because
individual datasets analysed by students would then require individual
solutions to be calculated and visualised by instructors, the package
also produces the plots and estimated Km and Vmax values from individual
students’ datasets and comparisons of inhibited and non-inhibited
conditions.

More information about the package is available on the [maudr
website](https://jarekbryk.github.io/maudr/) and in the vignette.

## ⬇️ Installation

**maudr** is only available on GitHub, there are no plans to upload it
to CRAN.

``` r

install.packages("remotes")
remotes::install_github("jarekbryk/maudr")
```

## 📈 Usage

### Introduction

The package uses enzyme kinetic parameters for *S. cerevisiae* alcohol
dehydrogenase, as established in a [1987 publication by Ganzhorn *et
al.*](https://www.jbc.org/article/S0021-9258(18)61419-X/pdf). An Excel
file with the parameters for ADH and its inhibitors is provided by
default (`reaction_parameters.xlsx`), however, parameters for other
enzymes and inhibitors can be provided by the user, as long as the
column names remain unchanged (Fig. 1.). The table needs a row for every
substrate with every inhibition type, plus a `no_inhibition` row for
each substrate. `Vmax` is the maximal reaction rate, in units of product
concentration per unit of time. In the default table it is calculated as
`Kcat × enzyme_conc × 4`, because yeast alcohol dehydrogenase has four
active sites; for another enzyme, use its own number of active sites:

![Fig. 1.: Reaction parameters table (this is the default ADH table
included with the package; it is also used in demo mode).
](reference/figures/example_reaction_parameters_file.png)

Fig. 1.: Reaction parameters table (this is the default ADH table
included with the package; it is also used in demo mode).\
\

If the default parameters are used, the only input file required for the
package is an Excel file with a list of students for whom the datasets
will be generated and analysed. This file must have one row per student,
with the following column headers (Fig. 2.). Each student is identified
by `student_no` and `first_name`, so this combination must be unique:

![Fig. 2.: Example student list (this list is included for the demo
mode). ](reference/figures/example_student_list_file.png)

Fig. 2.: Example student list (this list is included for the demo
mode).\
\

## ⚙️ Process

The package has four main functions, meant to be used in order. They are
deliberately not pipeable, so instructors can inspect the output after
each step.

### `initialiseProject()`

Sets up a top-level folder (default location: current folder) where the
input data will be stored and output produced. The top-level folder will
be named “maudr_assignments” unless a different name is specified by the
user. Folders `data` and `output` are created, with subfolders
`output/assignments_output` and `output/answers_output`. RStudio project
structure is not used.

### `assignReactions()`

Takes a list of students and a table with enzyme parameters and creates
a metadata table with an assignment of every student-to-reaction
conditions, randomly drawn from the `reaction_parameters.xlsx` file.
This table is deposited in the `output/assignments_output` folder in the
top-level project folder created by
[`initialiseProject()`](https://github.com/jarekbryk/maudr/reference/initialiseProject.md).
A random seed is chosen for each run (unless one is provided) and saved
in the metadata, so any run can be repeated exactly.

If neither of the input files are provided, this function runs in a demo
mode, using a provided list of four imaginary students and enzyme
parameters for the ADH to proceed.

The output of
[`assignReactions()`](https://github.com/jarekbryk/maudr/reference/assignReactions.md)
is a list with a timestamp and the metadata table with student-reaction
assignments. The timestamp is used as an input for the next function and
serves as a unique identifier for each run of the package.

### `generateAssignments()`

Takes the timestamp from
[`assignReactions()`](https://github.com/jarekbryk/maudr/reference/assignReactions.md)
as input, reads the student-reaction assignments saved for that run, and
produces an Excel file for each student with absorbances for the
reactions with their assigned substrate and inhibitor. A small amount of
random noise (SD 0.0025 absorbance units by default, readings capped at
0) makes every student’s file unique while keeping the inhibition type
clear. The files are deposited in the `output/assignments_output` folder
with a given timestamp.

![Fig. 3.: Example student assignment file.
](reference/figures/example_student_assignment_file.png)

Fig. 3.: Example student assignment file.\
\

### `generateAnswers()`

Takes the timestamp as input and produces a PDF answer sheet for each
student’s data: absorbance vs time, Michaelis-Menten and Lineweaver-Burk
plots, and the estimated Km and Vmax. The PDFs can be generated
individually for each student, all together in a single file, or both.
It also writes `answer_key.xlsx`, one row per student with the assigned
inhibition type and Km and the fitted Km and Vmax, for marking.
Everything is deposited in the `output/answers_output` folder with a
given timestamp.

Km and Vmax are estimated by non-linear fitting of the Michaelis-Menten
equation. Students who calculate them from a Lineweaver-Burk plot
(e.g. in Excel) may get values that differ by a few percent. Rates and
the fitted Vmax are in absorbance units per minute (ΔAbs/min), as
students would calculate them from their data, so they are not directly
comparable with `Vmax` in the parameters table; Km is in mM.

![Fig. 4.: Example answer file.
](reference/figures/example_answer_file.png)

Fig. 4.: Example answer file.\
\

## 👩🏽‍💻️ Example use

``` r

library(maudr)

initialiseProject(path = "~/Desktop")

# students_file.xlsx is copied into the data folder;
# the default reaction_parameters.xlsx is used
setup <- assignReactions(student_file = "~/Documents/students_file.xlsx")

# One Excel file per student, in output/assignments_output
generateAssignments(run_timestamp = setup$timestamp)

# Answer PDFs (one per student plus one combined) and answer_key.xlsx,
# in output/answers_output
generateAnswers(
  run_timestamp = setup$timestamp,
  output_files = "both"
)
```

## 📁 Example directory

    maudr_assignments/
    ├── data/
    └── output/
        ├── assignments_output/
        │   └── <timestamp>/
        │       ├── setup_metadata.xlsx          <- assignments and seed (instructor only)
        │       └── <student>_data.xlsx          <- give these to students
        └── answers_output/
            └── <timestamp>/
                ├── answers_all_students.pdf     <- answer sheets
                ├── <student>_answers.pdf        (if output_files = "separate" or "both")
                └── answer_key.xlsx              <- marking spreadsheet

Each run has its own timestamped folder, so files from different runs
never mix.

## 💪🏽 Acknowledgements

Use of the [nls
function](https://search.r-project.org/R/refmans/stats/html/nls.html) to
plot and estimate Michaelis-Menten curves was inspired by [this 2015
post by prof. Paul Brennan describing prof. Rob Benton’s script on how
to use
it](https://rforbiochemists.blogspot.com/2015/05/plotting-and-fitting-enzymology-data.html).
We are also grateful to [Fonti Kar](https://github.com/fontikar) for
helpful suggestions that improved the package.
