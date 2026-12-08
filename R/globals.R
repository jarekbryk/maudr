utils::globalVariables(c(
  # column names resolved via tidy evaluation (dplyr, tidyr)
  "student_no",
  "first_name",
  "surname",
  "student_id",
  "rxn_substrate",
  "rxn_condition",
  "rxn_time",
  "substrate_conc",
  "absorbance",
  "rate",
  "Vmax",
  "Km",
  "inhibition_actual",
  # assignReactions: .id column created by tidyr::uncount()
  "id",
  # generateAnswers: nested list-columns
  "data",
  "rates",
  "est",
  "abs_vs_time_plot",
  "mm_plot",
  "lb_plot",
  "table1",
  "table2",
  # generateAnswers plot_lb: aes columns and fitted line
  "x",
  "y",
  "intercept",
  "slope",
  # generateAnswers plot_lb: ggpmisc after_stat computed variables
  "eq.label",
  "rr.label",
  # generateAnswers answer key
  "condition",
  "Km_assigned",
  "inhibition_assigned",
  "Km_assigned_uninhibited",
  "Km_assigned_inhibited",
  "Km_uninhibited",
  "Vmax_uninhibited",
  "Km_inhibited",
  "Vmax_inhibited"
))
