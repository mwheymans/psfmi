test_that("psfmi_lr handles non-numeric factor predictors without coercion NAs", {
  data("lbpmilr", package = "psfmi")
  d <- lbpmilr
  d$Smoking <- factor(d$Smoking, levels = c(0, 1), labels = c("No", "Yes"))
  d$Satisfaction <- factor(
    d$Satisfaction,
    levels = c(1, 2, 3),
    labels = c("Low", "Med", "High")
  )

  for (dir in c("BW", "FW")) {
    for (m in c("D1", "D2", "D3", "D4", "MPR")) {
      res <- suppressMessages(expect_no_warning(
        psfmi_lr(
          data = d,
          formula = Chronic ~ Pain + factor(Satisfaction) + Smoking,
          nimp = 5,
          impvar = "Impnr",
          p.crit = 0.05,
          direction = dir,
          method = m
        )
      ))
      expect_s3_class(res, "pmods")
      expect_true("factor(Satisfaction)" %in% res$predictors_final)
      expect_false(anyNA(res$data$Smoking))
      expect_false(anyNA(res$data$Satisfaction))
    }
  }

  res_nopredwrap <- suppressMessages(expect_no_warning(
    psfmi_lr(
      data = d,
      formula = Chronic ~ Pain + Satisfaction + Smoking,
      nimp = 5,
      impvar = "Impnr",
      p.crit = 0.05,
      direction = "BW",
      method = "D1"
    )
  ))
  expect_s3_class(res_nopredwrap, "pmods")
  expect_true("Satisfaction" %in% res_nopredwrap$predictors_final)

  res_catarg <- suppressMessages(expect_no_warning(
    psfmi_lr(
      data = d,
      Outcome = "Chronic",
      predictors = c("Pain", "Smoking"),
      cat.predictors = "Satisfaction",
      nimp = 5,
      impvar = "Impnr",
      p.crit = 0.05,
      direction = "BW",
      method = "D1"
    )
  ))
  expect_s3_class(res_catarg, "pmods")
  expect_true("factor(Satisfaction)" %in% res_catarg$predictors_final)

  res_int <- suppressMessages(expect_no_warning(
    psfmi_lr(
      data = d,
      formula = Chronic ~ Pain + factor(Satisfaction) * Smoking,
      nimp = 5,
      impvar = "Impnr",
      p.crit = 0.05,
      direction = "BW",
      method = "D1"
    )
  ))
  expect_s3_class(res_int, "pmods")
})

test_that("psfmi_lr handles dichotomous factor predictors with method RR", {
  data("lbpmilr", package = "psfmi")
  d <- lbpmilr
  d$Smoking <- factor(d$Smoking, levels = c(0, 1), labels = c("No", "Yes"))
  d$Gender <- factor(d$Gender, levels = c(0, 1), labels = c("0", "1"))

  for (dir in c("BW", "FW")) {
    res <- suppressMessages(expect_no_warning(
      psfmi_lr(
        data = d,
        formula = Chronic ~ Pain + Smoking + Gender,
        nimp = 5,
        impvar = "Impnr",
        p.crit = 0.05,
        direction = dir,
        method = "RR"
      )
    ))
    expect_s3_class(res, "pmods")
    expect_equal(res$predictors_final, "Pain")
  }
})

test_that("psfmi_lr validates factor outcomes and multi-level factors under RR", {
  data("lbpmilr", package = "psfmi")

  d_num_outcome <- lbpmilr
  d_num_outcome$Chronic <- factor(d_num_outcome$Chronic, levels = c(0, 1))
  res <- suppressMessages(expect_no_warning(
    psfmi_lr(
      data = d_num_outcome,
      formula = Chronic ~ Pain + Smoking,
      nimp = 5,
      impvar = "Impnr",
      p.crit = 0.05,
      direction = "FW",
      method = "D3"
    )
  ))
  expect_s3_class(res, "pmods")

  d_bad_outcome <- lbpmilr
  d_bad_outcome$Chronic <- factor(
    d_bad_outcome$Chronic,
    levels = c(0, 1),
    labels = c("No", "Yes")
  )
  expect_error(
    psfmi_lr(
      data = d_bad_outcome,
      formula = Chronic ~ Pain + Smoking,
      nimp = 5,
      impvar = "Impnr",
      p.crit = 1,
      method = "RR"
    ),
    "Outcome should be a 0 - 1 variable"
  )

  d_multilevel <- lbpmilr
  d_multilevel$Satisfaction <- factor(
    d_multilevel$Satisfaction,
    levels = c(1, 2, 3),
    labels = c("Low", "Med", "High")
  )
  expect_error(
    psfmi_lr(
      data = d_multilevel,
      formula = Chronic ~ Pain + Satisfaction,
      nimp = 5,
      impvar = "Impnr",
      p.crit = 1,
      method = "RR"
    ),
    "Categorical or spline variables in model"
  )
})
