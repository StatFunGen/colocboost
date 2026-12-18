make_coordinate_ucos_result <- function() {
  variables <- c(
    "chr1:100:A:G", "chr1:200:A:G", "chr1:300:A:G", "chr1:400:A:G"
  )
  ucos_index <- list("ucos1:y2" = c(2L, 3L))

  result <- list(
    data_info = list(
      n_outcomes = 2L,
      n_variables = length(variables),
      outcome_info = list(
        outcome_names = c("BP", "MDD"),
        is_focal = c(FALSE, FALSE)
      ),
      variables = variables,
      z = list(BP = c(0.1, 0.2, 0.3, 0.4), MDD = c(0.4, 0.3, 0.2, 0.1)),
      coef = list(BP = rep(0, length(variables)), MDD = rep(0, length(variables)))
    ),
    vcp = rep(0, length(variables)),
    cos_summary = data.frame(cos_id = character(), focal_outcome = logical()),
    cos_details = list(
      cos = list(
        cos_variables = NULL,
        cos_index = NULL,
        cos_top_variables = data.frame(top_index = integer(), top_variables = character()),
        cos_outcomes = list(outcome_index = list()),
        cos_vcp = list()
      )
    ),
    ucos_details = list(
      ucos = list(
        ucos_index = ucos_index,
        ucos_variables = list("ucos1:y2" = variables[c(2L, 3L)])
      ),
      ucos_outcomes = list(
        outcome_index = list("ucos1:y2" = 2L),
        outcome_name = list("ucos1:y2" = "MDD")
      ),
      ucos_weight = list("ucos1:y2" = c(0, 0.6, 0.4, 0)),
      ucos_top_variables = data.frame(
        top_index = 2L,
        top_variables = variables[2L],
        row.names = "ucos1:y2"
      )
    )
  )
  class(result) <- "colocboost"
  result
}

get_input_plot <- get("get_input_plot", envir = environment(colocboost_plot))

test_that("coordinate plots map appended uCoS indices to genomic positions", {
  plot_input <- suppressWarnings(get_input_plot(
    make_coordinate_ucos_result(),
    plot_ucos = TRUE,
    plot_ucos_idx = 1L,
    variant_coord = TRUE
  ))

  expect_equal(plot_input$cos[["ucos1:y2"]], c(200, 300))
  expect_equal(plot_input$cos_hits[["ucos1:y2"]], 200)
  expect_true(all(plot_input$cos[["ucos1:y2"]] %in% plot_input$x$pos))
})

test_that("plot_ucos_idx rejects an index outside the available uCoS", {
  expect_error(
    suppressWarnings(get_input_plot(make_coordinate_ucos_result(),
                                   plot_ucos = TRUE, plot_ucos_idx = 2L)),
    "Please check plot_ucos_idx!"
  )
})

test_that("plot_all_outcome draws every trait when both CoS and uCoS are absent", {
  ss <- data.frame(variant = paste0("chr1:", 100 * seq_len(100), ":A:G"),
                   z = seq(0.1, 0.5, length.out = 100), n = 1000)
  expect_warning(fit <- colocboost(sumstat = list(ss, ss), output_level = 2), "Without LD")
  expect_null(fit$cos_details)
  expect_null(fit$ucos_details)

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  panels <- 0L
  old_hook <- getHook("plot.new")
  setHook("plot.new", function() panels <<- panels + 1L, action = "replace")
  on.exit(setHook("plot.new", old_hook, action = "replace"), add = TRUE)
  expect_warning(colocboost_plot(fit, plot_all_outcome = TRUE), "No colocalized effects")
  expect_equal(panels, 2L)
})

test_that("missing BP coordinates report the first five names and use variant indices", {
  ss <- data.frame(variant = paste0("rs", seq_len(100)), z = 0, n = 1000)
  ss$z[10] <- 9
  expect_warning(fit <- colocboost(sumstat = list(ss, ss)), "Without LD")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_message(
    colocboost_plot(fit),
    paste0("Base-pair coordinates were not detected for all variables. ",
           "First five variable names: rs1, rs2, rs3, rs4, rs5. Plotting variants by index."),
    fixed = TRUE
  )
  input <- suppressMessages(get_input_plot(fit, variant_coord = TRUE))
  expect_equal(input$x$pos, seq_len(100))
  expect_equal(input$cos[[1]], 10)
})
