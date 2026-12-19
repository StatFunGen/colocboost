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

test_that("coordinate plots retain the variant indices of appended uCoS", {
  plot_input <- suppressWarnings(get_input_plot(
    make_coordinate_ucos_result(),
    plot_ucos = TRUE,
    plot_ucos_idx = 1L,
    variant_coord = TRUE
  ))

  idx <- plot_input$cos[["ucos1:y2"]]
  expect_equal(idx, c(2L, 3L))
  expect_equal(plot_input$x$pos[idx], c(200, 300))
  expect_equal(plot_input$x$pos[plot_input$cos_hits[["ucos1:y2"]]], 200)
})

test_that("markers and highlights use the original variant index even at a shared BP", {
  ss <- data.frame(variant = paste0("chr1:", 100000 + seq_len(100), ":A:G"), z = 0, n = 1000)
  ss$variant[9] <- "chr1:100010:A:T"
  ss$z[9:10] <- c(1, 8)
  expect_warning(fit <- colocboost(sumstat = list(ss, ss)), "Without LD")
  expect_equal(unname(unlist(fit$cos_details$cos$cos_index)), 10)

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  # Record only the marker calls made by this local copy of the plot function.
  draw <- colocboost_plot
  marks <- lines <- NULL
  environment(draw) <- list2env(list(
    points = function(x, y, ...) marks <<- rbind(marks, cbind(x, y)),
    abline = function(v, ...) lines <<- c(lines, v)
  ), parent = environment(draw))
  draw(fit, y = "z_original", outcome_idx = 1, grange = 5:15, show_top_variables = TRUE,
       add_highlight = TRUE, add_highlight_idx = 10)
  expect_equal(lines, 100010)
  expect_equal(marks, cbind(x = c(100010, 100010), y = c(8, 8)))

  marks <- NULL
  draw(fit, y = "z_original", outcome_idx = 1, grange = 5:15, add_highlight = TRUE,
       add_highlight_idx = c(9, 10), add_highlight_style = "star")
  expect_equal(marks, cbind(x = rep(100010, 3), y = c(8, 1, 8)))

  lines <- NULL
  draw(fit, outcome_idx = 1, variant_coord = FALSE, add_highlight = TRUE, add_highlight_idx = 10)
  expect_equal(lines, 10)

  u <- make_coordinate_ucos_result()
  u$data_info$variables[1] <- "chr1:200:A:T"
  marks <- lines <- NULL
  expect_warning(draw(u, y = "z_original", plot_ucos = TRUE, plot_all_outcome = TRUE,
                      show_cos_to_uncoloc = TRUE, add_highlight = TRUE, add_highlight_idx = 2),
                 "No colocalized effects")
  expect_equal(marks, cbind(x = c(200, 300, 200, 300), y = c(0.2, 0.3, 0.3, 0.2)))
  expect_equal(lines, c(200, 200))
})

test_that("zoomed labels follow grange and only trait panels follow focal ordering", {
  ss <- data.frame(variant = paste0("chr1:", 100000 + seq_len(100), ":A:G"), z = 0, n = 1000)
  ss$z[10] <- 8
  expect_warning(fit <- colocboost(sumstat = list(ss, ss), outcome_names = c("A", "B"),
                                  focal_outcome_idx = 2), "Without LD")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  draw <- colocboost_plot
  ids <- panels <- NULL
  environment(draw) <- list2env(list(
    text = function(x, y, labels, ...) ids <<- labels,
    mtext = function(text, ...) panels <<- c(panels, text)
  ), parent = environment(draw))
  draw(fit, grange = 12:8, show_variable = TRUE, outcome_idx = 1)
  expect_equal(ids, ss$variant[12:8])
  expect_no_error(draw(fit, y = "vcp", plot_all_outcome = TRUE))
  panels <- NULL
  draw(fit, y = "cos_vcp", plot_all_outcome = TRUE)
  expect_equal(panels, c("B", "A"))
  panels <- NULL
  draw(fit, outcome_names = c("LOAD", "AD"), plot_all_outcome = TRUE)
  expect_equal(panels, c("AD", "LOAD"))
  panels <- NULL
  draw(fit, outcome_names = c("LOAD", "AD (2026)"))
  expect_equal(panels, c("AD (2026)", "LOAD"))
})

test_that("chrX coordinates and multiple CoS overlays retain their event indices", {
  a <- data.frame(variant = paste0("chrX:", seq_len(100), ":A:G"), z = 0, n = 1000)
  b <- a
  a$z[10] <- b$z[50] <- 9
  expect_warning(fit <- colocboost(sumstat = list(a, a, b, b), pvalue_cutoff = NULL), "Without LD")
  expect_no_warning(coords <- get_input_plot(fit, variant_coord = TRUE))
  expect_equal(coords$x$chrom[1], "X")
  expect_equal(coords$x$pos, 1:100)
  overlay <- get_input_plot(fit, show_cos_to_uncoloc = TRUE, show_cos_to_uncoloc_idx = 2:1,
                            show_cos_to_uncoloc_outcome = c(1L, 3L))$uncoloc
  expect_equal(overlay$cos_idx_to_uncoloc, 2:1)
  expect_equal(unname(overlay$outcome_to_uncoloc), list(1L, 3L))
  expect_equal(overlay$cos_to_uncoloc, coords$cos[2:1])
  expect_equal(overlay$cos_uncoloc_texts, rep("Uncolocalized effect (CoS)", 2))
  expect_null(get_input_plot(fit, show_cos_to_uncoloc = TRUE, show_cos_to_uncoloc_idx = 1L,
                             show_cos_to_uncoloc_outcome = 1:2)$uncoloc)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_warning(colocboost_plot(fit, show_cos_to_uncoloc = TRUE, show_cos_to_uncoloc_idx = 1:2))
  expect_warning(colocboost_plot(fit, show_cos_to_uncoloc = TRUE, show_cos_to_uncoloc_idx = c(1, 3)),
                 "only 2 CoS")
})

test_that("plot_ucos_idx rejects an index outside the available uCoS", {
  expect_error(
    suppressWarnings(get_input_plot(make_coordinate_ucos_result(),
                                   plot_ucos = TRUE, plot_ucos_idx = 2L)),
    "Please check plot_ucos_idx!"
  )
})

test_that("default and plot_all_outcome plots draw every trait without CoS or uCoS", {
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

  panels <- 0L
  expect_warning(colocboost_plot(fit), "No colocalized effects")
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
