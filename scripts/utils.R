library(yaml)
library(cli)
library(svglite)
library(ggplot2)
library(pdftools)
library(glue)

conifg <- read_yaml("config.yaml")
output_dir <- conifg$paths$output_path

select_it <- function(data) {
  choices <- NULL
  if (is.data.frame(data) || is.matrix(data)) {
    choices <- colnames(data)
  } else if (is.character(data)) {
    choices <- sort(unique(data))
  }

  cli_h1("Variable Selection")
  cli_alert_info("Please enter the variable name you wish to select.")
  cli_alert_info("Press {.kbd q} to abort the operation.")

  repeat {
    input <- readline(prompt = "Select variable: ")
    if (tolower(input) == "q") {
      cli_abort("Operation cancelled by user.")
    }

    if (input %in% choices) {
      cli_alert_success("Variable locked: {.val {input}}")
      cat("\n")
      return(input)
    }

    matches <- grep(input, choices, value = TRUE, ignore.case = TRUE)
    if (length(matches) > 0) {
      cli_alert_warning("Exact match not found. Did you mean one of these?")
      pick <- menu(c(cli::col_cyan(matches), cli::col_red("Re-enter name")))
      if (pick > 0 && pick <= length(matches)) {
        res <- matches[pick]
        cli::cli_alert_success("Variable locked: {.val {res}}")
        cat("\n")
        return(res)
      }
    } else {
      cli_alert_danger("Error: Variable {.val {input}} does not exist! Please check your spelling.")
    }
  }
}

save_plot <- function(plot, fullname, dir = output_dir, width = 8, height = 6, units = "in") {
  if (!dir.exists(dir)) {
    cli_alert_info("Directory {.path {dir}} does not exist. Creating it...")
    dir.create(dir, recursive = TRUE)
  }
  filename <- tools::file_path_sans_ext(fullname)
  ext = tools::file_ext(fullname)
  if (ext == "") ext <- "pdf"

  filepath <- file.path(dir, filename)
  prompt_msg <- cli::format_inline("Do you want to save the plot to {.path {filepath}.{ext}}? [Y/n]: ")
  ans <- readline(prompt = prompt_msg)

  if (ans == "" || tolower(ans) == "y") {
    tryCatch(
      {
        if (ext == "svg") {
          svglite::svglite(file = glue("{filepath}.svg"), width = width, height = height)
        } else if (ext == "pdf") {
          # cairo_pdf(file = glue("{filepath}.pdf"), width = width, height = height, antialias = "subpixel")
          ggsave(
            filename = glue("{filepath}.pdf"), 
            plot = plot, 
            width = width, 
            height = height, 
            units = units,
            device = cairo_pdf
          )
        }
        print(plot)
        dev.off()
        if (ext == "pdf") {
          suppressWarnings(
            pdf_convert(
              pdf = glue("{filepath}.pdf"), 
              format = "png", 
              filenames = glue("{filepath}.png"), 
              dpi = 600,
              verbose = FALSE
            )
          )
        }
        cli_alert_success("Plot successfully saved to {.path {filepath}.{ext}}")

      },
      error = function(e) {
        cli_alert_danger("Failed to save plot: {.val {e$message}}")
      }
    )
  } else {
    cli_alert_warning("Skipped saving plot to {.path {fullname}}")
  }
}
