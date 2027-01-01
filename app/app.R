library(shiny)
library(ggplot2)

working_dir <- normalizePath(
  getwd(),
  winslash = "/",
  mustWork = TRUE
)

root_candidates <- unique(c(
  working_dir,
  dirname(working_dir)
))

project_dir <- root_candidates[
  vapply(
    root_candidates,
    function(path) {
      file.exists(
        file.path(
          path,
          "results",
          "enrichment",
          "enrichment_summary.csv"
        )
      )
    },
    logical(1)
  )
][1]

if (is.na(project_dir)) {
  project_dir <- dirname(working_dir)
}

enrichment_file <- file.path(
  project_dir,
  "results",
  "enrichment",
  "enrichment_summary.csv"
)

ui <- fluidPage(
  titlePanel("RNA-seq Explorer"),

  sidebarLayout(
    sidebarPanel(
      selectInput(
        "direction",
        "Gene direction:",
        choices = c("All", "Upregulated", "Downregulated"),
        selected = "All"
      ),
      selectInput(
        "metric",
        "Plot metric:",
        choices = c(
          "Mapped genes" = "mapped_genes",
          "GO Biological Process terms" = "GO_terms",
          "Reactome pathway terms" = "Reactome_terms"
        ),
        selected = "mapped_genes"
      ),
      selectInput(
        "comparison",
        "Comparison:",
        choices = c("All")
      )
    ),

    mainPanel(
      h3("Enrichment Summary"),
      tableOutput("summary_table"),

      h3("Enrichment overview"),
      plotOutput("count_plot")
    )
  )
)

server <- function(input, output, session) {

  enrichment_data <- reactive({
    validate(
      need(
        file.exists(enrichment_file),
        paste(
          "Enrichment summary not found:",
          enrichment_file
        )
      )
    )

    data <- read.csv(
      enrichment_file,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )

    required_columns <- c(
      "comparison",
      "direction",
      "mapped_genes"
    )

    missing_columns <- setdiff(
      required_columns,
      colnames(data)
    )

    validate(
      need(
        length(missing_columns) == 0,
        paste(
          "Enrichment summary is missing required columns:",
          paste(missing_columns, collapse = ", ")
        )
      )
    )

    data$mapped_genes <- suppressWarnings(
      as.numeric(data$mapped_genes)
    )

    validate(
      need(
        !all(is.na(data$mapped_genes)),
        "The mapped_genes column contains no numeric values."
      )
    )

    numeric_columns <- c(
      "mapped_genes",
      "GO_terms",
      "Reactome_terms"
    )

    for (column in intersect(numeric_columns, names(data))) {
      data[[column]] <- suppressWarnings(as.numeric(data[[column]]))
    }

    if (input$direction != "All") {
      data <- data[data$direction == input$direction, , drop = FALSE]
    }

    if (input$comparison != "All") {
      data <- data[data$comparison == input$comparison, , drop = FALSE]
    }

    data
  })

  observe({
    validate(
      need(
        file.exists(enrichment_file),
        "Enrichment summary is not available."
      )
    )

    all_data <- read.csv(
      enrichment_file,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )

    validate(
      need(
        "comparison" %in% names(all_data),
        "The enrichment summary is missing the comparison column."
      )
    )

    choices <- c(
      "All",
      sort(unique(all_data$comparison))
    )

    selected <- isolate(input$comparison)
    if (is.null(selected) || !selected %in% choices) {
      selected <- "All"
    }

    updateSelectInput(
      session,
      "comparison",
      choices = choices,
      selected = selected
    )
  })

  output$summary_table <- renderTable({
    enrichment_data()
  })

  output$count_plot <- renderPlot({
    data <- enrichment_data()

    validate(
      need(
        nrow(data) > 0,
        "No results available for this selection."
      )
    )

    metric <- input$metric
    validate(
      need(
        metric %in% names(data),
        paste("The selected metric is unavailable:", metric)
      )
    )

    validate(
      need(
        !all(is.na(data[[metric]])),
        "The selected metric contains no numeric values."
      )
    )

    data$plot_value <- data[[metric]]

    ggplot(
      data,
      aes(
        x = comparison,
        y = plot_value,
        fill = direction
      )
    ) +
      geom_col(position = "dodge") +
      labs(
        title = "Enrichment results across comparisons",
        x = "Comparison",
        y = switch(
          metric,
          mapped_genes = "Mapped genes",
          GO_terms = "GO Biological Process terms",
          Reactome_terms = "Reactome pathway terms"
        )
      ) +
      theme_minimal() +
      theme(
        axis.text.x = element_text(
          angle = 45,
          hjust = 1
        )
      )
  })
}

shinyApp(ui = ui, server = server)
