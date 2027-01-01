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
      )
    ),

    mainPanel(
      h3("Enrichment Summary"),
      tableOutput("summary_table"),

      h3("Gene Counts"),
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

    if (input$direction != "All") {
      data <- data[data$direction == input$direction, , drop = FALSE]
    }

    data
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

    ggplot(
      data,
      aes(
        x = comparison,
        y = mapped_genes,
        fill = direction
      )
    ) +
      geom_col(position = "dodge") +
      labs(
        title = "Mapped Genes Across Comparisons",
        x = "Comparison",
        y = "Mapped Genes"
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
