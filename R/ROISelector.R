#' Launch an Interactive ROI Annotation App for SpatialExperiment
#'
#' This function opens a Shiny app to allow users to manually annotate Regions
#' of Interest (ROIs)
#' on spatial transcriptomics or metabolomics data stored in a
#' SpatialExperiment. Users can interactively
#' select regions using lasso selection, assign custom names to each ROI, and
#' save the results as
#' binary (0/1) columns in colData.
#'
#' @param object A SpatialExperiment with spatial coordinates and metadata.
#' @param sampleId The sample to select regions from; required for multiple
#'   samples.
#' @param launch Launch the app interactively (default = `TRUE`); `FALSE`
#'   returns the Shiny app object for embedding or testing. Calling
#'   `selectROIs(launch = TRUE)` in a non-interactive session raises an error.
#'
#' @return A SpatialExperiment with ROI columns (1 = selected, 0 = unselected
#'   within sample, NA = other samples), or a Shiny app if launch is FALSE.
#'
#' @details
#' The app includes options to:
#' \itemize{
#'   \item Choose a metadata column to display.
#'   \item Adjust the spot size for display.
#'   \item Use lasso to select spots and name each ROI.
#'   \item Save each ROI to colData without overwriting existing columns.
#'   \item Return the final SpatialExperiment upon clicking "Finish".
#' }
#'
#' Selection uses the exact points returned by plotly's lasso tool.
#'
#' @examples
#' data(spamtp_example)
#' spe <- spamtp_example$experiment
#' if (requireNamespace("shiny", quietly = TRUE) &&
#'     requireNamespace("plotly", quietly = TRUE)) {
#'     app <- selectROIs(spe, launch = FALSE)
#'     if (interactive()) shiny::runApp(app)
#' }
#' @export
selectROIs <- function(object, sampleId = NULL, launch = TRUE) {
    if (!is.logical(launch) || length(launch) != 1L || is.na(launch)) {
        stop("launch must be TRUE or FALSE.", call. = FALSE)
    }
    if (isTRUE(launch) && !interactive()) {
        stop(
            "selectROIs(launch = TRUE) requires an interactive R session; ",
            "set launch = FALSE to return the Shiny app object.",
            call. = FALSE
        )
    }
    .requireSuggested("shiny")
    .requireSuggested("plotly")
    object <- .nativeSpatialObject(object)
    coords <- .nativeCoordinates(object)
    if (is.null(sampleId)) {
        if (length(unique(coords$sample_id)) != 1L) {
            stop(
                "Choose sampleId for ROI selection on multiple samples.",
                call. = FALSE
            )
        }
        sampleId <- unique(coords$sample_id)
    }
    if (length(sampleId) != 1L || !sampleId %in% coords$sample_id) {
        stop("sampleId must identify one sample in colData.", call. = FALSE)
    }
    selected <- which(coords$sample_id == sampleId)
    coords <- coords[selected, , drop = FALSE]
    meta_cols <- colnames(.cellMetadata(object))

    app <- shiny::shinyApp(
        ui = shiny::fluidPage(
            shiny::titlePanel("Select Regions of Interest"),
            shiny::sidebarLayout(
                shiny::sidebarPanel(
                    shiny::selectInput(
                        "meta_col",
                        "Select Metadata Column to Plot",
                        choices = meta_cols
                    ),
                    shiny::radioButtons("plot_type", "Plot Type",
                        choices = c(
                            "Feature (Continuous)" = "feature",
                            "Categorical" = "categorical"
                        )
                    ),
                    shiny::sliderInput(
                        "pt_size",
                        "Spot Size",
                        min = 1,
                        max = 20,
                        value = 5
                    ),
                    shiny::textInput("roi_name", "Name for ROI", value = "ROI_1"),
                    shiny::actionButton("save_roi", "Save ROI"),
                    shiny::actionButton("reset_roi", "Reset ROI Selection"),
                    shiny::actionButton("done", "Finish & Return Object"),
                    shiny::verbatimTextOutput("status")
                ),
                shiny::mainPanel(
                    plotly::plotlyOutput("spatial_plot", height = "600px")
                )
            )
        ),
        server = function(input, output, session) {
            rv <- shiny::reactiveVal(object)
            roi_mask <- shiny::reactiveVal(rep(0, nrow(coords)))

            output$spatial_plot <- plotly::renderPlotly({
                meta_col <- input$meta_col
                plot_type <- input$plot_type
                meta_data <- .cellMetadata(rv())[[meta_col]][selected]
                spot_size <- input$pt_size

                plotly::plot_ly() %>%
                    plotly::add_trace(
                        x = coords$x,
                        y = coords$y,
                        type = "scattergl",
                        mode = "markers",
                        marker = if (plot_type == "feature") {
                            list(
                                color = meta_data,
                                colorscale = "Viridis",
                                showscale = TRUE,
                                size = spot_size
                            )
                        } else {
                            list(
                                color = as.factor(meta_data),
                                showscale = FALSE,
                                size = spot_size
                            )
                        },
                        text = rownames(coords),
                        hoverinfo = "text"
                    ) %>%
                    plotly::layout(
                        title = paste("Spatial Plot:", meta_col),
                        xaxis = list(title = "X Coordinate"),
                        yaxis = list(title = "Y Coordinate"),
                        dragmode = "lasso"
                    )
            })

            shiny::observeEvent(plotly::event_data("plotly_selected"), {
                sel_data <- plotly::event_data("plotly_selected")
                if (!is.null(sel_data)) {
                    sel_points <- sel_data$pointNumber + 1
                    sel_points <- sel_points[sel_points >= 1L & sel_points <= nrow(coords)]
                    if (length(sel_points)) {
                        new_mask <- roi_mask()
                        new_mask[sel_points] <- 1
                        roi_mask(new_mask)
                        output$status <- shiny::renderText("Points selected for ROI.")
                    } else {
                        shiny::showNotification(
                            "Select at least one point",
                            type = "warning"
                        )
                    }
                }
            })

            shiny::observeEvent(input$save_roi, {
                name <- input$roi_name
                if (name == "") {
                    shiny::showNotification(
                        "Please enter a name for the ROI.",
                        type = "error"
                    )
                    return()
                }

                updated <- rv()
                if (name %in% colnames(SummarizedExperiment::colData(updated))) {
                    shiny::showNotification("Choose a new column name; existing metadata is preserved.",
                        type = "error"
                    )
                    return()
                }
                value <- rep(NA_integer_, ncol(updated))
                value[selected] <- roi_mask()
                SummarizedExperiment::colData(updated)[[name]] <- value
                rv(updated)
                roi_mask(rep(0, nrow(coords)))
                output$status <- shiny::renderText(paste0("Saved ROI to metadata column: ", name))
            })

            shiny::observeEvent(input$reset_roi, {
                roi_mask(rep(0, nrow(coords)))
                output$status <- shiny::renderText("ROI selection reset.")
            })

            shiny::observeEvent(input$done, {
                shiny::stopApp(rv())
            })
        }
    )
    if (launch) shiny::runApp(app) else app
}
