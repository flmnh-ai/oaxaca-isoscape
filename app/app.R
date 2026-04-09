# ==============================================================================
# Mesoamerican Strontium Isoscape Query Tool
# ==============================================================================
# Shiny app for querying the BART-based 87Sr/86Sr isoscape.
# Click a point on the map or enter coordinates to get:
#   - Posterior predictive distribution of local 87Sr/86Sr
#   - Descriptive statistics (mean, median, IQR, 95% CI)
#   - Histogram with IQR shading
#   - Optional overlay of user-provided sample measurements
#
# Data files (in app/data/):
#   - bart_final.rds       (bundled BART model, ~18 MB)
#   - mexico_predictors.rds (predictor raster stack, ~60 MB)
#   - predictions.rds       (pre-computed prediction surface, ~15 MB)
#
# Run locally:  shiny::runApp("app")
# Deploy:       rsconnect::deployApp("app")
# ==============================================================================

library(shiny)
library(bslib)
library(leaflet)
library(terra)
library(sf)
library(stars)
library(tidymodels)
library(bundle)
library(dbarts)
library(ggplot2)
library(dplyr)
library(tidyr)
library(DT)

source("helpers.R")

# ==============================================================================
# Load model and predictors at startup
# ==============================================================================
message("Loading BART model...")
bart_final <- readRDS("data/bart_final.rds") |> unbundle()

message("Loading predictor rasters...")
mexico_predictors <- readRDS("data/mexico_predictors.rds")[[-4]] # drop sediment

message("Loading pre-computed predictions...")
predictions <- readRDS("data/predictions.rds")

# Projection used by predictor rasters
albers <- "+proj=aea +lon_0=-96 +lat_1=16.5 +lat_2=21.5 +lat_0=19 +datum=WGS84 +units=m +no_defs"

# Convert prediction mean to WGS84 terra rast for leaflet overlay
pred_rast <- rast(predictions[1, , ]) |> project("EPSG:4326")
pred_vals <- values(pred_rast)
pal_domain <- range(pred_vals, na.rm = TRUE)

message("App ready.")

# ==============================================================================
# Helper: run BART inference at a lon/lat point
# ==============================================================================
run_query <- function(lon, lat, seed = 42) {
  pt <- st_sf(
    geometry = st_sfc(st_point(c(lon, lat)), crs = 4326)
  ) |>
    st_transform(crs(mexico_predictors))

  covariates <- terra::extract(mexico_predictors, vect(pt), ID = FALSE)

  if (all(is.na(covariates))) {
    return(list(error = "Location falls outside the model domain (ocean or beyond extent)."))
  }

  site_data <- st_sf(covariates, geometry = st_geometry(pt))
  site_baked <- bake(extract_recipe(bart_final), site_data)

  predict_bart <- getS3method("predict", "bart", envir = asNamespace("dbarts"))
  set.seed(seed)
  ppd_logit <- predict_bart(extract_fit_engine(bart_final), site_baked, type = "ppd")
  ppd <- inverse_logit_transform(ppd_logit)
  ppd_vec <- as.vector(ppd)

  stats <- tibble(
    Statistic = c("Mean", "Median", "Q25 (IQR lower)", "Q75 (IQR upper)",
                  "IQR width", "2.5% quantile", "97.5% quantile", "SD", "N draws"),
    Value = c(
      round(mean(ppd_vec), 6),
      round(median(ppd_vec), 6),
      round(quantile(ppd_vec, 0.25), 6),
      round(quantile(ppd_vec, 0.75), 6),
      round(quantile(ppd_vec, 0.75) - quantile(ppd_vec, 0.25), 6),
      round(quantile(ppd_vec, 0.025), 6),
      round(quantile(ppd_vec, 0.975), 6),
      round(sd(ppd_vec), 6),
      length(ppd_vec)
    )
  )

  list(
    ppd = ppd_vec,
    stats = stats,
    q25 = unname(quantile(ppd_vec, 0.25)),
    q75 = unname(quantile(ppd_vec, 0.75)),
    median = median(ppd_vec),
    lon = lon,
    lat = lat
  )
}

# ==============================================================================
# UI
# ==============================================================================
ui <- page_sidebar(
  title = "Mesoamerican Strontium Isoscape",
  theme = bs_theme(bootswatch = "flatly"),

  sidebar = sidebar(
    width = 350,
    h5("Query Location"),
    p("Click the map or enter coordinates below.", class = "text-muted"),

    radioButtons("coord_type", NULL,
                 choices = c("Lon / Lat" = "lonlat", "UTM" = "utm"),
                 selected = "lonlat", inline = TRUE),

    conditionalPanel(
      condition = "input.coord_type == 'lonlat'",
      layout_columns(
        col_widths = c(6, 6),
        numericInput("lon", "Longitude", value = -96.73, step = 0.01, width = "100%"),
        numericInput("lat", "Latitude", value = 17.07, step = 0.01, width = "100%")
      )
    ),

    conditionalPanel(
      condition = "input.coord_type == 'utm'",
      layout_columns(
        col_widths = c(6, 6),
        numericInput("easting", "Easting (m)", value = NA, step = 100, width = "100%"),
        numericInput("northing", "Northing (m)", value = NA, step = 100, width = "100%")
      ),
      layout_columns(
        col_widths = c(6, 6),
        numericInput("utm_zone", "Zone", value = 14, min = 1, max = 60, width = "100%"),
        selectInput("utm_hemi", "Hemisphere", choices = c("N", "S"),
                    selected = "N", width = "100%")
      )
    ),

    actionButton("query_btn", "Query This Location",
                 class = "btn-primary w-100 mb-3"),

    hr(),

    h5("Sample Measurements"),
    p("Enter measured 87Sr/86Sr values (one per line) to overlay on the posterior.",
      class = "text-muted small"),
    textAreaInput("samples_text", NULL,
                  placeholder = "0.7045\n0.7051\n0.7048\n...",
                  rows = 6, width = "100%"),

    hr(),

    h5("Settings"),
    numericInput("seed", "Random seed", value = 42, width = "100%"),
    numericInput("nbins", "Histogram bins", value = 60, min = 10, max = 200,
                 width = "100%"),

    hr(),
    p(
      class = "text-muted small",
      "Gauthier & Pacheco-For\u00e9s (2025).", br(),
      "BART model: 400 trees, 8 chains \u00d7 500 draws.", br(),
      "Predictions are for bioavailable 87Sr/86Sr."
    )
  ),

  layout_columns(
    col_widths = c(12),
    card(
      card_header("Map"),
      leafletOutput("map", height = "400px")
    )
  ),

  layout_columns(
    col_widths = c(8, 4),
    card(
      card_header(
        class = "d-flex justify-content-between",
        "Posterior Predictive Distribution",
        downloadButton("download_plot", "Save Plot", class = "btn-sm btn-outline-secondary")
      ),
      plotOutput("ppd_plot", height = "350px")
    ),
    card(
      card_header(
        class = "d-flex justify-content-between",
        "Summary Statistics",
        downloadButton("download_csv", "CSV", class = "btn-sm btn-outline-secondary")
      ),
      DTOutput("stats_table")
    )
  )
)


# ==============================================================================
# Server
# ==============================================================================
server <- function(input, output, session) {

  rv <- reactiveValues(
    result = NULL,
    query_marker = NULL
  )

  # -- Leaflet map -------------------------------------------------------------
  output$map <- renderLeaflet({
    pal <- colorNumeric("magma", domain = pal_domain, na.color = "transparent",
                        reverse = TRUE)

    leaflet() |>
      addProviderTiles(providers$CartoDB.Positron, group = "Light") |>
      addProviderTiles(providers$Esri.WorldImagery, group = "Satellite") |>
      addProviderTiles(providers$OpenTopoMap, group = "Terrain") |>
      addRasterImage(pred_rast, colors = pal, opacity = 0.7,
                     group = "Isoscape", project = FALSE) |>
      addLegend(pal = pal, values = pal_domain,
                title = HTML("<sup>87</sup>Sr/<sup>86</sup>Sr"),
                position = "bottomright") |>
      addLayersControl(
        baseGroups = c("Light", "Satellite", "Terrain"),
        overlayGroups = c("Isoscape"),
        position = "topright"
      ) |>
      setView(lng = -96.5, lat = 19, zoom = 6)
  })

  # -- Helper: resolve inputs to lon/lat ---------------------------------------
  get_lonlat <- function() {
    if (input$coord_type == "lonlat") {
      list(lon = input$lon, lat = input$lat)
    } else {
      req(input$easting, input$northing, input$utm_zone)
      epsg <- if (input$utm_hemi == "N") 32600 + input$utm_zone else 32700 + input$utm_zone
      pt <- st_sf(
        geometry = st_sfc(st_point(c(input$easting, input$northing)), crs = epsg)
      ) |> st_transform(4326)
      coords <- st_coordinates(pt)
      list(lon = coords[1, "X"], lat = coords[1, "Y"])
    }
  }

  # -- Map click ---------------------------------------------------------------
  observeEvent(input$map_click, {
    click <- input$map_click

    if (input$coord_type == "lonlat") {
      updateNumericInput(session, "lon", value = round(click$lng, 4))
      updateNumericInput(session, "lat", value = round(click$lat, 4))
    } else {
      epsg <- if (input$utm_hemi == "N") 32600 + input$utm_zone else 32700 + input$utm_zone
      pt <- st_sf(
        geometry = st_sfc(st_point(c(click$lng, click$lat)), crs = 4326)
      ) |> st_transform(epsg)
      coords <- st_coordinates(pt)
      updateNumericInput(session, "easting", value = round(coords[1, "X"]))
      updateNumericInput(session, "northing", value = round(coords[1, "Y"]))
    }

    rv$query_marker <- c(click$lng, click$lat)
    run_inference()
  })

  # -- Query button ------------------------------------------------------------
  observeEvent(input$query_btn, {
    ll <- get_lonlat()
    req(ll$lon, ll$lat)
    rv$query_marker <- c(ll$lon, ll$lat)
    run_inference()
  })

  # -- BART inference ----------------------------------------------------------
  run_inference <- function() {
    lon <- rv$query_marker[1]
    lat <- rv$query_marker[2]

    showNotification("Running BART inference...", type = "message",
                     duration = NULL, id = "inference_notif")

    result <- tryCatch(
      run_query(lon, lat, seed = input$seed),
      error = function(e) list(error = e$message)
    )

    removeNotification("inference_notif")

    if (!is.null(result$error)) {
      showNotification(result$error, type = "error", duration = 5)
      return()
    }

    rv$result <- result

    leafletProxy("map") |>
      clearMarkers() |>
      addMarkers(lng = lon, lat = lat,
                 popup = paste0(
                   "<b>", round(lon, 4), ", ", round(lat, 4), "</b><br>",
                   "Median: ", round(result$median, 5), "<br>",
                   "IQR: ", round(result$q25, 5), " \u2013 ", round(result$q75, 5)
                 ))

    showNotification(
      paste0("Query complete: median = ", round(result$median, 5)),
      type = "message", duration = 3
    )
  }

  # -- Parse sample measurements -----------------------------------------------
  get_samples <- reactive({
    txt <- input$samples_text
    if (is.null(txt) || trimws(txt) == "") return(NULL)

    vals <- txt |>
      strsplit("[\n,;\\s]+") |>
      unlist() |>
      trimws() |>
      (\(x) x[x != ""])() |>
      as.numeric()

    vals <- vals[!is.na(vals)]
    if (length(vals) == 0) return(NULL)

    tibble(Sr = vals, id = seq_along(vals))
  })

  # -- PPD histogram -----------------------------------------------------------
  ppd_plot_obj <- reactive({
    req(rv$result)
    res <- rv$result
    samples <- get_samples()

    ppd_df <- tibble(Sr = res$ppd)

    p <- ggplot(ppd_df, aes(x = Sr)) +
      annotate("rect",
               xmin = res$q25, xmax = res$q75,
               ymin = -Inf, ymax = Inf,
               alpha = 0.2, fill = "steelblue") +
      geom_histogram(aes(y = after_stat(density)),
                     bins = input$nbins,
                     fill = "grey65", color = "white", linewidth = 0.2) +
      geom_vline(xintercept = res$median, linetype = "dashed",
                 linewidth = 0.8, color = "steelblue") +
      annotate("label",
               x = res$median, y = Inf, vjust = 1.5, hjust = -0.05,
               label = paste0("median = ", round(res$median, 5)),
               color = "steelblue", size = 3.5, fill = "white",
               label.size = 0) +
      annotate("label",
               x = res$q75, y = Inf, vjust = 3, hjust = -0.05,
               label = paste0("IQR: ", round(res$q25, 5),
                              " \u2013 ", round(res$q75, 5)),
               color = "steelblue", size = 3, fontface = "italic",
               fill = "white", label.size = 0) +
      labs(
        x = expression(""^"87" * "Sr/" * ""^"86" * "Sr"),
        y = "Density",
        title = paste0("Predicted Local ", "\u2078\u2077", "Sr/",
                       "\u2078\u2076", "Sr at ",
                       round(res$lon, 3), ", ", round(res$lat, 3)),
        subtitle = paste0("Posterior predictive distribution (",
                          format(length(res$ppd), big.mark = ","),
                          " draws) \u2014 blue shading = IQR")
      ) +
      theme_bw(base_size = 13) +
      theme(plot.title = element_text(face = "bold", size = 14))

    if (!is.null(samples)) {
      p <- p +
        geom_vline(data = samples, aes(xintercept = Sr),
                   color = "firebrick", linewidth = 0.5, alpha = 0.7) +
        geom_point(data = samples, aes(x = Sr, y = 0),
                   color = "firebrick", size = 3, shape = 17) +
        annotate("label",
                 x = max(samples$Sr), y = Inf, vjust = 4.5, hjust = 1,
                 label = paste0("measured samples (n=", nrow(samples), ")"),
                 color = "firebrick", size = 3, fontface = "italic",
                 fill = "white", label.size = 0)
    }

    p
  })

  output$ppd_plot <- renderPlot({
    ppd_plot_obj()
  }, res = 96)

  # -- Stats table -------------------------------------------------------------
  output$stats_table <- renderDT({
    req(rv$result)
    datatable(rv$result$stats,
              options = list(dom = "t", paging = FALSE, searching = FALSE),
              rownames = FALSE) |>
      formatStyle("Statistic", fontWeight = "bold")
  })

  # -- Downloads ---------------------------------------------------------------
  output$download_plot <- downloadHandler(
    filename = function() {
      paste0("isoscape_query_",
             round(rv$result$lon, 2), "_",
             round(rv$result$lat, 2), ".png")
    },
    content = function(file) {
      ggsave(file, ppd_plot_obj(), width = 9, height = 5.5,
             dpi = 300, bg = "white")
    }
  )

  output$download_csv <- downloadHandler(
    filename = function() {
      paste0("isoscape_stats_",
             round(rv$result$lon, 2), "_",
             round(rv$result$lat, 2), ".csv")
    },
    content = function(file) {
      write.csv(rv$result$stats, file, row.names = FALSE)
    }
  )
}


# ==============================================================================
# Run
# ==============================================================================
shinyApp(ui, server)
