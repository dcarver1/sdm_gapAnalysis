#' Curation app
#'
#' A local Shiny app for reviewing one taxon's points on a map. Select points
#' by clicking or by drawing a polygon or rectangle, then remove, restore or
#' reassign them. Removed points leave the map (a checkbox brings them back to
#' undo a removal); reassigned points move to the other taxon's map. Each decision is appended to the project's `curation.csv`
#' with the curator's name, the date and a reason; rerun the pipeline to apply
#' them to the occurrence table.
#'
#' Launch from the repo root:
#' `Rscript -e 'shiny::runApp("apps/curation", launch.browser = TRUE)'`
#' @name curation_app
NULL

# Common reasons offered in the app; "Other" opens a free-text box.
curation_reasons <- c(
  "Out of native range",
  "Cultivated or planted",
  "Misidentified",
  "Coordinates wrong or too imprecise",
  "Verified wild occurrence"
)

curation_colors <- c(
  "Kept, reference (H)" = "#92c5de", "Kept, germplasm (G)" = "#0571b0",
  "Restored by curator" = "#1a9850", "Excluded by checks" = "#bdbdbd",
  "Removed by curator" = "#d73027"
)

point_class <- function(view) {
  ifelse(view$status == "removed", "Removed by curator",
         ifelse(view$status == "excluded", "Excluded by checks",
                ifelse(view$status == "restored", "Restored by curator",
                       ifelse(view$type == "G", "Kept, germplasm (G)", "Kept, reference (H)"))))
}

record_url <- function(record_id) {
  id <- sub("^[^:]+:", "", record_id)
  ifelse(startsWith(record_id, "gbif:"), paste0("https://www.gbif.org/occurrence/", id),
         ifelse(startsWith(record_id, "genesys:"), paste0("https://www.genesys-pgr.org/a/", id),
                NA_character_))
}

point_label <- function(view) {
  esc <- function(x) htmltools::htmlEscape(ifelse(is.na(x), "", as.character(x)))
  locality <- ifelse(nchar(esc(view$locality)) > 140,
                     paste0(substr(esc(view$locality), 1, 139), "…"), esc(view$locality))
  lapply(paste0(
    "<strong>", esc(view$verbatim_name), "</strong><br/>", esc(view$record_id),
    "<br/><b>Type:</b> ", esc(view$type), " &nbsp; <b>Year:</b> ", esc(view$year),
    "<br/><b>Status:</b> ", esc(view$status),
    ifelse(view$auto_fate == "kept", "", paste0(" (checks: ", esc(view$auto_fate), ")")),
    "<br/><b>Flags:</b> ", esc(view$flags),
    "<br/><b>Locality:</b> ", locality
  ), htmltools::HTML)
}

curation_app_ui <- function(projects) {
  bslib::page_sidebar(
    title = "Occurrence curation",
    sidebar = bslib::sidebar(
      width = 330,
      shiny::selectInput("project", "Project", projects),
      shiny::selectInput("version", "Occurrence table", choices = NULL),
      shiny::selectizeInput("taxon", "Taxon", choices = NULL),
      shiny::checkboxGroupInput(
        "show", "Show",
        choices = c("Kept" = "kept", "Excluded by checks" = "excluded"),
        selected = c("kept", "excluded")
      ),
      shiny::checkboxInput("show_removed", "Show removed points (to undo a removal)", FALSE),
      shiny::checkboxInput("only_unreviewed", "Only points not yet reviewed", FALSE),
      shiny::hr(),
      shiny::textInput("curator", "Curator name"),
      shiny::selectInput("reason_choice", "Reason for the decision",
                         choices = c("Choose a reason" = "", curation_reasons, "Other")),
      shiny::conditionalPanel(
        "input.reason_choice == 'Other'",
        shiny::textInput("reason_other", "Describe the reason")
      ),
      shiny::actionButton("remove", "Remove selected", class = "btn-danger"),
      shiny::actionButton("restore", "Restore selected", class = "btn-success"),
      shiny::selectizeInput("reassign_to", "Reassign selected to", choices = NULL),
      shiny::actionButton("reassign", "Reassign"),
      shiny::actionButton("withdraw", "Withdraw decisions on selected"),
      shiny::actionButton("clear_selection", "Clear selection"),
      shiny::hr(),
      shiny::actionButton("mark_reviewed", "Mark shown points as reviewed", class = "btn-primary"),
      shiny::hr(),
      shiny::textOutput("message")
    ),
    bslib::card(
      bslib::card_header(shiny::textOutput("counts")),
      leaflet::leafletOutput("map", height = "55vh")
    ),
    bslib::card(
      bslib::card_header("Selected records"),
      DT::DTOutput("table")
    )
  )
}

curation_base_map <- function() {
  leaflet::leaflet(options = leaflet::leafletOptions(minZoom = 2, maxZoom = 17)) |>
    leaflet::setView(lng = 0, lat = 20, zoom = 2) |>
    leaflet::addProviderTiles("Esri.WorldGrayCanvas", group = "Light gray") |>
    leaflet::addProviderTiles("Esri.WorldTopoMap", group = "Topography") |>
    leaflet::addProviderTiles("Esri.WorldImagery", group = "Imagery") |>
    leaflet::addLayersControl(baseGroups = c("Light gray", "Topography", "Imagery"),
                              position = "topleft") |>
    leaflet::addLegend(position = "topright", colors = unname(curation_colors),
                       labels = names(curation_colors), opacity = 1) |>
    leaflet::addLegend(position = "topright", colors = "#ffffff; border:3px solid #ff7f00",
                       labels = "Advisory flag (outlier, uncertainty)", opacity = 1) |>
    leaflet.extras::addDrawToolbar(
      singleFeature = TRUE, polylineOptions = FALSE, circleOptions = FALSE,
      markerOptions = FALSE, circleMarkerOptions = FALSE,
      polygonOptions = TRUE, rectangleOptions = TRUE,
      editOptions = leaflet.extras::editToolbarOptions(edit = FALSE)
    ) |>
    # the drawn shape is only a selection tool; drop it once drawn
    htmlwidgets::onRender("
      function(el, x) {
        var inst = HTMLWidgets.getInstance(el);
        var map = (inst && typeof inst.getMap === 'function') ? inst.getMap() : this;
        if (!map || typeof map.on !== 'function') { return; }
        map.on('draw:created', function(e) {
          setTimeout(function() { map.removeLayer(e.layer); }, 0);
        });
      }")
}

curation_app_server <- function(input, output, session) {
  message_text <- shiny::reactiveVal("")
  selected <- shiny::reactiveVal(character(0))
  curation <- shiny::reactiveVal(NULL)
  reviewed <- shiny::reactiveVal(NULL)

  project <- shiny::reactive({
    shiny::req(input$project)
    read_project(input$project)
  })
  shiny::observeEvent(project(), {
    versions <- basename(list.dirs(file.path(data_root(), "occurrence", project()$name),
                                   recursive = FALSE))
    shiny::updateSelectInput(session, "version", choices = rev(sort(versions)))
    curation(read_curation(project()))
    reviewed(read_reviewed(project()))
    selected(character(0))
  })
  occurrence <- shiny::reactive({
    shiny::req(input$version)
    file <- file.path(data_root(), "occurrence", project()$name, input$version, "occurrence.csv")
    shiny::req(file.exists(file))
    occ <- utils::read.csv(file, na.strings = "", encoding = "UTF-8",
                           colClasses = c(flags = "character", concept_id = "character"))
    occ[!is.na(occ$latitude) & !is.na(occ$longitude), ]
  })
  # the index the occurrence table was built with, written beside it
  index <- shiny::reactive({
    shiny::req(input$version)
    file <- file.path(data_root(), "occurrence", project()$name, input$version,
                      "taxonomy_index.csv")
    shiny::validate(shiny::need(file.exists(file),
                                "No occurrence table yet; run the preprocessing first."))
    utils::read.csv(file, colClasses = "character", na.strings = "", encoding = "UTF-8")
  })
  view <- shiny::reactive({
    shiny::req(occurrence(), curation(), reviewed())
    curation_view(occurrence(), curation(), reviewed())
  })

  shiny::observeEvent(occurrence(), {
    concepts <- unique(index()[index()$relationship == "accepted", c("concept_id", "concept_name", "model")])
    n <- table(occurrence()$concept_id)
    concepts <- concepts[concepts$concept_id %in% names(n), ]
    concepts <- concepts[order(!as.logical(concepts$model), concepts$concept_name), ]
    choices <- stats::setNames(
      concepts$concept_id,
      paste0(concepts$concept_name, " (", n[concepts$concept_id], " points)")
    )
    shiny::updateSelectizeInput(session, "taxon", choices = choices, server = TRUE)
    all_concepts <- unique(index()[index()$relationship == "accepted", c("concept_id", "concept_name")])
    shiny::updateSelectizeInput(
      session, "reassign_to", server = TRUE, selected = character(0),
      choices = stats::setNames(all_concepts$concept_id, all_concepts$concept_name)
    )
  })

  taxon_points <- shiny::reactive({
    shiny::req(input$taxon)
    v <- view()
    v[v$concept_effective %in% input$taxon, ]
  })
  shown <- shiny::reactive({
    p <- taxon_points()
    # removed points leave the map so they are not reviewed twice
    group <- ifelse(p$status == "restored", "kept", p$status)
    p <- p[group %in% c(input$show, if (isTRUE(input$show_removed)) "removed"), ]
    if (isTRUE(input$only_unreviewed)) p <- p[p$review_status == "unreviewed", ]
    p
  })

  output$map <- leaflet::renderLeaflet(curation_base_map())

  shiny::observeEvent(shown(), {
    p <- shown()
    proxy <- leaflet::leafletProxy("map") |> leaflet::clearGroup("points")
    if (nrow(p)) {
      proxy |> leaflet::addCircleMarkers(
        lng = p$longitude, lat = p$latitude, layerId = p$record_id, group = "points",
        radius = 5, stroke = TRUE, fillOpacity = 0.9,
        fillColor = unname(curation_colors[point_class(p)]),
        color = ifelse(p$advisory, "#ff7f00", "#4d4d4d"),
        weight = ifelse(p$advisory, 2.5, 1), opacity = 1,
        label = point_label(p)
      )
    }
  })
  # zoom only when the taxon changes, so decisions do not move the map
  shiny::observeEvent(input$taxon, {
    p <- taxon_points()
    selected(character(0))
    if (nrow(p)) {
      leaflet::leafletProxy("map") |>
        leaflet::fitBounds(min(p$longitude), min(p$latitude), max(p$longitude), max(p$latitude),
                           options = list(padding = c(30, 30), maxZoom = 10))
    }
  })
  shiny::observe({
    p <- shown()
    p <- p[p$record_id %in% selected(), ]
    proxy <- leaflet::leafletProxy("map") |> leaflet::clearGroup("selection")
    if (nrow(p)) {
      proxy |> leaflet::addCircleMarkers(
        lng = p$longitude, lat = p$latitude, group = "selection", radius = 11,
        stroke = TRUE, color = "#000000", weight = 2, fillColor = "#ffff33",
        fillOpacity = 0.35, options = leaflet::pathOptions(interactive = FALSE)
      )
    }
  })

  shiny::observeEvent(input$map_marker_click, {
    id <- input$map_marker_click$id
    shiny::req(id)
    selected(if (id %in% selected()) setdiff(selected(), id) else c(selected(), id))
  })
  shiny::observeEvent(input$map_draw_new_feature, {
    p <- shown()
    shiny::req(nrow(p) > 0)
    coords <- input$map_draw_new_feature$geometry$coordinates[[1]]
    polygon <- sf::st_sfc(sf::st_polygon(list(matrix(unlist(coords), ncol = 2, byrow = TRUE))),
                          crs = 4326)
    points <- sf::st_as_sf(p, coords = c("longitude", "latitude"), crs = 4326)
    inside <- suppressMessages(lengths(sf::st_intersects(points, polygon)) > 0)
    selected(union(selected(), p$record_id[inside]))
  })
  shiny::observeEvent(input$clear_selection, selected(character(0)))

  decide <- function(action, concept_id = NA_character_) {
    ids <- intersect(selected(), taxon_points()$record_id)
    curator <- trimws(input$curator)
    reason <- if (identical(input$reason_choice, "Other")) input$reason_other else input$reason_choice
    reason <- trimws(if (is.null(reason)) "" else reason)
    if (!length(ids)) return(message_text("Select points first."))
    if (!nzchar(curator)) return(message_text("Enter your name before recording a decision."))
    if (action != "clear" && !nzchar(reason)) return(message_text("Give a reason for the decision."))
    if (action == "reassign" && (is.na(concept_id) || !nzchar(concept_id))) {
      return(message_text("Choose the taxon to reassign to."))
    }
    append_curation(project(), ids, action, if (nzchar(reason)) reason else NA_character_,
                    curator, concept_id)
    curation(read_curation(project()))
    selected(character(0))
    message_text(paste0(
      length(ids), " record(s): ", action, " recorded in ", curation_file(project()),
      ". Rerun the pipeline to apply."
    ))
  }
  # sign off the points on the map: they are not proposed for review again
  # unless they move to another concept
  shiny::observeEvent(input$mark_reviewed, {
    p <- shown()
    ids <- p$record_id[p$review_status == "unreviewed"]
    curator <- trimws(input$curator)
    if (!nzchar(curator)) return(message_text("Enter your name before marking points as reviewed."))
    if (!length(ids)) return(message_text("No unreviewed points are shown."))
    append_reviewed(project(), ids, input$taxon, curator)
    reviewed(read_reviewed(project()))
    message_text(paste0(length(ids), " point(s) marked as reviewed in ", reviewed_file(project()), "."))
  })
  shiny::observeEvent(input$remove, decide("remove"))
  shiny::observeEvent(input$restore, decide("restore"))
  shiny::observeEvent(input$reassign, decide("reassign", input$reassign_to))
  shiny::observeEvent(input$withdraw, decide("clear"))

  output$message <- shiny::renderText(message_text())
  output$counts <- shiny::renderText({
    p <- taxon_points()
    paste0(
      sum(p$status %in% c("kept", "restored")), " kept (",
      sum(p$status %in% c("kept", "restored") & p$type == "G"), " G), ",
      sum(p$status == "excluded"), " excluded by checks, ",
      sum(p$status == "removed"), " removed by curator, ",
      sum(p$review_status == "unreviewed"), " not yet reviewed, ",
      length(selected()), " selected"
    )
  })
  output$table <- DT::renderDT({
    p <- taxon_points()
    p <- p[p$record_id %in% selected(), ]
    url <- record_url(p$record_id)
    p$record <- ifelse(is.na(url), htmltools::htmlEscape(p$record_id),
                       paste0("<a href='", url, "' target='_blank'>",
                              htmltools::htmlEscape(p$record_id), "</a>"))
    DT::datatable(
      p[c("record", "type", "status", "review_status", "auto_fate", "flags", "verbatim_name", "year",
          "coord_uncertainty_m", "state_province", "locality")],
      escape = -1, rownames = FALSE, selection = "none",
      options = list(pageLength = 10, scrollX = TRUE, dom = "tip")
    )
  })
}

#' @describeIn curation_app Build the app.
#' @param root The repo root. Shiny runs an app from its own folder, so the
#'   working directory is set to `root` while the app runs.
curation_app <- function(root = getwd()) {
  root <- normalizePath(root)
  projects <- basename(list.dirs(file.path(root, "projects"), recursive = FALSE))
  projects <- projects[!startsWith(projects, "_")]
  has_table <- dir.exists(file.path(root, Sys.getenv("SDM_GAP_DATA_ROOT", "data"),
                                    "occurrence", projects))
  projects <- c(projects[has_table], projects[!has_table])
  shiny::shinyApp(
    curation_app_ui(projects), curation_app_server,
    onStart = function() {
      old <- setwd(root)
      shiny::onStop(function() setwd(old))
    }
  )
}
