#' Interactive orbital viewer
#'
#' A Shiny gadget for exploring the orbitals of a mean-field result: choose
#' the orbital (and spin), the isovalue and the molecule representation.
#' Orbital grids are computed once and cached. The isovalue slider changes
#' the surfaces in place (`NGLVieweR::updateRepresentation()`), keeping the
#' view. "Done" returns the current widget. Needs 'shiny' and 'RPySCF'.
#'
#' @param mf A converged PySCF mean-field object or a [molden_load()]
#'   result.
#' @param n Number of orbitals below the HOMO and above the LUMO to offer.
#' @param isolevel Initial isovalue.
#' @param nx Grid points per axis.
#' @param viewer Where to show the gadget, e.g. `shiny::paneViewer()`,
#'   `shiny::dialogViewer("Orbitals")` or `shiny::browserViewer()`.
#' @return The NGLVieweR widget shown when "Done" is pressed (invisibly).
#' @examples
#' \dontrun{
#' orbitalGadget(mf)
#' }
#' @export
orbitalGadget <- function(mf, n = 4, isolevel = 0.05, nx = 50,
                          viewer = shiny::paneViewer()) {
  if (!requireNamespace("shiny", quietly = TRUE)) {
    stop("orbitalGadget() needs the 'shiny' package.", call. = FALSE)
  }
  app <- .orbital_app(mf, n = n, isolevel = isolevel, nx = nx)
  invisible(shiny::runGadget(app$ui, app$server, viewer = viewer))
}

.orbital_choices <- function(mf, n) {
  tab <- mo_table(mf)
  k <- suppressWarnings(as.integer(sub("^(HOMO|LUMO)[-+]?", "", tab$label)))
  k[is.na(k)] <- 0L
  tab <- tab[k <= n, , drop = FALSE]
  tab <- tab[order(tab$spin, -tab$energy), ]
  lab <- sprintf("%s%s (%d, %.3f eV)", ifelse(tab$spin == "both", "", paste0(tab$spin, " ")),
                 tab$label, tab$orbital, tab$energy_ev)
  stats::setNames(paste(tab$spin, tab$orbital, sep = ":"), lab)
}

.orbital_app <- function(mf, n = 4, isolevel = 0.05, nx = 50) {
  choices <- .orbital_choices(mf, n)
  homo <- choices[grepl("HOMO \\(", names(choices))][1]
  cache <- new.env()
  cube_for <- function(key) {
    if (is.null(cache[[key]])) {
      parts <- strsplit(key, ":")[[1]]
      spin <- if (parts[1] == "beta") "beta" else "alpha"
      cache[[key]] <- orbital_cube(mf, as.integer(parts[2]), spin = spin,
                                   nx = nx, ny = nx, nz = nx)
    }
    cache[[key]]
  }
  current <- NULL
  ui <- shiny::fluidPage(
    shiny::titlePanel("Orbitals"),
    shiny::sidebarLayout(
      shiny::sidebarPanel(
        shiny::selectInput("orbital", "Orbital", choices, selected = homo),
        shiny::sliderInput("isolevel", "Isovalue", min = 0.005, max = 0.2,
                           value = isolevel, step = 0.005),
        shiny::selectInput("representation", "Molecule",
                           c("ball+stick", "licorice", "spacefill", "line")),
        shiny::actionButton("done", "Done", class = "btn-primary"),
        width = 3),
      shiny::mainPanel(NGLVieweR::NGLVieweROutput("viewer", height = "600px"),
                       width = 9)))
  server <- function(input, output, session) {
    output$viewer <- NGLVieweR::renderNGLVieweR({
      w <- NGLVieweR_mole(mf, representation = input$representation) |>
        addCube(cube_for(input$orbital), isolevel = shiny::isolate(input$isolevel),
                name = "orbital", digits = 4) |>
        NGLVieweR::stageParameters(backgroundColor = "white")
      current <<- w
      w
    })
    shiny::observeEvent(input$isolevel, {
      NGLVieweR::updateRepresentation(NGLVieweR::NGLVieweR_proxy("viewer"),
                                      "orbital", param = list(isolevel = input$isolevel))
      if (!is.null(current)) {
        acts <- current$x$ouroboros$actions
        for (i in seq_along(acts)) {
          for (j in seq_along(acts[[i]]$representations)) {
            acts[[i]]$representations[[j]]$param$isolevel <- input$isolevel
          }
        }
        current$x$ouroboros$actions <<- acts
      }
    }, ignoreInit = TRUE)
    shiny::observeEvent(input$done, shiny::stopApp(current))
  }
  list(ui = ui, server = server, choices = choices, cube_for = cube_for)
}
