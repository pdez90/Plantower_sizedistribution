# Tables, number formats and the chart module. Shiny loads every file in R/ by itself.
read_table <- function(name) read.csv(file.path("data", paste0(name, ".csv")), check.names = FALSE)
TAB <- sapply(sub("[.]csv$", "", list.files("data", "[.]csv$")), read_table, simplify = FALSE)

minus <- function(x) gsub("-", "\u2212", x, fixed = TRUE)
num <- function(x, d = 1) minus(formatC(x, digits = d, format = "f"))
pct <- function(x, d = 0) paste0(num(100 * x, d), "%")
signed <- function(x, d = 1) ifelse(round(x, d) > 0, paste0("+", num(x, d)), num(abs(x) * sign(round(x, d)), d))
span <- function(x, f = num, ...) paste(f(min(x), ...), "to", f(max(x), ...))
word <- function(n) { w <- c("one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten", "eleven", "twelve"); if (n %in% seq_along(w)) w[n] else as.character(n) }
Word <- function(n) { w <- word(n); paste0(toupper(substr(w, 1, 1)), substring(w, 2)) }
pick <- function(d, ...) { a <- list(...); for (k in names(a)) d <- d[d[[k]] %in% a[[k]], ]; d }
round_half <- function(x) formatC(round(2 * x) / 2, format = "fg")
one_value <- function(d, column, ...) { x <- pick(d, ...)[[column]]; if (length(x) != 1) stop("Expected one value of ", column, ", found ", length(x)); x }

UNIT <- "\u00b5g/m\u00b3"; UM <- "\u00b5m"
PM <- HTML("PM<sub>2.5</sub>")

# Paragraphs and list items without the spaces that htmltools puts between their parts
join_parts <- function(...) { x <- list(...); x <- x[!vapply(x, is.null, NA)]; HTML(paste0(vapply(x, function(v) if (is.character(v) && !inherits(v, "html")) paste(htmltools::htmlEscape(v), collapse = " ") else as.character(v), ""), collapse = "")) }
p <- function(..., class = NULL) tags$p(class = class, join_parts(...))
li <- function(...) tags$li(join_parts(...))

# Mark for tables whose results are still under review (data/status.csv)
preliminary <- function(tables) any(TAB$status$state[TAB$status$table %in% tables] == "preliminary")
state_mark <- function(tables) if (preliminary(tables)) span_mark("Preliminary results", "These results are still under review. See Methods, data and limitations.")
span_mark <- function(text, title) tags$span(class = "mark-change", title = title, text)

# Chart module: a plot with a hover box, a note, and the same numbers as a table
chart_ui <- function(id, title, subtitle = NULL, tables = NULL, height = "360px", click = FALSE, note = NULL, table_note = NULL) {
  ns <- NS(id)
  div(class = "chart",
    div(class = "chart-head", h3(title, state_mark(tables)), if (!is.null(subtitle)) p(class = "chart-sub", subtitle)),
    div(class = "chart-body",
      plotOutput(ns("plot"), height = height, hover = hoverOpts(ns("hover"), delay = 60, delayType = "throttle", nullOutside = TRUE), click = if (click) ns("click")),
      uiOutput(ns("tip"))),
    if (!is.null(note)) p(class = "chart-note", note),
    tags$details(class = "chart-table", tags$summary("Show the numbers"), div(class = "table-wrap", tableOutput(ns("table"))), if (!is.null(table_note)) p(class = "chart-note", table_note)))
}
# make(narrow): list(plot, points = data frame with x, y and tip). table(): data frame shown to the reader. alt(): text for screen readers
chart_server <- function(id, make, table, alt) moduleServer(id, function(input, output, session) {
  width <- reactive({ w <- session$clientData[[paste0("output_", session$ns("plot"), "_width")]]; if (is.null(w)) 800 else w })
  narrow <- reactive(width() < 450)
  made <- reactive(make(narrow()))
  output$plot <- renderPlot(made()$plot, res = 96, alt = reactive(alt()))
  output$tip <- renderUI({
    h <- input$hover; if (is.null(h)) return(NULL)
    q <- nearPoints(made()$points, h, xvar = "x", yvar = "y", panelvar1 = NULL, threshold = 30, maxpoints = 1); if (!nrow(q)) return(NULL)
    left <- h$coords_css$x; right_half <- left > width() / 2
    div(class = "tip", style = paste0(if (right_half) paste0("right:", round(width() - left + 14), "px;") else paste0("left:", round(left + 14), "px;"), "top:", round(max(0, h$coords_css$y - 20)), "px;"), HTML(q$tip))
  })
  output$table <- renderTable({ d <- table(); names(d) <- sub("(um)", "(&micro;m)", names(d), fixed = TRUE); d }, striped = FALSE, hover = FALSE, na = "", spacing = "s", sanitize.colnames.function = identity)
  reactive({ req(input$click); q <- nearPoints(made()$points, input$click, xvar = "x", yvar = "y", threshold = 30, maxpoints = 1); req(nrow(q) == 1); q })
})
tip_html <- function(head, ...) { rows <- list(...); paste0("<strong>", head, "</strong>", do.call(paste0, lapply(names(rows), function(k) paste0("<br>", k, ": ", rows[[k]])))) }
