# What a PurpleAir monitor measures, and what it misses. Shiny app for the findings of this repository.
# All numbers come from the small tables in data/ (made by tools/make_data.R). Files in R/ are loaded by Shiny.
library(shiny)
library(bslib)
library(ggplot2)

REPO <- "https://github.com/pdez90/Plantower_sizedistribution"
AUTHORS <- "Dr Priyanka deSouza"; CONTACT <- "priyanka.desouza@ucdenver.edu"      # shown under the title; leave empty to hide

page <- function(...) div(class = "page", ...)
lead <- function(...) p(class = "lead-text", ...)
story <- function(title, ..., to, label) div(class = "story", h2(title), ..., actionLink(to, label, class = "more"))
two <- function(...) layout_columns(col_widths = breakpoints(sm = 12, lg = 6), gap = "2rem", ...)
clear_change <- function(site) V$correct_hi[[site]] < 0
site_choice <- unique(TAB$typical_sizes$site)

ui <- page_navbar(
  title = "PurpleAir and particle size", id = "nav", window_title = "What a PurpleAir monitor measures", lang = "en", fillable = FALSE, navbar_options = navbar_options(theme = "light", bg = "#ffffff"),
  theme = bs_theme(version = 5, primary = "#1757ac", "font-family-base" = "system-ui, -apple-system, 'Segoe UI', Roboto, 'Helvetica Neue', Arial, sans-serif", "body-color" = INK),
  header = tags$head(tags$script(HTML("Shiny.addCustomMessageHandler('top', function(x) { window.scrollTo(0, 0); });")), tags$link(rel = "stylesheet", href = "style.css"), tags$meta(name = "description", content = "How particle size and composition affect PurpleAir PM2.5 readings, at monitoring stations in the United States and the United Kingdom")),
  footer = div(class = "foot", div(class = "page", p("These results have not been peer reviewed. ", if (any(TAB$status$state == "may change")) tagList("Those marked ", span_mark("May still change", ""), " are still being recalculated or checked.")),
    p("This site is not affiliated with PurpleAir, Plantower or the US EPA. ", tags$a(href = REPO, "Code and tables of this site"), ". The analysis code will be added there."))),

  nav_panel("Overview", value = "overview", page(
    h1("What a PurpleAir monitor measures, and what it misses"), if (nzchar(AUTHORS)) p(class = "authors", AUTHORS, if (nzchar(CONTACT)) tagList(" (", tags$a(href = paste0("mailto:", CONTACT), CONTACT, .noWS = "outside"), ")")),
    lead("PurpleAir monitors have made it possible for communities everywhere to follow fine particle pollution (", PM, ") at low cost. They estimate it from the light that particles scatter, which depends on the particles as well as on how much pollution there is. We compared PurpleAir monitors with research instruments at ", word(V$sites), " stations in the United States and the United Kingdom to understand where their errors come from and what helps to correct them."),
    chart_ui("before_after", "A simple correction removes much of the error", paste0("Average difference from the reference monitor, in ", UNIT, " per day"), tables = "corrections_elsewhere", height = "340px",
      note = "The US EPA correction is a single published equation, based on the PurpleAir reading and humidity, that was developed with monitors across the United States."),
    story("Particle size shapes what the sensor reports", p("The sensor responds most strongly to particles around ", num(V$peak, 1), " ", UM, " in diameter and hardly at all to those larger than 2 ", UM, ". When we fitted a physical model of this response at each site, along with humidity and temperature, it explained ", num(100 * V$model[1], 0), " to ", pct(V$model[2]), " of the day-to-day variation in PurpleAir readings. The total amount of particles did nearly as well in its place, explaining ", num(100 * V$amount[1], 0), " to ", pct(V$amount[2]), "."), to = "go_sensor", label = "See what the sensor sees"),
    story("Knowing the particles helps explain the error, but rarely removes it", p("Measurements of particle size and composition account for part of the reason readings run high or low. When we added them to a correction, though, the corrected readings became clearly more accurate only in ", paste(names(V$correct)[vapply(names(V$correct), clear_change, NA)], collapse = " and "), ", and not at the other stations shown on this site."), to = "go_explain", label = "Explore why the readings are off"),
    story("Some corrections travel well", p("A correction developed in Manchester was off by ", num(V$ml, 2), " ", UNIT, " on average when we used it in London, close to the ", num(V$ll, 2), " of a correction developed in London itself. Rubidoux, California, was a harder test. Its particles contain more nitrate than those at the other US stations, and a correction developed at those stations was off by ", num(V$rub, 2), " ", UNIT, " there."), to = "go_elsewhere", label = "Follow corrections to new places"))),

  nav_panel("Stations", value = "stations", page(
    h1("Where we measured"), lead("We worked with ", word(V$us), " stations in the United States and ", word(V$uk), " in the United Kingdom where PurpleAir monitors ran beside research instruments. Select a station on the map or in the list to see what its air is like."),
    div(class = "maps", chart_ui("map_us", "United States", height = "340px", click = TRUE), chart_ui("map_uk", "United Kingdom", height = "340px", click = TRUE)),
    div(class = "station", selectInput("site", "Station", choices = split(TAB$sites$site, ifelse(TAB$sites$country == "US", "United States", "United Kingdom")), selected = "London", width = "260px", selectize = FALSE), uiOutput("station")),
    two(chart_ui("ratio", "PurpleAir reads too high on most days", "Daily reading divided by the reference. The circle marks a typical day, the thick line the middle half of days and the thin line 9 in 10 days", tables = "sites", height = "400px"),
        chart_ui("mix", "What the particles are made of", "Average shares of organics, sulfate and nitrate in their combined mass", tables = "sites", height = "400px")),
    p(class = "chart-note", "At both UK stations and at three of the five US stations shown here, the reference monitor also works by measuring scattered light, so part of the difference may come from the reference itself."))),

  nav_panel("The sensor", value = "sensor", page(
    h1("What the sensor sees"), lead("Inside a PurpleAir, a fan draws air through a laser beam while a detector records the light that particles scatter. The smallest particles scatter too little light to register, and large ones are often mistaken for smaller ones, so much of their mass goes uncounted."),
    chart_ui("response", "Response to particles of one size", "Signal for the same volume of particles, calculated with a published physical model of the sensor", tables = "response_curve", height = "350px"),
    div(class = "control", sliderInput("diameter", paste0("Particle diameter (", UM, ")"), min = .1, max = 2.5, value = .4, step = .05, width = "100%", ticks = FALSE), uiOutput("diameter_text")),
    p(class = "chart-note", "The dashed line shows the same model if small particles were counted in full. We tested which of the two fits outdoor air better, and the results are under Testing the model."),
    h2("Much of the air goes unseen"),
    div(class = "inline", selectInput("seen_site", "Station", site_choice, "London", width = "220px", selectize = FALSE)),
    chart_ui("seen", "Particle volume, and the part that makes the signal", "A typical day at this station. The research instruments measured particles up to about 0.6 \u00b5m, so larger ones are not shown", tables = "typical_sizes", height = "330px"),
    h2("The same mass can give a different reading"), p("Air with the same mass of ", PM, " can give quite different readings, depending on the size of its particles. Move the sliders to change the particles and see how the reading would compare with that of a mix centered at ", num(REF_MIX[["center"]], 2), " ", UM, ". These values are calculated with the published model and have not been measured."),
    two(div(class = "control tall", sliderInput("center", paste0("Center of the mix (", UM, ")"), min = .15, max = 1.5, value = .7, step = .05, width = "100%", ticks = FALSE), sliderInput("spread", "Spread of sizes", min = 1.2, max = 2.4, value = 1.7, step = .1, width = "100%", ticks = FALSE), uiOutput("mix_text")),
        chart_ui("mixes", "The two mixes", "Equal mass below 2.5 \u00b5m, equal density", height = "280px")))),

  nav_panel("Testing the model", value = "model", page(
    h1("Does the model of the sensor hold in real air?"), lead("Using the particle sizes measured beside each PurpleAir, we calculated the signal the sensor should give and compared it with what it reported. We always tested the model on months that had not been used to fit it. This part of the work is exploratory."),
    navset_underline(
      nav_panel("Site by site",
        chart_ui("local", "Fitted at a site, the model follows daily readings well", "Manchester appears three times because its sizing instrument changed during the study", tables = "model_local", height = "430px"),
        p("The model assumes that the sensor loses part of the signal from small particles. Taking that loss out improved the fit in every case, by ", num(V$noloss_gain[1], 1), " to ", num(V$noloss_gain[2], 1), " percentage points, although these gains are small and some of them are within the uncertainty. Every prediction shown here also uses humidity and temperature.")),
      nav_panel("Small particles",
        chart_ui("midpoint", "The sensor seems to respond to smaller particles than expected", "Average over six places, where lower is better. Diameters in the shaded band fit about as well as the best one", tables = "small_particles", height = "370px"),
        p("To learn how small a particle can be and still count, we looked for the diameter at which the sensor keeps half of the signal. In our reading of the published model, that diameter is 0.25 ", UM, ". The outdoor data favor a response that extends lower. When we allowed for particles taking up water, the fit was best near ", num(V$mid, 2), " ", UM, " and about as good anywhere from ", num(V$mid_lo, 2), ", the smallest value we tried, to ", num(V$mid_hi, 3), ". Assuming no loss at all fits nearly as well."),
        p("These values describe how the sensor behaves in our data and should not be read as its detection limit. They also depend on water uptake, which we modeled and did not observe. If the research instruments read sizes 10% too small and water uptake was underestimated as well, a sensor with a true midpoint of 0.25 ", UM, " would appear to have one near ", num(V$sim, 2), " ", UM, ".")),
      nav_panel("From one place to another",
        div(class = "inline", radioButtons("offset", NULL, c("Used as fitted elsewhere" = "no", "After removing the average offset at the new site" = "yes"), inline = TRUE), selectInput("transfer_model", "Prediction from", c("Sensor model", "Amount of particles", "Model without small-particle loss", "Sensor model, with water uptake"), width = "300px", selectize = FALSE)),
        chart_ui("transfer", "The model carries the ups and downs to a new site, but not the overall level", "Error on a log scale, where 0.1 is about 10% and 0.7 about a factor of two. Outlined cells were fitted at the site itself", tables = "model_transfer", height = "430px"),
        p("When we took the model from one site to another without adjusting it, it was off by ", num(V$moved, 2), " on average, much like the total amount of particles at ", num(V$moved_amount, 2), ". Differences in how the instruments were calibrated explain part of this."),
        p("The picture changes once the average offset at the new site is removed, which requires measurements there. The error then falls to ", num(V$shape, 2), ", close to the ", num(V$local, 2), " of a model fitted locally. The total amount of particles also carries over in this sense, and the model did clearly better than it in ", V$better, " of ", V$pairs, " pairs of sites and clearly worse in ", if (V$worse == 0) "none" else V$worse, ". Humidity and temperature are left out of these fits."))))),

  nav_panel("Explain and correct", value = "explain", page(
    h1("Can we explain the error, and does that help correct it?"), lead("Measuring the size and composition of the particles tells us part of the reason a PurpleAir reads high or low. Using the same measurements to bring its readings closer to the reference turned out to be much harder."),
    two(chart_ui("explain", "How much more of the error we can explain", "Change when particle data are added, where further right is better", tables = "explain_and_correct", height = "390px"),
        chart_ui("correct", "How much the corrected readings improve", "Change in their average error, where further left is better", tables = "explain_and_correct", height = "390px")),
    p("With both size and composition included, we could explain ", num(100 * V$explain[["Three US stations"]], 0), " percentage points more of the variation in the error at three US stations and ", num(100 * V$explain[["Manchester"]], 0), " points more in Manchester. The gain of ", num(100 * V$explain[["London"]], 0), " points in London is uncertain, because its 95% range includes zero."),
    p("The corrected readings changed much less. Their average error went from ", num(V$correct_without[["Three US stations"]], 2), " to ", num(V$correct_with[["Three US stations"]], 2), " ", UNIT, " at the US stations and from ", num(V$correct_without[["London"]], 2), " to ", num(V$correct_with[["London"]], 2), " in London, and neither change is clear. In Manchester it fell from ", num(V$correct_without[["Manchester"]], 2), " to ", num(V$correct_with[["Manchester"]], 2), "."),
    h2("Why the gain is so small"),
    p("Much of what size and composition could add is probably already contained in the PurpleAir reading, humidity and temperature. The days when the sensor responds most strongly also tend to be the more polluted ones, and these two effects pull a correction in opposite directions. The measurements of size, composition and the reference also carry errors of their own."),
    p(class = "chart-note", "The lines show 95% ranges, found by repeating the whole analysis on resampled weeks, and each month was predicted from the others. In the UK and at South DeKalb the reference also works by measuring scattered light, so part of the variation explained there may come from the reference."))),

  nav_panel("New places", value = "elsewhere", page(
    h1("Using a correction in a new place"), lead("Most PurpleAir monitors have no reference monitor nearby, so their readings have to be adjusted with a correction developed somewhere else. We tested how well that works."),
    div(class = "inline", radioButtons("group", NULL, c("United States" = "US", "United Kingdom" = "UK"), inline = TRUE)),
    chart_ui("elsewhere", "How far off each correction was", "Corrections from other places used no data from the station being tested", tables = "corrections_elsewhere", height = "390px"),
    p("Before any correction, readings at the US stations were off by ", num(V$raw, 1), " ", UNIT, " on average. The US EPA correction brought that down to ", num(V$epa, 1), ", and a correction developed at the other stations to ", num(V$other, 1), "."),
    p("Including composition raised the average error to ", num(V$other_mix, 1), ". Most of the increase came from Rubidoux, where the error grew from ", num(V$rub, 1), " to ", num(V$rub_mix, 1), ". Nitrate makes up ", pct(V$nitrate_rub), " of the measured particles there, far more than at the stations where the correction was developed."),
    two(chart_ui("which", "The choice of stations matters", "Average error in the UK of a correction developed with and without one US station", tables = "corrections_elsewhere", height = "300px"),
        chart_ui("humidity", "So does a working humidity sensor", "Change in average error on the same days, where further left is better", tables = "humidity_sensors", height = "300px")),
    p("The humidity sensors inside the London monitors began to read 100% even when the air was not saturated. With those faulty readings, the error of the EPA correction was ", num(abs(V$hum), 2), " ", UNIT, " higher, while a correction fitted locally absorbed most of the fault. This result rests mainly on one site where the fault was severe."))),

  nav_panel("In practice", value = "means", page(
    h1("What this means in practice"),
    h2("For people who use PurpleAir data"),
    p("Uncorrected readings were too high on most days at nearly every station, so it is worth applying a correction. The US EPA correction was a reasonable starting point at all seven stations where we tested it, including the two in the UK, although it helped least at Look Rock in Tennessee. More care is needed where the air differs from the places a correction was developed, for example where particles contain a lot of nitrate."),
    p("It also helps to look at the humidity data. If a monitor reports close to 100% for long periods when the weather is not humid, its humidity sensor has probably failed, and any correction that relies on it will be off."),
    h2("For people who develop corrections"),
    p("A correction that works in months left out of the fit may still struggle at a new location, so it should be tested at places left out as well. The mix of stations matters too. Leaving out a single US station changed the error in the UK by more than adding composition did when all three stations were used. Detailed measurements of size and composition taught us more about how the sensor works than they added to the accuracy of its readings."),
    h2("What remains uncertain"),
    p("We do not yet know why small particles seem to count for more than the published model suggests. The sensor may detect them better than expected, they may take up water before they reach the laser, or the research instruments may read their sizes slightly low."),
    p("Our detailed tests cover only a few stations, and the UK comparisons and the tests of the sensor model were exploratory, so the results may not hold everywhere. The reference monitors have errors too, and we cannot say how much of the difference belongs to them."))),

  nav_panel("Data and methods", value = "about", page(
    h1("Data and methods"),
    h2("How the numbers were made"),
    p("We used daily averages of the PM", tags$sub("2.5"), " value that PurpleAir labels CF=1 and compared them with a reference monitor at the same station over the same hours. Wherever this site gives an average error, it is the average size of the difference from the reference, whether too high or too low."),
    p("Corrections and models were always tested on data they had not seen, by leaving out one calendar month at a time or a whole station. We call a difference clear when its 95% range does not include zero."),
    p("The model of the sensor comes from Ouimette et al. (2024). It combines the light scattered by a sphere, known as Mie theory, with the share of that light the sensor counts. The loss of small particles is our own reading of a figure in that paper."),
    h2("Terms"), tags$dl(class = "terms", tags$dt(PM), tags$dd("The mass of particles smaller than 2.5 \u00b5m in a cubic meter of air."), tags$dt("Reference monitor"), tags$dd("The instrument whose readings we compare PurpleAir with at a station."), tags$dt("Composition"), tags$dd("The shares of organics, sulfate and nitrate in the particles."), tags$dt("Variation explained"), tags$dd("How closely predictions follow the ups and downs of the measurements, with 100% for a perfect match."), tags$dt("Water uptake"), tags$dd("The growth of particles in humid air, which we modeled and did not observe.")),
    h2("Which results may still change"), div(class = "table-wrap", tableOutput("status")),
    h2("Sources and licenses"),
    tags$ul(class = "sources",
      li("US particle sizes and composition: ASCENT Team (2025), NSF NCAR, ", tags$a(href = "https://doi.org/10.5065/14HK-Y327", "sizes"), " and ", tags$a(href = "https://doi.org/10.5065/0BRS-XQ16", "composition"), ", CC BY 4.0. US reference data: US EPA Air Quality System."),
      li("US PurpleAir data: PurpleAir. This site shows summaries only."),
      li("London and Manchester PurpleAir and reference data: Diez et al. (2024), QUANT, ", tags$a(href = "https://doi.org/10.5281/zenodo.10775692", "Zenodo"), ", CC BY 4.0."),
      li("Manchester particle sizes and composition: NERC and OSCA are acknowledged as the data provider. Watson (2023) and Watson, Allan and Flynn (2023), NERC EDS Centre for Environmental Data Analysis, ", tags$a(href = "https://catalogue.ceda.ac.uk/uuid/6f6366eb78c44875b2c92d3b8fe403c1", "sizes"), " and ", tags$a(href = "https://catalogue.ceda.ac.uk/uuid/8d8613a3d67a4e76adfe94c94ede6a4f", "composition"), ", ", tags$a(href = "http://www.nationalarchives.gov.uk/doc/open-government-licence/version/3/", "Open Government Licence v3.0"), ". Tables here are derived from these data and are not the provider's product."),
      li("London particle sizes and composition: \u00a9 Crown 2026 copyright Defra via ", tags$a(href = "https://uk-air.defra.gov.uk", "uk-air.defra.gov.uk"), ", licensed under the Open Government Licence."),
      li("Table Mountain: Ouimette et al. (2022), ", tags$a(href = "https://doi.org/10.5194/amt-15-655-2022", "Atmos. Meas. Tech. 15, 655"), "."),
      li("Model of the sensor: Ouimette et al. (2024), ", tags$a(href = "https://doi.org/10.1080/02786826.2023.2285935", "Aerosol Sci. Technol. 58, 1"), ". US EPA correction: Barkjohn et al. (2021), ", tags$a(href = "https://doi.org/10.5194/amt-14-4617-2021", "Atmos. Meas. Tech. 14, 4617"), "."),
      li("Map outlines: Natural Earth, public domain."), li("Code of this site: MIT License. The data keep the terms above. The code of the analyses will be added to the same repository.")))),
  nav_spacer(), nav_item(tags$a(href = REPO, target = "_blank", rel = "noopener", "GitHub"))
)

server <- function(input, output, session) {
  for (x in c("sensor", "explain", "elsewhere")) local({ to <- x; observeEvent(input[[paste0("go_", to)]], nav_select("nav", to)) })
  observeEvent(input$nav, session$sendCustomMessage("top", 1), ignoreInit = TRUE)
  tab <- function(d, ...) { a <- c(...); d <- d[unname(a)]; names(d) <- names(a); d }

  chart_server("before_after", chart_before_after, function() { d <- overview_errors(); data.frame(Station = d$used_at, Days = d$days, `As reported` = num(d$before, 2), `After the EPA correction` = num(d$after, 2), check.names = FALSE) },
    function() paste0("Average error at each station before and after the US EPA correction. It falls at every station, from ", span(overview_errors()$before), " to ", span(overview_errors()$after), " micrograms per cubic meter."))

  site_table <- function(co) function() { d <- pick(TAB$sites, country = co); data.frame(Station = d$site, Place = d$place, Measured = as.character(site_role(d)), check.names = FALSE) }
  us <- chart_server("map_us", function(n) chart_map("US", input$site, n), site_table("US"), function() "Map of the stations in the United States. The table lists them.")
  uk <- chart_server("map_uk", function(n) chart_map("UK", input$site, n), site_table("UK"), function() "Map of the stations in the United Kingdom. The table lists them.")
  observeEvent(us(), updateSelectInput(session, "site", selected = us()$site)); observeEvent(uk(), updateSelectInput(session, "site", selected = uk()$site))
  output$station <- renderUI({ d <- pick(TAB$sites, site = input$site); if (is.na(d$ratio_median)) return(p(strong(d$site), ", ", d$place, ". ", if (grepl("reference", d$used)) "We used the particle sizes measured here to test the model of the sensor, and did not use composition." else "We used the particle sizes measured here to test the model of the sensor. There was no reference monitor."))
    p(strong(d$site), ", ", d$place, ". On a typical day the PurpleAir reading was ", strong(num(d$ratio_median, 2), " times"), " that of the reference, and it was too low on ", pct(d$share_of_days_reading_low), " of ", d$days, " days. On average the particles were made up of ", pct(d$organics), " organics, ", pct(d$sulfate), " sulfate and ", pct(d$nitrate), " nitrate.") })
  chart_server("ratio", function(n) chart_ratio(input$site, n), function() { d <- sites_with_ratio(); data.frame(Station = d$site, Days = d$days, `5%` = num(d$ratio_q05, 2), `25%` = num(d$ratio_q25, 2), Typical = num(d$ratio_median, 2), `75%` = num(d$ratio_q75, 2), `95%` = num(d$ratio_q95, 2), check.names = FALSE) },
    function() paste("Daily PurpleAir reading divided by the reference. The typical day ranges from", span(V$ratio, num, 2), "across stations."))
  chart_server("mix", chart_mix, function() { d <- sites_with_ratio(); data.frame(Station = d$site, Organics = pct(d$organics), Sulfate = pct(d$sulfate), Nitrate = pct(d$nitrate)) }, function() paste("Shares of organics, sulfate and nitrate by station. Organics are the largest part everywhere. Nitrate is highest at Rubidoux,", pct(V$nitrate_rub)))

  chart_server("response", function(n) chart_response(input$diameter, n), function() { x <- c(.1, .15, .2, .25, .3, .4, .5, .7, 1, 1.5, 2, 2.5); m <- max(TAB$response_curve$with_loss); data.frame(`Diameter (um)` = num(x, 2), `As we read the model` = pct(response_at(x) / m), `Small particles counted in full` = pct(response_at(x, "without_loss") / m), check.names = FALSE) },
    function() paste0("Response of the sensor by particle diameter. It peaks near ", num(V$peak, 1), " micrometers and is ", pct(V$at2), " of the peak at 2 micrometers."))
  output$diameter_text <- renderUI({ x <- response_at(input$diameter) / max(TAB$response_curve$with_loss); p(class = "readout", "Particles of ", num(input$diameter, 2), " ", UM, " give ", strong(if (x < .005) "almost no signal" else paste0(pct(x), " of the peak signal")), " for the same volume.") })
  chart_server("seen", function(n) chart_seen(input$seen_site, n), function() { d <- pick(TAB$typical_sizes, site = input$seen_site); s <- d$volume_share * response_at(d$diameter_um); g <- cut(d$diameter_um, c(0, .1, .2, .3, .4, .7), c("0.05 to 0.1", "0.1 to 0.2", "0.2 to 0.3", "0.3 to 0.4", "0.4 to 0.6")); data.frame(`Diameter (um)` = levels(g), `Share of volume` = pct(tapply(d$volume_share, g, sum) / sum(d$volume_share)), `Share of signal` = pct(tapply(s, g, sum) / sum(s)), check.names = FALSE) },
    function() paste("Particle volume and modeled signal by diameter at", input$seen_site, "on a typical day. The signal comes mostly from particles above 0.25 micrometers."))
  relative <- reactive(mix_signal(input$center, input$spread) / mix_signal(REF_MIX[["center"]], REF_MIX[["spread"]]))
  output$mix_text <- renderUI(p(class = "readout", "For the same mass, this air would read ", strong(num(relative(), 2), " times"), " the comparison mix."))
  chart_server("mixes", function(n) chart_mixes(input$center, input$spread, n), function() data.frame(Mix = c("Your mix", "Comparison mix"), `Center (um)` = num(c(input$center, REF_MIX[["center"]]), 2), Spread = num(c(input$spread, REF_MIX[["spread"]]), 1), `Relative reading` = num(c(relative(), 1), 2), check.names = FALSE), function() paste("Two particle mixes with equal mass. Your mix would read", num(relative(), 2), "times the comparison mix."))

  chart_server("local", chart_local, function() { d <- pick(TAB$model_local, predictor = c("Weather only", PRED, "No small-particle loss, with water uptake")); w <- reshape(d[c("site", "days", "predictor", "explained")], idvar = c("site", "days"), timevar = "predictor", direction = "wide"); names(w) <- sub("^explained[.]", "", names(w)); names(w)[1:2] <- c("Site", "Days"); w[-(1:2)] <- lapply(w[-(1:2)], function(v) ifelse(v < 0, "none", pct(v, 1))); w },
    function() paste0("Variation in daily readings explained at six sites. The model of the sensor explains ", num(100 * V$model[1], 0), " to ", pct(V$model[2]), ", and the amount of particles ", num(100 * V$amount[1], 0), " to ", pct(V$amount[2]), "."))
  chart_server("midpoint", chart_midpoint, function() { d <- TAB$small_particles; d <- d[round(d$midpoint_um * 1000) %in% seq(150, 320, 10), ]; a <- d[d$growth, ]; b <- d[!d$growth, ]; f <- function(x) paste0(signed(100 * (x - 1), 1), "%"); data.frame(`Midpoint (um)` = num(a$midpoint_um, 2), `Water uptake included` = f(a$relative_error), `Water uptake left out` = f(b$relative_error[match(a$midpoint_um, b$midpoint_um)]), check.names = FALSE) },
    function() paste("Error compared with no loss of small particles, by assumed midpoint. With water uptake included, it is lowest near", num(V$mid, 2), "micrometers and rises for larger midpoints."))
  chart_server("transfer", function(n) chart_transfer(input$offset == "yes", input$transfer_model, n), function() { d <- pick(TAB$model_transfer, predictor = input$transfer_model, weather_terms = FALSE); data.frame(`Fitted at` = d$fitted_at, `Used at` = d$used_at, `As fitted elsewhere` = num(d$error_unchanged, 2), `Offset removed` = num(d$error_offset_removed, 2), `Fitted at the site` = num(d$error_fitted_locally, 2), check.names = FALSE) },
    function() paste0("Error when coefficients fitted at one of six sites are used at another. The average is ", num(V$moved, 2), " unchanged, ", num(V$shape, 2), " after removing the offset and ", num(V$local, 2), " with a local fit, for the sensor model."))

  added_table <- function(q) function() { d <- pick(TAB$explain_and_correct, question = q); f <- if (q == "explain") function(x) num(100 * x, 0) else function(x) num(x, 2); data.frame(Place = d$site, Days = d$days, Added = d$added, Without = f(d$without), With = f(d$with), Change = f(d$change), `95% range` = paste(f(d$lo), "to", f(d$hi)), check.names = FALSE) }
  chart_server("explain", function(n) chart_added("explain", n), added_table("explain"), function() "Added variation explained by particle size, composition and both, with 95% ranges. The table has the values.")
  chart_server("correct", function(n) chart_added("correct", n), added_table("correct"), function() "Change in the error of corrected readings when particle size, composition or both are added, with 95% ranges. The table has the values.")
  chart_server("elsewhere", function(n) chart_elsewhere(input$group, n), function() { d <- elsewhere_rows(input$group); m <- c("No correction", METHOD); m <- m[m %in% d$method]; r <- unique(d$row); o <- data.frame(Station = r); for (k in m) { x <- pick(d, method = k); v <- x$error[match(r, x$row)]; o[[k]] <- ifelse(is.na(v), "", num(v, 2)) }; o },
    function() "Average error of each correction at each station. The table has the values.")
  chart_server("which", chart_which_stations, function() { d <- pick(TAB$corrections_elsewhere, method = "Correction from other places", fitted_at = c("Three US stations", "US stations without Rubidoux", "US stations without Look Rock")); data.frame(`Developed with` = d$fitted_at, `Used in` = d$used_at, Error = num(d$error, 2), check.names = FALSE) }, function() paste("Error of a US correction in London:", num(V$ul, 2), "with three stations,", num(V$l_norub, 2), "without Rubidoux and", num(V$l_nolook, 2), "without Look Rock."))
  chart_server("humidity", chart_humidity, function() { d <- TAB$humidity_sensors; data.frame(Place = d$site, Days = d$days, Change = d$change_made, Before = num(d$error_before, 2), After = num(d$error_after, 2), Difference = num(d$change, 2), `95% range` = paste(num(d$lo, 2), "to", num(d$hi, 2)), check.names = FALSE) }, function() paste("Removing faulty humidity sensors lowered the error of the EPA correction in London by", num(abs(V$hum), 2), "micrograms per cubic meter."))
  output$status <- renderTable({ d <- TAB$status; data.frame(Result = d$about, State = d$state, `Results from` = d$results_from, Note = d$note, check.names = FALSE) }, na = "")
}
shinyApp(ui, server)
