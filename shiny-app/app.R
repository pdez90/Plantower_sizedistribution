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
range_pct <- function(x) paste0(num(100 * x[1], 0), "\u2013", pct(x[2]))
from_to <- function(a, b, site, f, ...) paste(f(a[[site]], ...), "to", f(b[[site]], ...))
US3 <- "Three US stations"
MODELS <- c("Physical model", "Total particle volume", "Physical model without additional attenuation", "Physical model with particle growth", "Physical model with particle growth and no additional attenuation")
TERMS <- list(
  "PM2.5" = "The mass concentration of airborne particles collected by a size-selective inlet with a 50% collection cutoff at an aerodynamic diameter of 2.5 \u00b5m.",
  "Reference measurement" = "A measurement from an instrument used to evaluate PurpleAir accuracy. Reference measurements also have uncertainties.",
  "Particle size distribution" = "The number of particles in air within different diameter ranges.",
  "Particle volume" = "The total volume of measured particles per unit volume of air, calculated assuming spherical particles.",
  "Chemical composition" = "The relative contributions of organic aerosol, sulfate and nitrate to their combined mass.",
  "Relative measurement bias" = "How high or low a PurpleAir reading is relative to a reference measurement. We describe this using their ratio or its natural logarithm.",
  "Calibration" = "An equation that uses PurpleAir readings and other measurements to estimate reference PM2.5.",
  "Transferability" = "How accurately a model performs during periods or at locations excluded from its development.",
  "Variation explained (R2)" = "How accurately a model predicts variation in the measured outcome relative to a prediction based on its overall mean. A perfect prediction scores 100%.",
  "Water uptake" = "The absorption of water by particles in humid air, which can increase their diameter and change their optical properties.",
  "Attenuation" = "An additional reduction in the modeled signal from small particles beyond the reduction already expected from light scattering theory.")
site_choice <- unique(TAB$typical_sizes$site)

ui <- page_navbar(
  title = "PurpleAir and particle size", id = "nav", window_title = "What a PurpleAir monitor measures", lang = "en", fillable = FALSE, navbar_options = navbar_options(theme = "light", bg = "#ffffff"),
  theme = bs_theme(version = 5, primary = "#1757ac", "font-family-base" = "system-ui, -apple-system, 'Segoe UI', Roboto, 'Helvetica Neue', Arial, sans-serif", "body-color" = INK),
  header = tags$head(tags$script(HTML("Shiny.addCustomMessageHandler('top', function(x) { window.scrollTo(0, 0); });")), tags$link(rel = "stylesheet", href = "style.css"), tags$meta(name = "description", content = "How particle size and composition affect PurpleAir PM2.5 readings, at monitoring stations in the United States and the United Kingdom")),
  footer = div(class = "foot", div(class = "page", p("These results have not been peer reviewed. ", if (any(TAB$status$state == "preliminary")) tagList("Those marked ", span_mark("Preliminary results", ""), " are still under review, for the reason given under Methods, data and limitations.")),
    p("This site is not affiliated with PurpleAir, Plantower or the US EPA. ", tags$a(href = REPO, "Code and tables of this site"), ". The analysis code will be added there."))),

  nav_panel("Overview", value = "overview", page(
    h1("What a PurpleAir monitor measures, and what it misses"), if (nzchar(AUTHORS)) p(class = "authors", AUTHORS, if (nzchar(CONTACT)) tagList(" (", tags$a(href = paste0("mailto:", CONTACT), CONTACT, .noWS = "outside"), ")")),
    lead("PurpleAir monitors are widely used to measure fine particulate matter (", PM, "). They estimate particle mass from the light scattered by airborne particles. Because particles of different sizes and chemical compositions scatter different amounts of light, the same ", PM, " concentration can produce different PurpleAir readings."),
    lead("We examined measurements from ", word(V$sites), " monitoring locations in the United States and the United Kingdom to understand what determines PurpleAir readings, why they differ from reference measurements and whether accounting for particle characteristics improves their accuracy."),
    div(class = "callout", h2("What we found"), p("Particle size strongly influences what PurpleAir monitors measure. A physical model predicted daily sensor readings well across diverse environments, although the contribution of small particles remains uncertain. Measuring particle size and composition helped explain why PurpleAir readings differed from reference measurements, but incorporating this information into calibration equations provided limited and inconsistent improvements in accuracy.")),
    chart_ui("before_after", "A simple correction substantially improves accuracy", join_parts("Mean absolute difference between daily PurpleAir and reference ", PM, " measurements (", UNIT, ")"), tables = "corrections_elsewhere", height = "340px",
      note = join_parts("The US Environmental Protection Agency (EPA) developed a correction that uses PurpleAir readings and relative humidity to estimate ambient ", PM, ". Applying this equation reduced average measurement error at all ", word(nrow(overview_errors())), " stations where we evaluated it, although the improvement varied considerably among locations.")),
    story("Particle size shapes what the sensor reports", p("For the same total volume of particles, a physical model of the PurpleAir sensor predicts the strongest response to particles approximately ", num(V$peak, 1), " ", UM, " in diameter and a much weaker response to particles larger than about 1 ", UM, "."),
      p("Using measured particle size distributions, humidity and temperature, the model explained ", range_pct(V$model), " of the day-to-day variation in PurpleAir readings across six stations. A simpler model using total particle volume and the same meteorological measurements explained ", range_pct(V$volume), "."), to = "go_sensor", label = "See how the sensor responds to particles"),
    story("How well does the sensor register small particles?", p("Our physical model generally predicted PurpleAir readings better when it gave more weight to particles smaller than 0.30 ", UM, " than the published response suggests. This could mean that the sensor is more sensitive to small particles than we assumed, or that the particles reaching it are larger than our model assumes. Our measurements cannot tell these two explanations apart, and they do not establish the smallest particle that PurpleAir can detect."), to = "go_small", label = "Look at the evidence on small particles"),
    story("Why understanding measurement errors does not always improve accuracy", p("Particle size and chemical composition helped explain why PurpleAir readings differed from reference measurements. However, adding this information to calibration models produced limited improvements in accuracy. Among the US and UK locations included in this comparison, only ", paste(names(V$correct)[vapply(names(V$correct), clear_change, NA)], collapse = " and "), " showed a clear improvement when both particle size and composition were included."), to = "go_explain", label = "Compare explaining and correcting the error"),
    story("Do corrections work in new locations?", p("A correction developed in Manchester predicted reference ", PM, " in London with an average error of ", num(V$ml, 2), " ", UNIT, ", close to the ", num(V$ll, 2), " ", UNIT, " obtained with a correction developed in London itself."),
      p("Transferring corrections between US stations proved more challenging at Rubidoux, California, where particles contained a higher proportion of nitrate. A correction developed at the other four US stations had an average error of ", num(V$rub, 2), " ", UNIT, " at Rubidoux."), to = "go_elsewhere", label = "Explore corrections in new places"))),

  nav_panel("Stations", value = "stations", page(
    h1("Where we measured"), lead("We analyzed measurements from ", word(V$us), " locations in the United States and ", word(V$uk), " in the United Kingdom. Each location provided a different combination of PurpleAir readings, reference ", PM, " measurements, particle size distributions and chemical composition data."),
    p("Select a station to explore its measurements and the role it played in our study."),
    div(class = "maps", chart_ui("map_us", "United States", height = "340px", click = TRUE), chart_ui("map_uk", "United Kingdom", height = "340px", click = TRUE)),
    div(class = "station", selectInput("site", "Station", choices = split(TAB$sites$site, ifelse(TAB$sites$country == "US", "United States", "United Kingdom")), selected = "London", width = "260px", selectize = FALSE), uiOutput("station")),
    two(chart_ui("ratio", "How PurpleAir readings compare with reference measurements", join_parts("Daily PurpleAir ", PM, " divided by reference ", PM, ". A ratio of 1 indicates agreement. Values above 1 indicate overestimation and values below 1 indicate underestimation. The circle shows the median, the thick line the middle 50% of days and the thin line the middle 90%."), tables = "sites", height = "400px"),
        chart_ui("mix", "How particle composition varies among stations", "Average contributions of organic aerosol, sulfate and nitrate to their combined mass. Other particle components, including black carbon, mineral dust, ammonium and sea salt, are excluded from this comparison.", tables = "sites", height = "400px")),
    p(class = "chart-note", "Both UK reference monitors and three of the five US reference monitors shown here also estimate particle mass using scattered light. Differences between PurpleAir and reference measurements may therefore reflect uncertainties in both instruments."))),

  nav_panel("The sensor", value = "sensor", page(
    h1("What the sensor sees"), lead("Inside a PurpleAir monitor, a fan draws air through a sensor containing a laser and a light detector. As particles cross the laser beam, they scatter light. The sensor uses this light to estimate particle size, number and ultimately ", PM, " mass concentration."),
    p("Two features of this process affect measurement accuracy."),
    p(strong("Small particles scatter relatively little light."), " Some produce signals too weak for the sensor to distinguish from background noise."),
    p(strong("Larger particles can appear smaller than they are."), " The laser beam is most intense at its center. A large particle passing through a weaker region of the beam can produce the same signal as a smaller particle passing through its center. The sensor may therefore underestimate the size and mass of larger particles."),
    chart_ui("response", "How particle size affects the predicted sensor response", "The curves show how much optical signal the sensor is expected to produce for the same total volume of particles of different diameters. We calculated these responses using a physical model developed by Ouimette and colleagues (2024).", tables = "response_curve", height = "350px"),
    div(class = "control", sliderInput("diameter", paste0("Particle diameter (", UM, ")"), min = .1, max = 2.5, value = .4, step = .05, width = "100%", ticks = FALSE), uiOutput("diameter_text")),
    p("The solid line includes an additional reduction in the modeled response to particles smaller than 0.30 ", UM, ", which we estimated from Figure 5 of Ouimette et al. (2024). The dashed line removes this additional reduction."),
    p("Both curves account for the fact that small particles naturally scatter less light. Removing the additional reduction does not imply that the sensor detects every small particle."),
    h2("Which particles contribute most to the sensor reading?"),
    p("The particles that account for most of the aerosol volume may differ from those that contribute most to the sensor's optical signal. Select a station to compare its measured particle size distribution with the predicted contribution of each size to the sensor response."),
    div(class = "inline", selectInput("seen_site", "Station", site_choice, "London", width = "220px", selectize = FALSE)),
    chart_ui("seen", "Particle volume and predicted optical signal", paste0("Typical particle volume distribution and modeled optical signal by particle diameter. The comparison is restricted to the measured size range, which extends to approximately 0.6 ", UM, "."), tables = "typical_sizes", height = "330px"),
    h2("The same mass can give a different reading"),
    p("Two air samples can contain the same mass of ", PM, " but produce different optical signals if their particles differ in size."),
    p("Move the sliders to change the size distribution while holding total particle mass and density constant. Compare the predicted optical signal with that of a reference distribution centered at ", num(REF_MIX[["center"]], 2), " ", UM, "."),
    two(div(class = "control tall", sliderInput("center", paste0("Median particle diameter, by volume (", UM, ")"), min = .15, max = 1.5, value = .7, step = .05, width = "100%", ticks = FALSE), sliderInput("spread", "Spread of particle diameters (geometric standard deviation)", min = 1.2, max = 2.4, value = 1.7, step = .1, width = "100%", ticks = FALSE), uiOutput("mix_text"),
          p(class = "chart-note", "Half of the particle volume lies below the median diameter, before particles larger than 2.5 ", UM, " are removed. The predicted optical signal is not the ", PM, " concentration that the sensor reports.")),
        chart_ui("mixes", "The two size distributions", paste0("Equal mass below 2.5 ", UM, " and equal density"), height = "280px")))),

  nav_panel("Testing the model", value = "model", page(
    h1("How well does the physical model predict PurpleAir readings?"), lead("We used measured particle size distributions to calculate the optical signal expected from the PurpleAir sensor. We then evaluated how accurately this signal predicted daily PurpleAir readings."),
    p("We compared the physical model with simpler measures of particle volume and tested alternative assumptions about small particles and water uptake. We evaluated predictions using months or monitoring locations excluded from model development. These analyses were exploratory."),
    navset_underline(id = "model_tab",
      nav_panel("Site by site",
        h2("The physical model predicts daily PurpleAir readings well at most stations"),
        p("At each station, we developed a model using measured particle size distributions, humidity and temperature. We evaluated its predictions one month at a time using data from the remaining months."),
        p("The physical model explained ", range_pct(V$model), " of the variation in daily log-transformed PurpleAir readings. Total particle volume also performed well, although the physical model improved predictions at several stations."),
        chart_ui("local", "Variation in daily PurpleAir readings explained", "Predictive R\u00b2 in months left out of the fit. Manchester is shown in three periods because the relationship between its particle sizing instrument and an independent particle counter changed during the study.", tables = "model_local", height = "430px",
          table_note = "The first two columns after the days use humidity and temperature alone, or with total particle volume. Negative values indicate that the model predicted less accurately than using the overall average reading at that station."),
        p("Removing the additional reduction in sensitivity to particles smaller than 0.30 ", UM, " increased the variation explained in all ", word(V$noloss_cases), " comparisons. The improvements were modest, ranging from approximately ", V$noloss_gain[1], " to ", V$noloss_gain[2], " percentage points, and prediction error was clearly lower in ", word(V$noloss_clear), " of them.")),
      nav_panel("Small particles",
        h2("How much do small particles contribute to the sensor response?"),
        p("Small particles scatter less light than larger particles. An additional reduction in the recorded signal can occur when the scattered light is too weak for the sensor to detect."),
        p("We investigated how accurately the physical model predicted PurpleAir readings when we varied the diameter at which this additional reduction reached 50%. Our reconstruction of the published response places this midpoint at approximately 0.25 ", UM, "."),
        chart_ui("midpoint", "Prediction error for different midpoints", "Average over six locations, compared with a model without additional attenuation. Lower is better. Midpoints in the shaded band performed similarly to the best one when particle growth was included.", tables = "small_particles", height = "370px"),
        p("When we accounted for particle growth due to humidity, prediction error was lowest at a midpoint of approximately ", num(V$mid, 2), " ", UM, ". However, midpoints between ", num(V$mid_lo, 2), " ", UM, ", the lowest value tested, and ", num(V$mid_hi, 3), " ", UM, " performed similarly. A model without additional attenuation also performed nearly as well."),
        h3("The best midpoint at each location"),
        p("The midpoint with the lowest prediction error was below 0.25 ", UM, " at every location, but at most of them a wide range of midpoints performed similarly. At Rubidoux, every midpoint we tried did."),
        two(div(div(class = "table-wrap plain", tableOutput("midpoints")), p(class = "chart-note", "Particle growth in humid air is modeled. The lowest midpoint tested was 0.15 ", UM, ", so a value of 0.150 means 0.15 ", UM, " or lower. The last column gives the midpoints whose error was not clearly higher than the lowest. The combined estimate averages six locations, with the three Manchester periods counted as one.")),
          div(class = "callout", h3("What the simulations show"), p("Uncertainty in particle diameter and water uptake could produce a similar result. In simulations, a true midpoint of 0.25 ", UM, " could appear to be approximately ", strong(paste(num(V$sim, 2), UM)), " when particle diameters were underestimated by 10% and particle growth was also underestimated. This is close to the ", num(V$mid, 2), " ", UM, " we estimated from the measurements."),
            p("Two explanations therefore remain plausible. The sensor may respond more strongly to small particles than our reconstruction assumes, or the particles reaching it may be larger than our model assumes. Our measurements cannot tell them apart."))),
        div(class = "callout", p("These results do not establish the smallest particle that PurpleAir can detect. They describe the effective response that best predicts ambient measurements under our modeling assumptions."))),
      nav_panel("From one place to another",
        h2("The model predicts day-to-day changes more reliably than the overall level of readings at new stations"),
        p("We fitted the relationship between modeled optical signal and PurpleAir readings at one station and applied it unchanged to another. We repeated this comparison for all ", V$pairs, " combinations of six stations, with Manchester represented by its first period."),
        div(class = "inline", selectInput("transfer_model", "Model", MODELS, width = "360px", selectize = FALSE), radioButtons("offset", NULL, c("Predictions without local adjustment" = "no", "Predictions after correcting the average site-specific offset" = "yes"), inline = TRUE)),
        chart_ui("transfer", "Error when a model fitted at one station is used at another", "Root mean square error on the natural-log scale, where 0.1 is about 10% and 0.7 about a factor of two. Outlined cells were fitted at the station itself.", tables = "model_transfer", height = "430px"),
        p("Predictions often captured when PurpleAir readings increased or decreased but systematically overestimated or underestimated their absolute values. Differences in instrument calibration and aerosol properties may contribute to these offsets."),
        uiOutput("transfer_text"),
        p("Removing the offset requires measurements at the destination station. This analysis therefore evaluates how well daily variation transfers independently of differences in the overall measurement level."),
        h3("How the models compare"),
        div(class = "table-wrap plain", tableOutput("transfer_models")),
        p(class = "chart-note", "Average error over all ", V$pairs, " combinations, on the natural-log scale. Lower is better. The offset is the average difference between predictions and readings at the destination station. Only the last model includes statistical humidity and temperature terms."),
        p("Accounting for particle growth in humid air reduced average prediction error when the model was transferred between stations. In contrast, adding statistical relationships with humidity and temperature improved predictions at the station where the model was developed but increased the error in predicting day-to-day variation elsewhere. This suggests that representing how humidity affects particles physically may be more transferable than estimating its effects separately at each station. These comparisons were exploratory."),
        p("The gain from modeled growth held whichever station we left out. The poorer transfer with humidity and temperature terms rested mostly on London. Without London, these terms increased the average error by only ", num(V$weather_nolondon, 2), ", and the increase was not clear."),
        p("Without additional humidity and temperature terms, the error of the original physical model after removing the offset was within 25% of the locally fitted model's error in ", V$near, " of ", V$pairs, " comparisons. When these meteorological terms were included, this occurred in only ", word(V$near_weather), " comparisons, partly because the locally fitted models had become more accurate. Relationships between weather and sensor readings may differ among locations."))))),

  nav_panel("Explain and correct", value = "explain", page(
    h1("Does understanding measurement bias help us correct it?"), lead("We asked two related questions."),
    p(strong("Can we explain why PurpleAir readings differ from reference measurements?"), " When the reference ", PM, " concentration is known, we can investigate whether particle size and composition help explain why PurpleAir readings are higher or lower."),
    p(strong(join_parts("Can we improve estimates of ambient ", PM, "?")), " When reference measurements are unavailable, we must estimate ", PM, " from the PurpleAir reading and other available information. We tested whether adding particle size and composition improves these estimates beyond what we can achieve using PurpleAir readings, humidity and temperature alone."),
    two(chart_ui("explain", "How much additional variation in measurement bias do aerosol properties explain?", "Change in predictive R\u00b2. Values to the right of zero indicate improvement.", tables = "explain_and_correct", height = "390px"),
        chart_ui("correct", "Do aerosol properties reduce calibration error?", "Change in average absolute error. Values to the left of zero indicate improvement.", tables = "explain_and_correct", height = "390px")),
    p(class = "chart-note below", "Lines show 95% confidence intervals, with every model refitted on resampled weeks. Each month was predicted from the others."),
    p("Adding particle size and chemical composition increased the variation in relative measurement bias explained by our models from ", from_to(V$explain_without, V$explain_with, US3, pct), " across the three US stations and from ", from_to(V$explain_without, V$explain_with, "Manchester", pct), " in Manchester. In London, the corresponding increase was from ", from_to(V$explain_without, V$explain_with, "London", pct), ", although the uncertainty interval included no improvement."),
    p("Improvements in calibration accuracy were smaller. Adding aerosol properties reduced average absolute error from ", from_to(V$correct_without, V$correct_with, "Manchester", num, 2), " ", UNIT, " in Manchester. Average error increased slightly from ", from_to(V$correct_without, V$correct_with, US3, num, 2), " ", UNIT, " across the US stations and from ", from_to(V$correct_without, V$correct_with, "London", num, 2), " ", UNIT, " in London, although neither increase was statistically clear."),
    p("The Manchester result depends on the analysis. The values above are for the ", V$man_days, " days on which Manchester could be analyzed in the same way as London. In a separate analysis of ", TAB$manchester_all_days$days, " days with outdoor humidity and temperature, the change from ", num(TAB$manchester_all_days$without, 2), " to ", num(TAB$manchester_all_days$with, 2), " ", UNIT, " was not clear."),
    h2("Why might better understanding of measurement bias provide little improvement in calibration?"),
    p("PurpleAir readings, humidity and temperature may already capture some of the information provided by detailed aerosol measurements."),
    p("Particle size can also influence calibration in competing ways. For a given PurpleAir reading, particles that scatter more light per unit mass would suggest a lower actual ", PM, " concentration. However, these particles may also occur more frequently on days with higher pollution concentrations. These relationships can partially offset one another."),
    p("Uncertainties in measurements of particle size, composition and reference ", PM, " may further limit the improvement achievable through calibration."))),

  nav_panel("New places", value = "elsewhere", page(
    h1("How well do calibration equations work in new locations?"), lead("PurpleAir monitors are often used in places without nearby reference measurements. We therefore tested whether calibration equations developed at one or more monitoring stations could accurately estimate ", PM, " elsewhere."),
    p("For each comparison, we excluded the destination station when developing the transferred calibration."),
    div(class = "inline", radioButtons("group", "Destination", c("United States" = "US", "United Kingdom" = "UK"), inline = TRUE)),
    chart_ui("elsewhere", "Average error at the destination station", join_parts("Mean absolute difference between corrected PurpleAir and reference ", PM, " (", UNIT, ")"), tables = "corrections_elsewhere", height = "390px"),
    uiOutput("elsewhere_text"),
    h2("The choice of stations matters"),
    p("The accuracy of a transferred calibration depended on which stations were used to develop it. In London, average error was ", num(V$ul, 2), " ", UNIT, " when the calibration was developed using all three US stations. Excluding Rubidoux increased the error to ", num(V$l_norub, 2), " ", UNIT, ", whereas excluding Look Rock reduced it to ", num(V$l_nolook, 2), " ", UNIT, "."),
    chart_ui("which", "Average error in the UK, by US stations used", "The same type of calibration, developed with all three US stations or without one of them", tables = "corrections_elsewhere", height = "270px"),
    p("These findings suggest that the environments represented during calibration development may influence performance elsewhere. With only three US training stations, we cannot establish which characteristics determine successful transfer."),
    h2("How do faulty humidity measurements affect calibration?"),
    p("Some PurpleAir humidity sensors in London repeatedly reported 100% relative humidity during periods when other measurements indicated substantially drier conditions."),
    p("On ", V$hum$days, " days with comparable data, excluding faulty humidity measurements reduced the average error of the EPA correction from ", num(V$hum$error_before, 2), " to ", num(V$hum$error_after, 2), " ", UNIT, ". During the most affected period, June\u2013December 2021, the reduction was considerably larger, from ", num(V$hum_late$error_before, 2), " to ", num(V$hum_late$error_after, 2), " ", UNIT, "."),
    chart_ui("humidity", "Change in average error when faulty humidity is excluded", "Same days before and after. Values to the left of zero indicate improvement. Lines show 95% confidence intervals.", tables = "humidity_sensors", height = "300px"),
    p("Locally fitted calibration equations were less sensitive to these errors, possibly because their coefficients partially accommodated the faulty measurements."),
    p(class = "chart-note", "This result rests mainly on one location with a severe fault. The comparison has one day fewer than the ", V$lon_days, " London days used elsewhere on this site, because it needs both the original and the checked humidity."))),

  nav_panel("In practice", value = "means", page(
    h1("What this means in practice"),
    h2("For people who use PurpleAir measurements"),
    p(strong("Apply an appropriate correction."), " Uncorrected PurpleAir readings generally exceeded reference measurements at the stations we studied. The US EPA correction reduced average error at all ", word(nrow(overview_errors())), " stations evaluated, including both UK locations."),
    p(strong("Check humidity measurements."), " Persistent readings near 100% relative humidity during otherwise dry conditions may indicate sensor malfunction. Such errors can affect corrections that rely on humidity."),
    p(strong("Consider local aerosol conditions."), " Calibration equations may perform differently during dust events or in environments with particle characteristics that differ substantially from those encountered during calibration development."),
    h2("For people developing calibration equations"),
    p("Evaluate calibration equations using both time periods and monitoring locations excluded from model development. Good performance at familiar locations does not guarantee accurate predictions elsewhere."),
    p("The choice of training locations influenced calibration accuracy in our study. Detailed aerosol measurements helped explain sensor behavior, but incorporating these measurements into calibration equations provided inconsistent improvements in estimating ambient ", PM, "."),
    h2("What remains uncertain"),
    p("We do not yet know why our physical model predicts PurpleAir readings more accurately when smaller particles contribute more to the modeled signal. Possible explanations include differences in sensor sensitivity, particle growth in humid air and uncertainties in measured particle diameter."),
    p("Our study includes a limited number of monitoring locations. Reference instruments also have measurement uncertainties, and several analyses were exploratory. Further evaluation is needed to establish how well these findings apply to other environments."))),

  nav_panel("Methods, data and limitations", value = "about", page(
    h1("Methods, data and limitations"),
    h2("How we did the analysis"),
    p("We used daily averages of the ", PM, " value that PurpleAir labels CF=1 and compared them with reference measurements over the same hours. At the US stations of the ASCENT network we used PurpleAir monitors within 350 m of the station, so they were not always beside the research instruments. Average error on this site is the mean absolute difference from the reference."),
    p("We tested models and calibration equations on data left out of their development, either one calendar month at a time or a whole station. We call a difference clear when its 95% confidence interval excludes zero."),
    p("The physical model combines the light scattered by a sphere (Mie theory) with the share of that light the sensor records (Ouimette et al. 2024). The additional attenuation of small particles is our reconstruction from Figure 5 of that paper. The physical model predicts PurpleAir readings, whereas a calibration equation estimates reference ", PM, "."),
    h2("Terms"), tags$dl(class = "terms", unlist(lapply(names(TERMS), function(k) list(tags$dt(HTML(sub("R2", "R<sup>2</sup>", sub("PM2.5", PM, k, fixed = TRUE), fixed = TRUE))), tags$dd(HTML(gsub("PM2.5", PM, TERMS[[k]], fixed = TRUE))))), recursive = FALSE)),
    h2("Limitations"),
    p("The comparison of explaining and correcting the error includes three US stations and two in the UK. The humidity of the particles inside the sizing instruments and at the point of detection was not measured, and particle growth is modeled. In Manchester, the relationship between the sizing instrument and an independent particle counter changed during the study."),
    p("The reference instruments at both UK stations and at three US stations rely on scattered light and may share some errors with PurpleAir. The UK comparisons and the tests of the physical model were exploratory, and the pairs of stations in the transfer tests share stations and are not independent of one another."),
    h2("Results behind this site"), div(class = "table-wrap", tableOutput("status")),
    h2("Sources and licenses"),
    tags$ul(class = "sources",
      li("US particle sizes and composition: ASCENT Team (2025), NSF NCAR, ", tags$a(href = "https://doi.org/10.5065/14HK-Y327", "sizes"), " and ", tags$a(href = "https://doi.org/10.5065/0BRS-XQ16", "composition"), ", CC BY 4.0. US reference data: US EPA Air Quality System."),
      li("US PurpleAir data: PurpleAir. This site shows summaries only."),
      li("London and Manchester PurpleAir and reference data: Diez et al. (2024), QUANT, ", tags$a(href = "https://doi.org/10.5281/zenodo.10775692", "Zenodo"), ", CC BY 4.0."),
      li("Manchester particle sizes and composition: NERC and OSCA are acknowledged as the data provider. Watson (2023) and Watson, Allan and Flynn (2023), NERC EDS Centre for Environmental Data Analysis, ", tags$a(href = "https://catalogue.ceda.ac.uk/uuid/6f6366eb78c44875b2c92d3b8fe403c1", "sizes"), " and ", tags$a(href = "https://catalogue.ceda.ac.uk/uuid/8d8613a3d67a4e76adfe94c94ede6a4f", "composition"), ", ", tags$a(href = "http://www.nationalarchives.gov.uk/doc/open-government-licence/version/3/", "Open Government Licence v3.0"), ". Tables here are derived from these data and are not the provider's product."),
      li("London particle sizes and composition: \u00a9 Crown 2026 copyright Defra via ", tags$a(href = "https://uk-air.defra.gov.uk", "uk-air.defra.gov.uk"), ", licensed under the Open Government Licence."),
      li("Table Mountain: Ouimette et al. (2022), ", tags$a(href = "https://doi.org/10.5194/amt-15-655-2022", "Atmos. Meas. Tech. 15, 655"), "."),
      li("Model of the sensor: Ouimette et al. (2024), ", tags$a(href = "https://doi.org/10.1080/02786826.2023.2285935", "Aerosol Sci. Technol. 58, 1"), ". US EPA correction: Barkjohn et al. (2021), ", tags$a(href = "https://doi.org/10.5194/amt-14-4617-2021", "Atmos. Meas. Tech. 14, 4617"), "."),
      li("Map outlines: Natural Earth, public domain."), li("Code of this site: MIT License. The data keep the terms above. The code of the analyses will be added to the same repository."))))
)

server <- function(input, output, session) {
  for (x in c("sensor", "explain", "elsewhere")) local({ to <- x; observeEvent(input[[paste0("go_", to)]], nav_select("nav", to)) })
  observeEvent(input$go_small, { nav_select("nav", "model"); nav_select("model_tab", "Small particles") })
  observeEvent(input$nav, session$sendCustomMessage("top", 1), ignoreInit = TRUE)
  tab <- function(d, ...) { a <- c(...); d <- d[unname(a)]; names(d) <- names(a); d }

  chart_server("before_after", chart_before_after, function() { d <- overview_errors(); data.frame(Station = d$used_at, Days = d$days, `As reported` = num(d$before, 2), `After the EPA correction` = num(d$after, 2), check.names = FALSE) },
    function() paste0("Average error at each station before and after the US EPA correction. It falls at every station, from ", span(overview_errors()$before), " to ", span(overview_errors()$after), " micrograms per cubic meter."))

  site_table <- function(co) function() { d <- pick(TAB$sites, country = co); data.frame(Station = d$site, Place = d$place, Measured = as.character(site_role(d)), check.names = FALSE) }
  us <- chart_server("map_us", function(n) chart_map("US", input$site, n), site_table("US"), function() "Map of the stations in the United States. The table lists them.")
  uk <- chart_server("map_uk", function(n) chart_map("UK", input$site, n), site_table("UK"), function() "Map of the stations in the United Kingdom. The table lists them.")
  observeEvent(us(), updateSelectInput(session, "site", selected = us()$site)); observeEvent(uk(), updateSelectInput(session, "site", selected = uk()$site))
  output$station <- renderUI({ d <- pick(TAB$sites, site = input$site); more <- 100 * (d$ratio_median - 1); role <- p(d$role)
    if (is.na(d$ratio_median)) return(tagList(p(strong(d$site), ", ", d$place, "."), role))
    tagList(p(strong(d$site), ", ", d$place, ". On the median day, the PurpleAir reading was ", strong(paste0(num(abs(more), 0), "% ", if (more >= 0) "higher" else "lower")), " than the reference measurement. PurpleAir readings were below the reference on ", pct(d$share_of_days_reading_low), " of the ", d$days, " days evaluated."),
      p("Of the combined mass of organic aerosol, sulfate and nitrate, ", pct(d$organics), " was organic aerosol, ", pct(d$sulfate), " was sulfate and ", pct(d$nitrate), " was nitrate on average."), role) })
  chart_server("ratio", function(n) chart_ratio(input$site, n), function() { d <- sites_with_ratio(); data.frame(Station = d$site, Days = d$days, `5%` = num(d$ratio_q05, 2), `25%` = num(d$ratio_q25, 2), Median = num(d$ratio_median, 2), `75%` = num(d$ratio_q75, 2), `95%` = num(d$ratio_q95, 2), check.names = FALSE) },
    function() paste("Daily PurpleAir reading divided by the reference. The median ranges from", span(V$ratio, num, 2), "across stations."))
  chart_server("mix", chart_mix, function() { d <- sites_with_ratio(); data.frame(Station = d$site, `Organic aerosol` = pct(d$organics), Sulfate = pct(d$sulfate), Nitrate = pct(d$nitrate), check.names = FALSE) }, function() paste("Shares of organics, sulfate and nitrate by station. Organics are the largest part everywhere. Nitrate is highest at Rubidoux,", pct(V$nitrate_rub)))

  chart_server("response", function(n) chart_response(input$diameter, n), function() { x <- c(.1, .15, .2, .25, .3, .4, .5, .7, 1, 1.5, 2, 2.5); m <- max(TAB$response_curve$with_loss); data.frame(`Diameter (um)` = num(x, 2), `With additional attenuation` = pct(response_at(x) / m), `No additional attenuation` = pct(response_at(x, "without_loss") / m), check.names = FALSE) },
    function() paste0("Response of the sensor by particle diameter. It peaks near ", num(V$peak, 1), " micrometers and is ", pct(V$at2), " of the peak at 2 micrometers."))
  output$diameter_text <- renderUI({ x <- response_at(input$diameter) / max(TAB$response_curve$with_loss); p(class = "readout", "For the same total particle volume, the predicted sensor response at ", num(input$diameter, 2), " ", UM, " is ", strong(if (x < .005) "less than 1%" else pct(x)), " of the maximum modeled response.") })
  chart_server("seen", function(n) chart_seen(input$seen_site, n), function() { d <- pick(TAB$typical_sizes, site = input$seen_site); s <- d$volume_share * response_at(d$diameter_um); g <- cut(d$diameter_um, c(0, .1, .2, .3, .4, .7), c("0.05 to 0.1", "0.1 to 0.2", "0.2 to 0.3", "0.3 to 0.4", "0.4 to 0.6")); data.frame(`Diameter (um)` = levels(g), `Share of volume` = pct(tapply(d$volume_share, g, sum) / sum(d$volume_share)), `Share of signal` = pct(tapply(s, g, sum) / sum(s)), check.names = FALSE) },
    function() paste("Particle volume and modeled signal by diameter at", input$seen_site, "on a typical day. The signal comes mostly from particles above 0.25 micrometers."))
  relative <- reactive(mix_signal(input$center, input$spread) / mix_signal(REF_MIX[["center"]], REF_MIX[["spread"]]))
  output$mix_text <- renderUI({ k <- round(100 * (relative() - 1)); p(class = "readout", "For the same particle mass, the predicted optical signal is ", if (k == 0) strong("the same as") else tagList(strong(paste0(abs(k), "% ", if (k > 0) "higher" else "lower")), " than"), " that of the comparison distribution.") })
  chart_server("mixes", function(n) chart_mixes(input$center, input$spread, n), function() data.frame(Distribution = c("Your distribution", "Comparison"), `Median diameter (um)` = num(c(input$center, REF_MIX[["center"]]), 2), Spread = num(c(input$spread, REF_MIX[["spread"]]), 1), `Relative optical signal` = num(c(relative(), 1), 2), check.names = FALSE), function() paste("Two particle size distributions with equal mass. Yours has", num(relative(), 2), "times the predicted optical signal of the comparison."))

  chart_server("local", chart_local, function() { d <- pick(TAB$model_local, predictor = c("Weather only", PRED, MODELS[5])); w <- reshape(d[c("site", "days", "predictor", "explained")], idvar = c("site", "days"), timevar = "predictor", direction = "wide"); names(w) <- sub("^explained[.]", "", names(w)); names(w)[1:3] <- c("Site", "Days", "Humidity and temperature only"); w[-(1:2)] <- lapply(w[-(1:2)], pct, 1); w },
    function() paste0("Variation in daily readings explained at six sites. The physical model explains ", range_pct(V$model), ", and total particle volume ", range_pct(V$volume), "."))
  chart_server("midpoint", chart_midpoint, function() { d <- TAB$small_particles; d <- d[round(d$midpoint_um * 1000) %in% seq(150, 320, 10), ]; a <- d[d$growth, ]; b <- d[!d$growth, ]; f <- function(x) paste0(signed(100 * (x - 1), 1), "%"); data.frame(`Midpoint (um)` = num(a$midpoint_um, 2), `Particle growth included` = f(a$relative_error), `Particle growth left out` = f(b$relative_error[match(a$midpoint_um, b$midpoint_um)]), check.names = FALSE) },
    function() paste("Error compared with no additional attenuation, by assumed midpoint. With particle growth included, it is lowest near", num(V$mid, 2), "micrometers and rises for larger midpoints."))
  chart_server("transfer", function(n) chart_transfer(input$offset == "yes", input$transfer_model, n), function() { d <- pick(TAB$model_transfer, predictor = input$transfer_model, weather_terms = FALSE); data.frame(`Fitted at` = d$fitted_at, `Used at` = d$used_at, `Without local adjustment` = num(d$error_unchanged, 2), `Offset corrected` = num(d$error_offset_removed, 2), `Fitted at the site` = num(d$error_fitted_locally, 2), check.names = FALSE) },
    function() paste0("Error when the relationship fitted at one of six stations is used at another, for: ", input$transfer_model, ". The table has the values."))
  output$midpoints <- renderTable({ d <- TAB$small_particles_by_place; tested <- range(TAB$small_particles$midpoint_um); show <- function(lo, hi) ifelse(lo <= tested[1] & hi >= tested[2], "No limit identified", paste(num(lo, 3), "to", num(hi, 3)))
    o <- data.frame(Location = c(d$site, "Combined"), Days = c(d$days, ""), `Best midpoint (um)` = num(c(d$best, V$mid), 3), `Similar performance (um)` = c(show(d$lowest, d$highest), show(V$mid_lo, V$mid_hi)), check.names = FALSE); names(o) <- sub("(um)", "(&micro;m)", names(o), fixed = TRUE); o }, spacing = "s", sanitize.colnames.function = identity)
  output$transfer_models <- renderTable({ d <- TAB$model_transfer; d <- d[!d$weather_terms | d$predictor == MODELS[1], ]; k <- ifelse(d$weather_terms, "Physical model with humidity and temperature terms", d$predictor); f <- function(v) num(tapply(v, factor(k, c(MODELS[c(2, 1, 3, 4, 5)], "Physical model with humidity and temperature terms")), mean), 2)
    data.frame(Model = c(MODELS[c(2, 1, 3, 4, 5)], "Physical model with humidity and temperature terms"), `Used unchanged` = f(d$error_unchanged), `Offset corrected` = f(d$error_offset_removed), `Fitted locally` = f(d$error_fitted_locally), check.names = FALSE) }, spacing = "s")
  output$transfer_text <- renderUI({ k <- input$transfer_model; d <- pick(TAB$model_transfer, predictor = k, weather_terms = FALSE); name <- if (k == MODELS[1]) "the physical model" else if (k == MODELS[2]) "total particle volume" else paste0("the p", substring(k, 2))
    d_worse <- sum(d$vs_lo > 0); start <- paste0(toupper(substr(name, 1, 1)), substring(name, 2))
    tagList(p("After removing the average offset at each destination station, the prediction error of ", name, " decreased from ", strong(num(mean(d$error_unchanged), 2)), " to ", strong(num(mean(d$error_offset_removed), 2)), " on the natural-log scale, close to the error of ", num(mean(d$error_fitted_locally), 2), " obtained by fitting the model locally."),
      if (k == MODELS[2]) p("Day-to-day variation therefore also transfers well with total particle volume alone, and this result is not specific to the physical model.")
      else p(start, " predicted day-to-day variation more accurately than total particle volume in ", sum(d$vs_hi < 0), " of the ", nrow(d), " comparisons and was ", if (d_worse == 0) "not clearly less accurate in any." else paste0("clearly less accurate in ", d_worse, "."))) })
  output$elsewhere_text <- renderUI(if (input$group == "US") tagList(
    p("Across ", word(sum(TAB$corrections_elsewhere$fitted_at == "The other four US stations" & TAB$corrections_elsewhere$method == "No correction")), " US stations, uncorrected PurpleAir measurements differed from reference measurements by approximately ", num(V$raw, 1), " ", UNIT, " on average. The national EPA correction reduced this error to approximately ", num(V$epa, 1), " ", UNIT, ". Calibration equations developed at the other four stations had an average error of approximately ", num(V$other, 1), " ", UNIT, "."),
    p("Adding chemical composition increased average error to approximately ", num(V$other_mix, 1), " ", UNIT, ". Most of this increase occurred at Rubidoux, where nitrate accounted for ", pct(V$nitrate_rub), " of the combined mass of organics, sulfate and nitrate, substantially more than at the other US stations.")) else tagList(
    p("Calibration equations transferred between Manchester and London performed similarly to equations developed locally. A correction developed at three US stations also produced comparable average errors at both UK locations."),
    p("Adding chemical composition did not consistently improve these predictions. The national US EPA correction also performed well in London, with an average error of ", num(V$epa_london, 2), " ", UNIT, ", compared with ", num(V$ul, 2), " ", UNIT, " for the calibration developed at the three US stations.")))

  added_table <- function(q) function() { d <- pick(TAB$explain_and_correct, question = q); f <- if (q == "explain") function(x) num(100 * x, 0) else function(x) num(x, 2); data.frame(Place = d$site, Days = d$days, Added = d$added, Without = f(d$without), With = f(d$with), Change = f(d$change), `95% interval` = paste(f(d$lo), "to", f(d$hi)), check.names = FALSE) }
  chart_server("explain", function(n) chart_added("explain", n), added_table("explain"), function() "Added variation explained by particle size, composition and both, with 95% intervals. The table has the values.")
  chart_server("correct", function(n) chart_added("correct", n), added_table("correct"), function() "Change in the error of corrected readings when particle size, composition or both are added, with 95% intervals. The table has the values.")
  chart_server("elsewhere", function(n) chart_elsewhere(input$group, n), function() { d <- elsewhere_rows(input$group); m <- c("No correction", METHOD); m <- m[m %in% d$method]; r <- unique(d$row); o <- data.frame(Station = r); for (k in m) { x <- pick(d, method = k); v <- x$error[match(r, x$row)]; o[[k]] <- ifelse(is.na(v), "", num(v, 2)) }; o },
    function() "Average error of each correction at each station. The table has the values.")
  chart_server("which", chart_which_stations, function() { d <- pick(TAB$corrections_elsewhere, method = METHOD[2], fitted_at = c("Three US stations", "US stations without Rubidoux", "US stations without Look Rock")); data.frame(`Developed with` = d$fitted_at, `Used in` = d$used_at, Error = num(d$error, 2), check.names = FALSE) }, function() paste("Error of a US correction in London:", num(V$ul, 2), "with three stations,", num(V$l_norub, 2), "without Rubidoux and", num(V$l_nolook, 2), "without Look Rock."))
  chart_server("humidity", chart_humidity, function() { d <- TAB$humidity_sensors; data.frame(Place = d$site, Days = d$days, Change = d$change_made, Before = num(d$error_before, 2), After = num(d$error_after, 2), Difference = num(d$change, 2), `95% interval` = paste(num(d$lo, 2), "to", num(d$hi, 2)), check.names = FALSE) }, function() paste("Removing faulty humidity sensors lowered the error of the EPA correction in London by", num(abs(V$hum$change), 2), "micrograms per cubic meter."))
  output$status <- renderTable({ d <- TAB$status; data.frame(Result = d$about, State = d$state, `Results from` = d$results_from, Note = d$note, check.names = FALSE) }, na = "")
}
shinyApp(ui, server)
