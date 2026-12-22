# R code for chapter: 03-data-visualization.qmd
# From '(Mostly) Clinical Epidemiology with R' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-vis
#| include: false
# Shared setup, sourced at the top of every chapter --------------------------
knitr::opts_chunk$set(
  echo      = TRUE,      # code is part of the text: show it
  message   = FALSE,
  warning   = FALSE,
  fig.align = "center",
  fig.retina = 2,
  out.width = "85%"
)
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(knitr)
})
theme_set(theme_minimal(base_size = 13))
options(dplyr.summarise.inform = FALSE)


## -----------------------------------------------------------------------------
#| label: packages-vis
#| message: false
# install.packages(c("dplyr", "tidyr", "maps", "purrr", "ggplot2", "patchwork", "scales",
#                    "dslabs", "HistData", "gapminder", "sf", "terra", "knitr"))
library(dplyr)       # data manipulation
library(tidyr)       # pivot_longer(), uncount()
library(maps)        # borders of the states of the USA
library(purrr)       # map2(), pmap(), list_rbind(), loaded after maps as both have a map()
library(ggplot2)     # figures
library(patchwork)   # several graphs in one figure
library(scales)      # labels of the axes
library(dslabs)      # data sets gapminder, heights, murders, nyc_regents_scores
library(HistData)    # historical data sets of Nightingale and Snow
library(sf)          # reads map files of points and lines
library(terra)       # reads map files that are images
library(knitr)       # kable() tables

theme_set(theme_minimal(base_size = 13))    # the look of all graphs in this chapter

# Colour-blind safe colours (Okabe and Ito) that are used in the whole chapter
blue <- "#0072B2"; orange <- "#D55E00"; sky <- "#56B4E9"
continent_colours <- c(Africa = "#D55E00", Americas = "#E69F00", Asia = "#0072B2",
                       Europe = "#009E73", Oceania = "#CC79A7")

# function(x) { } makes a new function, and x is what we give it.
# fmt() takes a number and a number of decimals and returns it as text, 1.50 and not 1.5.
fmt <- function(x, d = 1) formatC(x, format = "f", digits = d, big.mark = ",")


## -----------------------------------------------------------------------------
#| label: fig-vis-rose
#| fig-cap: "Classic epidemiology visualizations - Nightingale's rose, redrawn from the data in the HistData package. All wedges start at the centre and overlap, and the area of each wedge is proportional to the annual death rate. The colours follow the original (blue, red and black), adapted for colour-blind readers."
#| fig-alt: "Two circular diagrams with one wedge per month. In the first, April 1854 to March 1855, the blue wedges for disease are by far the largest, with a peak in January 1855. In the second, April 1855 to March 1856, all wedges are much smaller."
#| fig-width: 9
#| fig-height: 6
#| out-width: "100%"
#| code-fold: true
rose <- Nightingale |>
  select(Date, Month, Disease = Disease.rate, Wounds = Wounds.rate, Other = Other.rate) |>
  pivot_longer(c(Disease, Wounds, Other), names_to = "Cause", values_to = "Rate") |>
  mutate(Period = ifelse(Date < as.Date("1855-04-01"),
                         "April 1854 to March 1855", "April 1855 to March 1856"),
         Month = factor(Month, levels = month.abb[c(4:12, 1:3)], ordered = FALSE),
         Cause = factor(Cause, levels = c("Disease", "Wounds", "Other"),
                        labels = c("Zymotic (infectious) diseases",
                                   "Wounds", "All other causes"))) |>
  arrange(desc(Rate))                       # the largest wedge is drawn first, at the back

ggplot(rose, aes(Month, Rate, fill = Cause)) +
  geom_col(width = 1, position = "identity", colour = "white", linewidth = 0.2) +
  scale_y_sqrt(limits = c(0, NA), expand = c(0, 0)) +  # radius = square root, so area = rate
  coord_polar(start = 3 * pi / 2) +         # April starts at 9 o'clock, as in the original
  facet_wrap(~ Period) +
  scale_fill_manual(values = c(sky, orange, "grey20")) +
  labs(x = NULL, y = NULL, fill = NULL) +
  theme(axis.text.y = element_blank(), panel.grid = element_blank(),
        axis.text.x = element_text(size = 9), panel.spacing = unit(0, "lines"),
        plot.margin = margin(0, 0, 0, 0), legend.position = "bottom")


## -----------------------------------------------------------------------------
#| label: tbl-vis-rose
#| tbl-cap: "Deaths of British soldiers in the Crimean War by cause."
bind_rows(
  Nightingale |> summarise(Period = "April 1854 to March 1856",
                           across(c(Disease, Wounds, Other), sum)),
  Nightingale |> filter(Date %in% as.Date(c("1854-11-01", "1855-09-01"))) |>
    transmute(Period = paste(Month, Year), Disease, Wounds, Other)) |>
  kable(format.args = list(big.mark = ","))


## -----------------------------------------------------------------------------
#| label: fig-vis-minard
#| fig-cap: "Classic visualizations - Napoleon's 1812 Russian campaign, redrawn after Charles Joseph Minard (1869). The width of the band is proportional to the number of men, given in thousands for some places. The lower graph gives the temperature during the retreat, in degrees Réaumur (one degree Réaumur is 1.25 degrees Celsius)."
#| fig-alt: "A wide light orange band runs from Kowno in the west to Moscow in the east and becomes steadily narrower, from 340 to 100 thousand men. A thin black band returns from Moscow, falls from 50 to 28 thousand men at the Berezina and ends with 10 thousand. A line below shows the temperature falling to minus 30 degrees."
#| fig-width: 10
#| fig-height: 5.6
#| out-width: "100%"
#| code-fold: true
# The package keeps two groups of the retreat apart after they joined at Bobr. We put them
# together, as Minard did, with the numbers that he printed (50,000 before the river,
# 28,000 after it, and 10,000 at the end).
march <- Minard.troops |>
  filter(!(group == 2 & direction == "R" & long < 29.2)) |>
  mutate(survivors = case_when(
    group == 1 & direction == "R" & long == 29.2 ~ 50000,
    group == 1 & direction == "R" & long %in% c(28.5, 28.3) ~ 28000,
    group == 1 & direction == "R" & long %in% c(24.2, 24.1) ~ 10000,
    .default = survivors)) |>
  group_by(group, direction) |>
  mutate(xend = lead(long), yend = lead(lat)) |>      # each piece goes to the next position
  ungroup() |>
  filter(!is.na(xend))

places <- tribble(~x, ~y, ~label,
  24.4, 54.95, "340", 36.4, 55.95, "100", 29.0, 54.05, "50", 27.9, 54.10, "28", 23.8, 54.25, "10",
  23.2, 54.95, "Kowno", 32.2, 55.2, "Smolensk", 37.6, 56.15, "Moscow", 28.5, 53.8, "Berezina")

p_march <- ggplot(march) +
  geom_segment(aes(long, lat, xend = xend, yend = yend, linewidth = survivors,
                   colour = direction), lineend = "round") +
  geom_text(data = places, aes(x, y, label = label), size = 4) +
  scale_linewidth(range = c(0, 17), limits = c(0, 340000), guide = "none") +
  scale_colour_manual(values = c(A = "#F0C592", R = "grey15"),
                      labels = c("Advance", "Retreat"), name = NULL) +
  guides(colour = guide_legend(override.aes = list(linewidth = 4))) +
  coord_cartesian(xlim = c(22.9, 38.2)) + theme_void(base_size = 13) + theme(legend.position = "top")

p_cold <- ggplot(Minard.temp, aes(long, temp)) + geom_line(colour = blue) + geom_point(colour = blue) +
  coord_cartesian(xlim = c(22.9, 38.2)) +
  labs(x = "Longitude (degrees east)", y = "Temperature")

p_march / p_cold + plot_layout(heights = c(3, 1))


## -----------------------------------------------------------------------------
#| label: tbl-vis-heights
#| tbl-cap: "Mean and standard error of the self-reported height, in inches."
height_summary <- heights |>
  group_by(sex) |>
  summarise(mean = mean(height), se = sd(height) / sqrt(n()))

height_summary |> kable(digits = 1, col.names = c("Sex", "Mean", "Standard error"))


## -----------------------------------------------------------------------------
#| label: fig-vis-bad
#| fig-cap: "Poor presentation - bar plot of the mean height, with an error bar of one standard error."
#| fig-alt: "Two solid blue bars on a grey background that start at zero. The bar for men is slightly higher than the bar for women. The error bars are almost invisible."
#| fig-width: 5
#| fig-height: 3.6
#| out-width: "55%"
ggplot(height_summary, aes(sex, mean)) +
  geom_col(fill = "blue", colour = "black", width = 0.5) +
  geom_errorbar(aes(ymin = mean, ymax = mean + se), width = 0.25) +
  labs(x = "Sex", y = "Height in inches") +
  theme(panel.background = element_rect(fill = "grey75"),
        panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
        panel.grid.major.y = element_line(colour = "black"))


## -----------------------------------------------------------------------------
#| label: fig-vis-better
#| fig-cap: "Improved presentation of the same data. A, histograms. B, box plots with one point per person. The box holds the middle half of the data and the line in the box is the median."
#| fig-alt: "Left, two histograms, one above the other, with the men shifted to the right of the women and a large overlap. Right, two box plots with all the individual points, including a few extreme heights in both groups."
#| fig-width: 9.5
#| fig-height: 4.2
#| out-width: "100%"
p_hist <- ggplot(heights, aes(height)) +
  geom_histogram(aes(y = after_stat(density)), binwidth = 1, fill = blue, colour = "white") +
  facet_grid(rows = vars(sex)) +            # one row per sex, on the same axis
  labs(x = "Height in inches", y = "Density")

set.seed(1)                                 # the jitter is random
p_box <- ggplot(heights, aes(sex, height)) +
  geom_boxplot(outlier.shape = NA) +        # the outliers are already shown as points
  geom_jitter(width = 0.12, height = 0, alpha = 0.25, colour = blue) +
  labs(x = "Sex", y = "Height in inches")

p_hist + p_box + plot_annotation(tag_levels = "A")


## -----------------------------------------------------------------------------
#| label: fig-vis-pie
#| fig-cap: "The same six percentages, shares of the smartphone market in the United States in the third quarter of 2007. A, tilted three-dimensional pie chart. B, bar plot."
#| fig-alt: "Left, a tilted pie chart with a thick front edge in which the Apple slice is at the front. Right, horizontal bars sorted by size, RIM 39.0, Other 21.2, Apple 19.5, Palm 9.8, Motorola 7.4 and Nokia 3.1 percent."
#| fig-width: 9.5
#| fig-height: 3.4
#| out-width: "100%"
#| code-fold: true
phones <- tibble(company = c("RIM", "Apple", "Palm", "Motorola", "Nokia", "Other"),
                 percent = c(39.0, 19.5, 9.8, 7.4, 3.1, 21.2)) |>
  mutate(end = 2 * pi * cumsum(percent) / 100,      # angle where the slice ends
         start = lag(end, default = 0))             # and where it starts, from 12 o'clock
tilt <- 0.5                                         # height / width of the tilted circle
edge <- 0.3                                         # thickness of the pie

# slice_top() takes the two angles of a slice and returns the outline of its upper surface.
slice_top <- function(company, start, end) {
  a <- seq(start, end, length.out = 200)
  tibble(company, x = c(0, sin(a)), y = c(0, tilt * cos(a)))
}
# slice_edge() returns the outline of the part of the edge that is visible,
# which exists only at the front, between the angles pi/2 and 3*pi/2.
slice_edge <- function(company, start, end) {
  a1 <- max(start, pi / 2); a2 <- min(end, 3 * pi / 2)
  if (a1 >= a2) return(NULL)
  a <- seq(a1, a2, length.out = 200)
  tibble(company, x = c(sin(a), rev(sin(a))), y = c(tilt * cos(a), rev(tilt * cos(a)) - edge))
}
slices <- select(phones, company, start, end)
# pmap() applies a function to each row, and list_rbind() stacks the results in one table
tops   <- pmap(slices, slice_top)  |> list_rbind()
edges  <- pmap(slices, slice_edge) |> list_rbind()

# polygon_area() takes the corners of a shape and returns its area (shoelace formula).
polygon_area <- function(x, y) abs(sum(x * c(y[-1], y[1]) - c(x[-1], x[1]) * y)) / 2
visible <- bind_rows(tops |> group_by(company) |> summarise(area = polygon_area(x, y)),
                     edges |> group_by(company) |> summarise(area = polygon_area(x, y))) |>
  group_by(company) |> summarise(area = sum(area)) |>
  mutate(ink = 100 * area / sum(area))              # percentage of the coloured area

phone_colours <- c(RIM = "#0072B2", Apple = "#009E73", Palm = "#E69F00",
                   Motorola = "#D55E00", Nokia = "#CC79A7", Other = "#999999")
pie_labels <- phones |>
  mutate(mid = (start + end) / 2, x = 1.25 * sin(mid),
         y = 1.25 * tilt * cos(mid) - ifelse(cos(mid) < 0, edge, 0))

p_pie <- ggplot() +
  geom_polygon(data = edges, aes(x, y, group = company, fill = company)) +
  geom_polygon(data = edges, aes(x, y, group = company), fill = "black", alpha = 0.3) +
  geom_polygon(data = tops, aes(x, y, group = company, fill = company),
               colour = "white", linewidth = 0.3) +
  geom_text(data = pie_labels, aes(x, y, label = company), size = 4) +
  scale_fill_manual(values = phone_colours, guide = "none") +
  coord_equal(xlim = c(-1.45, 1.4), ylim = c(-1, 0.72), clip = "off") + theme_void()

p_bar <- ggplot(phones, aes(percent, reorder(company, percent), fill = company)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = paste0(fmt(percent), "%")), hjust = -0.15, size = 4) +
  scale_fill_manual(values = phone_colours, guide = "none") +
  scale_x_continuous(limits = c(0, 45)) +
  labs(x = "Percentage of the market", y = NULL)

p_pie + p_bar + plot_layout(widths = c(1.3, 1)) + plot_annotation(tag_levels = "A")


## -----------------------------------------------------------------------------
#| label: tbl-vis-pie
#| tbl-cap: "True percentage of each company, and percentage of the coloured area that its slice occupies in the tilted pie chart."
phones |>
  left_join(visible, by = "company") |>
  arrange(desc(percent)) |>
  transmute(Company = company, `True percentage` = fmt(percent),
            `Percentage of the coloured area` = fmt(ink)) |>
  kable(align = "lrr")


## -----------------------------------------------------------------------------
#| label: vis-pie-numbers
#| include: false
ink <- setNames(visible$ink, visible$company)


## -----------------------------------------------------------------------------
#| label: fig-vis-steps
#| fig-cap: "A graph built in four steps, with data for 142 countries in 2007."
#| fig-alt: "Four panels. The first has only two empty axes. The second has black points. In the third the points have a colour for the continent and a size for the population. The fourth also has a dotted curve that rises quickly and then flattens."
#| fig-width: 9.5
#| fig-height: 7
#| out-width: "100%"
dat <- gapminder::gapminder |> filter(year == 2007)      # one row per country

step1 <- ggplot(dat, aes(x = gdpPercap, y = lifeExp))    # data and axes only
step2 <- step1 + geom_point()                            # one point per country
step3 <- step1 +                                         # colour and size carry information
  geom_point(aes(size = pop, colour = continent), alpha = 0.5) +
  scale_size_area(guide = "none", max_size = 10) +
  scale_colour_manual(values = continent_colours)
step4 <- step3 +                                         # a regression line
  stat_smooth(formula = y ~ log10(x), method = "lm", se = FALSE,
              linewidth = 0.5, colour = "black", linetype = "dotted")

# a list of parts can also be added to a graph
legend_below <- list(theme(legend.position = "bottom"), guides(colour = guide_legend(nrow = 2)))

(step1 + ggtitle("1. Data and aesthetics")) + (step2 + ggtitle("2. Add a geom")) +
  (step3 + labs(title = "3. Add colour and size", colour = NULL) + legend_below) +
  (step4 + labs(title = "4. Add a stat", colour = NULL) + legend_below)


## -----------------------------------------------------------------------------
#| label: fig-vis-gapminder
#| fig-cap: "Life expectancy and GDP per person in 142 countries in 2007. The area of each bubble is proportional to the population. The dotted line is a linear regression of life expectancy on the logarithm of GDP per person, with each country counted equally."
#| fig-alt: "Bubble chart. Life expectancy rises steeply with GDP per person up to about 10,000 dollars and then slowly. Most African countries are at the lower left and most European countries at the upper right."
#| fig-width: 8
#| fig-height: 5.5
#| out-width: "95%"
un_graph <- ggplot(dat, aes(x = gdpPercap, y = lifeExp)) +
  geom_point(aes(size = pop, colour = continent), alpha = 0.5) +
  stat_smooth(formula = y ~ log10(x), method = "lm", se = FALSE,
              linewidth = 0.5, colour = "black", linetype = "dotted") +
  scale_size_area(guide = "none", max_size = 15) +
  scale_x_continuous(labels = scales::label_dollar(), breaks = seq(0, 50000, by = 10000)) +
  scale_colour_manual(values = continent_colours, name = NULL) +
  labs(x = "GDP per person (inflation-adjusted international dollars)",
       y = "Life expectancy at birth (years)",
       title = "Gapminder data from 2007", caption = "Data from the gapminder package") +
  guides(colour = guide_legend(override.aes = list(size = 4))) +  # larger dots in the legend
  theme_minimal(base_size = 13)              # not needed here, as we set it at the start

un_graph
# to save your figure
# ggsave("un_graph.png", un_graph, width = 8, height = 5.5, dpi = 300)


## -----------------------------------------------------------------------------
#| label: fig-vis-log
#| fig-cap: "The same data as in the previous graph with a logarithmic axis for GDP per person."
#| fig-alt: "Bubble chart with a logarithmic horizontal axis. The bubbles are spread evenly and follow a rising straight dotted line, with several African countries far below the line."
#| fig-width: 8
#| fig-height: 5
#| out-width: "90%"
ggplot(dat, aes(x = gdpPercap, y = lifeExp)) +
  geom_point(aes(size = pop, colour = continent), alpha = 0.5) +
  stat_smooth(formula = y ~ x, method = "lm", se = FALSE,
              linewidth = 0.5, colour = "black", linetype = "dotted") +
  scale_size_area(guide = "none", max_size = 15) +
  scale_x_log10(labels = scales::label_dollar(accuracy = 1),
                breaks = c(300, 1000, 3000, 10000, 30000)) +
  scale_colour_manual(values = continent_colours, name = NULL) +
  labs(x = "GDP per person (international dollars, logarithmic axis)",
       y = "Life expectancy at birth (years)") +
  guides(colour = guide_legend(override.aes = list(size = 4)))


## -----------------------------------------------------------------------------
#| label: tbl-vis-slope
#| tbl-cap: "Linear regression of life expectancy on the base 10 logarithm of GDP per person, 142 countries, 2007."
fit_log <- lm(lifeExp ~ log10(gdpPercap), data = dat)
tibble(Quantity = c("Difference in life expectancy for a GDP that is 10 times higher (years)",
                    "R squared (share of the variation that the line explains)"),
       Value = c(fmt(coef(fit_log)[2]), fmt(summary(fit_log)$r.squared, 2))) |>
  kable(align = "lr")


## -----------------------------------------------------------------------------
#| label: vis-animated-code
#| eval: false
## # The film in the book was made with ggplot2 3.4.4 and gganimate 1.0.8. Its images were joined
## # with the program ffmpeg and not with gifski. gganimate 1.0.8 gave empty images with
## # ggplot2 4.0.5, and we have not tested the code with newer versions of gganimate.
## library(gganimate)
## un_plot <- ggplot(gapminder::gapminder, aes(x = gdpPercap, y = lifeExp)) +
##   geom_point(aes(size = pop, colour = continent, group = country), alpha = 0.5) +
##   stat_smooth(formula = y ~ log10(x), method = "lm", se = FALSE,
##               linewidth = 0.5, colour = "black", linetype = "dotted") +
##   scale_size_area(guide = "none", max_size = 15) +
##   scale_x_continuous(labels = scales::label_dollar()) +
##   scale_colour_manual(values = continent_colours, name = NULL) +
##   guides(colour = guide_legend(override.aes = list(size = 4))) +
##   theme_minimal(base_size = 13) +
##   # gganimate code
##   labs(x = "GDP per person (inflation-adjusted international dollars)",
##        y = "Life expectancy at birth (years)",
##        title = "Year {frame_time}", caption = "Data from the gapminder package") +
##   transition_time(year) +      # year decides which data are shown at each moment
##   ease_aes("linear") +         # constant speed between two years with data
##   enter_fade() + exit_fade()   # countries that appear or disappear would fade in or out
## 
## animate(un_plot, nframes = 100, fps = 10, width = 750, height = 450)
## # anim_save("gapminder.gif")


## -----------------------------------------------------------------------------
#| label: fig-vis-animated
#| echo: false
#| out-width: "95%"
#| fig-cap: "Animated graph of life expectancy and GDP per person, from 1952 to 2007. Data exist every 5 years, and the positions between these years are interpolated."
#| fig-alt: "Animation in which the bubbles for the countries move upward and to the right between 1952 and 2007, the African countries less than the others."
knitr::include_graphics("images/vis_gapminder.gif")


## -----------------------------------------------------------------------------
#| label: tbl-vis-quiz
#| tbl-cap: "Infant mortality per 1,000 live births in 2015 for the five pairs of countries."
# compare_2() takes two country names, looks up their infant mortality in 2015,
# and returns the two rates, the country with the higher rate and the ratio of the rates.
compare_2 <- function(x, y) {
  rates <- dslabs::gapminder |> filter(year == 2015, country %in% c(x, y))
  rate_x <- rates$infant_mortality[rates$country == x]
  rate_y <- rates$infant_mortality[rates$country == y]
  tibble(Pair = paste(x, "and", y), `First country` = rate_x, `Second country` = rate_y,
         `Higher mortality` = ifelse(rate_x > rate_y, x, y),
         `Ratio, higher / lower` = max(rate_x, rate_y) / min(rate_x, rate_y))
}

quiz <- map2(c("Sri Lanka", "Poland", "Malaysia", "Pakistan", "Thailand"),
             c("Turkey", "South Korea", "Russia", "Vietnam", "South Africa"),
             compare_2) |>
  list_rbind()                              # stacks the five rows in one table
kable(quiz, digits = 1)


## -----------------------------------------------------------------------------
#| label: fig-vis-europe
#| fig-cap: "Infant mortality (A) and life expectancy (B) against fertility in the countries of Asia and Europe, 1962 to 2012. Each point is a country."
#| fig-alt: "Two rows of four panels. In 1962 the points of the European countries are in a tight group with low mortality and long life, and the Asian countries are widely spread with higher mortality. By 2012 the Asian points have moved toward the European group and the two groups overlap."
#| fig-width: 9.5
#| fig-height: 7
#| out-width: "100%"
asia_europe <- dslabs::gapminder |>
  filter(continent %in% c("Asia", "Europe"), year %in% c(1962, 1980, 1990, 2012))

p_infant <- ggplot(asia_europe, aes(fertility, infant_mortality, colour = continent)) +
  geom_point(aes(shape = continent), alpha = 0.7, na.rm = TRUE) +   # countries without data are left out
  facet_grid(cols = vars(year)) +
  scale_colour_manual(values = continent_colours, name = NULL) +
  scale_shape_manual(values = c(Asia = 16, Europe = 17), name = NULL) +
  labs(x = "Children per woman", y = "Infant deaths per 1,000 births",
       title = "Infant mortality over time") +
  theme_bw()

p_life <- p_infant +                                # same graph with another y variable
  aes(y = life_expectancy) +
  labs(y = "Life expectancy (years)", title = "Life expectancy over time")

(p_infant + theme(legend.position = "none")) / (p_life + theme(legend.position = "bottom")) +
  plot_annotation(tag_levels = "A")         # one legend, below the second graph


## -----------------------------------------------------------------------------
#| label: tbl-vis-heuristic
#| tbl-cap: "Median infant mortality per 1,000 live births, and the percentage of all pairs of one European and one Asian country in which the European country does better. A tie counts as one half."
# percent_better() takes the values of Europe and Asia, compares every European country
# with every Asian country, and returns the percentage of pairs won by Europe.
percent_better <- function(europe, asia) {
  # outer() takes two lists and returns a table with the difference for every possible pair
  difference <- outer(europe, asia, "-")            # positive if Europe is higher
  100 * (mean(difference > 0, na.rm = TRUE) + 0.5 * mean(difference == 0, na.rm = TRUE))
}

heuristic <- asia_europe |>
  group_by(Year = year) |>
  summarise(
    n_asia   = sum(continent == "Asia" & !is.na(infant_mortality)),
    n_europe = sum(continent == "Europe" & !is.na(infant_mortality)),
    m_asia   = median(infant_mortality[continent == "Asia"], na.rm = TRUE),
    m_europe = median(infant_mortality[continent == "Europe"], na.rm = TRUE),
    # the minus sign is needed because a low infant mortality is better
    infant = percent_better(-infant_mortality[continent == "Europe"],
                            -infant_mortality[continent == "Asia"]),
    life   = percent_better(life_expectancy[continent == "Europe"],
                            life_expectancy[continent == "Asia"]))
heuristic |>
  transmute(Year, `Median, Asia (countries)` = paste0(fmt(m_asia), " (", n_asia, ")"),
            `Median, Europe (countries)` = paste0(fmt(m_europe), " (", n_europe, ")"),
            `Europe better, infant mortality` = paste0(fmt(infant, 0), "%"),
            `Europe better, life expectancy` = paste0(fmt(life, 0), "%")) |>
  kable(align = "rrrrr")


## -----------------------------------------------------------------------------
#| label: fig-vis-quick
#| fig-cap: "Data visualization for a quick understanding of data. A, infant mortality and fertility by country in 2012. B, population of the states of the USA and the District of Columbia in 2010. C, self-reported heights. D, gun murders per 100,000 people in 2010, with the South as defined by the Census Bureau. The District of Columbia has the highest rate (16.5) but is too small to see."
#| fig-alt: "Four panels. A scatterplot with a rising cloud of points, a histogram with a long tail to the right, two box plots with the men higher than the women, and a map of the United States in which the lowest rates are mostly in northern states. The highest are in Louisiana, Missouri and Maryland."
#| fig-width: 10
#| fig-height: 7
#| out-width: "100%"
q1 <- dslabs::gapminder |>
  filter(year == 2012, !is.na(infant_mortality), !is.na(fertility)) |>
  ggplot(aes(fertility, infant_mortality)) + geom_point(alpha = 0.6, colour = blue) +
  labs(x = "Children per woman", y = "Infant deaths per 1,000 births", title = "The variables are related")

q2 <- ggplot(murders, aes(population / 1e6)) +
  geom_histogram(binwidth = 2, boundary = 0, fill = blue, colour = "white") +
  labs(x = "Population (millions)", y = "Number of states", title = "The distribution is skewed")

q3 <- ggplot(heights, aes(sex, height)) + geom_boxplot(fill = sky) +
  labs(x = NULL, y = "Height (inches)", title = "The groups differ in height")

murder_rate <- murders |> mutate(region = tolower(state), rate = 1e5 * total / population)
q4 <- map_data("state") |>                         # borders of the 48 contiguous states
  left_join(select(murder_rate, region, rate), by = "region") |>
  ggplot(aes(long, lat, group = group, fill = rate)) +
  geom_polygon(colour = "white", linewidth = 0.2) +
  scale_fill_viridis_b(breaks = c(1, 2, 3, 4, 5), direction = -1, name = NULL) +
  coord_quickmap() + theme_void(base_size = 13) + labs(title = "Rates are higher in the South")

(q1 + q2) / (q3 + q4) + plot_annotation(tag_levels = "A")


## -----------------------------------------------------------------------------
#| label: fig-vis-regents
#| fig-cap: "Scores of New York City high school leaving exams (Regents exams) in 2010, five subjects together. The passing score of 65 is in orange. Not every score is possible in every exam, which explains part of the irregularity. Data from the New York City Department of Education, in the dslabs package."
#| fig-alt: "Histogram of scores from 0 to 99. The number of exams rises to about 14,000 between 55 and 60, falls to less than 1,000 at 64, and jumps to about 34,000 at 65."
#| fig-width: 8.5
#| fig-height: 4.3
#| out-width: "95%"
regents <- nyc_regents_scores |>
  filter(!is.na(score)) |>                          # one row has counts without a score
  pivot_longer(-score, names_to = "subject", values_to = "exams") |>
  group_by(score) |>
  summarise(exams = sum(exams, na.rm = TRUE)) # impossible scores are missing

ggplot(regents, aes(score, exams, fill = score == 65)) +
  geom_col(width = 0.85) +
  scale_fill_manual(values = c(`FALSE` = blue, `TRUE` = orange), guide = "none") +
  scale_x_continuous(breaks = c(seq(0, 60, 10), 65, seq(70, 100, 10))) +
  scale_y_continuous(labels = scales::label_comma()) +
  labs(x = "Score", y = "Number of exams")


## -----------------------------------------------------------------------------
#| label: tbl-vis-regents
#| tbl-cap: "Summary of the exam scores, and number of exams with a score near 65."
at65  <- regents$exams[regents$score == 65]
below <- regents$exams[regents$score %in% 61:64]
all_scores <- rep(regents$score, regents$exams)    # one value per exam

tibble(Quantity = c("Mean score", "Standard deviation", "Median score", "Percentage passing",
                    "Exams with a score of 61, 62, 63 or 64", "Average of these four scores",
                    "Exams with a score of 65"),
       Value = c(fmt(mean(all_scores)), fmt(sd(all_scores)), median(all_scores),
                 paste0(fmt(100 * mean(all_scores >= 65), 0), "%"),
                 fmt(sum(below), 0), fmt(mean(below), 0), fmt(at65, 0))) |>
  kable(align = "lr")


## -----------------------------------------------------------------------------
#| label: fig-vis-shipman
#| fig-cap: "Age and date of death of the 215 confirmed victims of Harold Shipman, with histograms of the dates (top) and of the ages (right). The bars are numbers of victims, one bar per year at the top and per 2 years of age at the right. Data from Spiegelhalter, The Art of Statistics, with the gender corrected."
#| fig-alt: "Scatterplot of age against year of death from 1975 to 1998, with orange points for women and blue triangles for men. Most points are between 65 and 90 years. There are no points in 1991 and most of 1992, and the points are densest from 1995."
#| fig-width: 8.5
#| fig-height: 6.5
#| out-width: "90%"
victims <- read.csv("data/shipman_victims.csv") |>
  mutate(date = as.Date(date))

p_scatter <- ggplot(victims, aes(date, age, colour = gender, shape = gender)) +
  geom_point(alpha = 0.8, size = 2) +
  scale_colour_manual(values = c(Women = orange, Men = blue), name = NULL) +
  scale_shape_manual(values = c(Women = 16, Men = 17), name = NULL) +
  scale_x_date(breaks = as.Date(paste0(seq(1975, 1995, 5), "-01-01")), date_labels = "%Y",
               limits = as.Date(c("1974-06-01", "1999-01-01"))) +
  scale_y_continuous(limits = c(38, 96)) +
  labs(x = "Year of death", y = "Age (years)") +
  theme(legend.position = "bottom")

p_top <- ggplot(victims, aes(date)) +
  geom_histogram(breaks = as.Date(paste0(1975:1999, "-01-01")), fill = "grey50", colour = "white") +
  scale_x_date(limits = as.Date(c("1974-06-01", "1999-01-01"))) + theme_void()

p_side <- ggplot(victims, aes(y = age)) +           # a histogram on its side
  geom_histogram(binwidth = 2, boundary = 40, fill = "grey50", colour = "white") +
  scale_y_continuous(limits = c(38, 96)) + theme_void()

# the empty space in the corner is made by plot_spacer()
p_top + plot_spacer() + p_scatter + p_side +
  plot_layout(ncol = 2, widths = c(5, 1), heights = c(1, 5))


## -----------------------------------------------------------------------------
#| label: tbl-vis-shipman
#| tbl-cap: "Victims before and after the gap around 1992."
victims |>
  mutate(Period = ifelse(date < as.Date("1992-01-01"), "Before the gap", "After the gap")) |>
  arrange(date) |>
  group_by(Period = factor(Period, levels = c("Before the gap", "After the gap"))) |>
  summarise(First = format(min(date), "%B %Y"), Last = format(max(date), "%B %Y"),
            Victims = n(), Women = sum(gender == "Women"), `Median age` = median(age),
            `Under 60 years` = sum(age < 60)) |>
  kable()


## -----------------------------------------------------------------------------
#| label: fig-vis-ghost
#| echo: false
#| out-width: "90%"
#| fig-cap: "Classic epidemiology visualizations - John Snow's map of the deaths from cholera around Broad Street, 1855. Each small black bar is a death. Public domain."
#| fig-alt: "Historical street map of Soho in London. Stacks of small black bars, one for each death, are concentrated around the pump in Broad Street."
knitr::include_graphics("images/ghost_map.png")


## -----------------------------------------------------------------------------
#| label: fig-vis-snow
#| fig-cap: "Snow's map redrawn from the coordinates in the HistData package. Each orange point is a death and each blue triangle is a pump."
#| fig-alt: "Street map drawn with grey lines. Orange points for the 578 deaths are concentrated around the blue triangle of the Broad Street pump in the centre. The other twelve pumps have few deaths near them."
#| fig-width: 7.5
#| fig-height: 7
#| out-width: "85%"
broad_street <- filter(Snow.pumps, label == "Broad St")

ggplot() +
  # group = street joins the points of one street and not those of different streets
  geom_path(data = Snow.streets, aes(x, y, group = street), colour = "grey70") +
  geom_point(data = Snow.deaths, aes(x, y), colour = orange, size = 0.9) +
  geom_point(data = Snow.pumps, aes(x, y), colour = blue, shape = 17, size = 3) +
  # the label is in an empty area, with a line to the pump
  geom_segment(data = broad_street, aes(x, y, xend = 6.6, yend = 9.2), colour = "grey20") +
  annotate("label", x = 6.6, y = 9.2, label = "Broad Street pump", size = 4, fill = "white") +
  coord_equal() +                            # one unit has the same length on both axes
  theme_void()


## -----------------------------------------------------------------------------
#| label: tbl-vis-gis
#| tbl-cap: "The deaths and the pumps in the SnowGIS files."
deaths_sf <- st_read("data/SnowGIS/Cholera_Deaths.shp", quiet = TRUE)
pumps_sf  <- st_read("data/SnowGIS/Pumps.shp", quiet = TRUE)

# st_coordinates() takes the map object and returns its x and y coordinates in metres.
gis_deaths <- as_tibble(st_coordinates(deaths_sf)) |> mutate(deaths = deaths_sf$Count)
gis_pumps  <- as_tibble(st_coordinates(pumps_sf))
pump_broad <- gis_pumps[1, ]                 # the first pump is the one in Broad Street

nearest_pump <- st_nearest_feature(deaths_sf, pumps_sf)   # row number of the nearest pump
n_nearest    <- sum(gis_deaths$deaths[nearest_pump == 1])

tibble(Quantity = c("Points with at least one death", "Deaths", "Largest number at one point",
                    "Pumps", "Deaths with the Broad Street pump as the nearest"),
       Number = c(nrow(gis_deaths), sum(gis_deaths$deaths), max(gis_deaths$deaths),
                  nrow(gis_pumps),
                  paste0(n_nearest, " (", fmt(100 * n_nearest / sum(gis_deaths$deaths), 0), "%)"))) |>
  kable(align = "lr")


## -----------------------------------------------------------------------------
#| label: tbl-vis-nearest
#| tbl-cap: "The same calculation with the coordinates of the HistData package."
# distance from every death (rows) to every pump (columns), by the theorem of Pythagoras
d2 <- outer(Snow.deaths$x, Snow.pumps$x, "-")^2 + outer(Snow.deaths$y, Snow.pumps$y, "-")^2
nearest13 <- Snow.pumps$label[apply(d2, 1, which.min)]       # the closest pump for each death
share13   <- mean(nearest13 == "Broad St")
tibble(Deaths = nrow(Snow.deaths), Pumps = nrow(Snow.pumps),
       `Broad Street pump is the nearest` = paste0(sum(nearest13 == "Broad St"), " (",
                                                  fmt(100 * share13, 0), "%)")) |>
  kable(align = "rrr")


## -----------------------------------------------------------------------------
#| label: fig-vis-gis-points
#| fig-cap: "Modern ghost map, with deaths as circles. The area of each circle is proportional to the number of deaths at that point. Broad Street is now called Broadwick Street. Death and pump data from Robin Wilson. Contains Ordnance Survey data © Crown copyright and database right 2013."
#| fig-alt: "Modern street map of Soho in grey, with orange circles for the deaths. The largest circles are close to the blue triangle of the Broad Street pump, and few circles are near the other pumps."
#| fig-width: 8
#| fig-height: 7.4
#| out-width: "90%"
# area of interest, in metres (west, east, south, north)
# (terra has functions with the same names as others in patchwork, tidyr and scales, for
# example area() and extract(), so write patchwork::area() if you need that one)
map_area <- ext(529080, 529780, 180640, 181330)

# map_colours() takes an image file with a table of colours and an area. It returns
# a matrix with the colour of each pixel, which annotation_raster() can draw.
map_colours <- function(file, area) {
  image  <- crop(rast(file), area)
  table  <- coltab(image)[[1]]                               # colour code of each pixel value
  # match() finds the row of the table for each pixel
  pixels <- as.matrix(image, wide = TRUE)
  hex    <- rgb(table$red, table$green, table$blue, maxColorValue = 255)
  matrix(hex[match(pixels, table$value)], nrow = nrow(pixels))
}
modern_map <- map_colours("data/SnowGIS/OSMap_Grayscale.tif", map_area)

london_main <- ggplot() +
  annotation_raster(modern_map, xmin(map_area), xmax(map_area), ymin(map_area), ymax(map_area)) +
  annotate("rect", xmin = xmin(map_area), xmax = xmax(map_area), ymin = ymin(map_area), ymax = ymax(map_area),
           fill = "white", alpha = 0.35) +                   # makes the background lighter
  annotate("segment", x = 529660, xend = 529760, y = 180655, yend = 180655, linewidth = 1.2) +
  annotate("text", x = 529710, y = 180668, label = "100 metres", size = 3.6) +
  coord_equal(xlim = c(xmin(map_area), xmax(map_area)), ylim = c(ymin(map_area), ymax(map_area)), expand = FALSE) +
  theme_void() + theme(legend.position = "bottom")

# pump_layer is a list of layers, the pumps and the label of the Broad Street pump.
pump_layer <- list(
  geom_point(data = gis_pumps, aes(X, Y), shape = 24, fill = blue, colour = "white", size = 4),
  geom_segment(data = pump_broad, aes(X, Y, xend = 529225, yend = 180885), colour = blue),
  annotate("label", x = 529225, y = 180885, label = "Broad Street pump", size = 4,
           colour = blue, fill = "white"))

london_main +
  geom_point(data = gis_deaths, aes(X, Y, size = deaths), colour = orange, alpha = 0.65) +
  scale_size_area(max_size = 11, breaks = c(1, 5, 15), name = "Deaths at this point") +
  pump_layer


## -----------------------------------------------------------------------------
#| label: fig-vis-gis-density
#| fig-cap: "Modern ghost map, with the density of deaths. The lines join places with the same concentration of deaths, higher where the colour is darker. The lines have no values, since only the pattern is of interest. Data as in the previous map. Contains Ordnance Survey data © Crown copyright and database right 2013."
#| fig-alt: "Modern street map of Soho in grey with closed contour lines, one inside the other. The darkest innermost line is next to the Broad Street pump, a lower peak lies to the north-east, and a small third one further away near Dean Street. The other pumps are at the edge of the lines or outside them."
#| fig-width: 8
#| fig-height: 7.2
#| out-width: "90%"
one_row_per_death <- uncount(gis_deaths, deaths)      # 489 rows, one per death

london_main +
  geom_density_2d(data = one_row_per_death, aes(X, Y, colour = after_stat(level)), linewidth = 0.9) +
  scale_colour_gradient(low = "#F5B78A", high = "#7F2704", guide = "none") +
  pump_layer


## -----------------------------------------------------------------------------
#| label: tbl-vis-peaks
#| tbl-cap: "The three highest peaks of the density of deaths."
dens <- MASS::kde2d(one_row_per_death$X, one_row_per_death$Y, n = 100)
# is_peak() takes a row and a column of the grid. It returns TRUE if the density there
# is at least as high as at the 8 neighbours.
is_peak <- function(i, j) dens$z[i, j] == max(dens$z[(i - 1):(i + 1), (j - 1):(j + 1)])

expand_grid(i = 2:99, j = 2:99) |>                    # all positions except the border
  filter(map2_lgl(i, j, is_peak)) |>
  mutate(height = map2_dbl(i, j, \(i, j) dens$z[i, j]) / max(dens$z),
         metres = sqrt((dens$x[i] - pump_broad$X)^2 + (dens$y[j] - pump_broad$Y)^2)) |>
  slice_max(height, n = 3) |>
  transmute(Peak = c("Highest", "Second", "Third"),
            `Density relative to the highest` = paste0(fmt(100 * height, 0), "%"),
            `Distance from the Broad Street pump (metres)` = fmt(metres, 0)) |>
  kable(align = "lrr")


## -----------------------------------------------------------------------------
#| label: tbl-vis-handle
#| tbl-cap: "Attacks of fatal cholera, by the day on which they began, and deaths, on six days of 1854. The handle of the pump was removed on 8 September."
handle_days <- as.Date(c("1854-08-30", "1854-08-31", "1854-09-01",
                         "1854-09-02", "1854-09-07", "1854-09-08"))
Snow.dates |>
  filter(date %in% handle_days) |>
  transmute(Day = format(date, "%e %B"), `New attacks` = attacks, Deaths = deaths) |>
  kable(align = "rrr")


## -----------------------------------------------------------------------------
#| label: vis-leaflet
#| eval: false
## library(leaflet)
## leaflet() |>
##   addTiles() |>                                            # OpenStreetMap background
##   addCircleMarkers(data = st_transform(deaths_sf, 4326),
##                    radius = ~ 3 * sqrt(Count), stroke = FALSE,
##                    fillColor = "#D55E00", fillOpacity = 0.6,
##                    popup = ~ paste("Deaths:", Count)) |>
##   addMarkers(data = st_transform(pumps_sf, 4326), popup = "Pump")

