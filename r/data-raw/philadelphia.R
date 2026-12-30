# Makes data/philadelphia.rda and data/schuylkill.rda from files of the US Census Bureau, which are in the public domain.
# Run from r/: GEOSEAM_RAW=<folder> Rscript data-raw/philadelphia.R
#   acs/philadelphia_2019.json            study/maps/fetch_tables.py: American Community Survey 2015-2019, table by tract
#   real/x/pa_tract/                      cartographic boundaries 2019, tracts of Pennsylvania, 1:500,000
#   tiger2019/tl_2019_42*_areawater.zip   TIGER/Line 2019, water areas of the five counties
library(sf)
library(dplyr)
raw <- Sys.getenv("GEOSEAM_RAW", "../study/maps/raw")
counties <- c("017" = "Bucks", "029" = "Chester", "045" = "Delaware", "091" = "Montgomery", "101" = "Philadelphia")

json <- jsonlite::fromJSON(file.path(raw, "real/acs/philadelphia_2019.json"))
table <- setNames(as.data.frame(json[-1, ]), json[1, ]) |>
  mutate(across(matches("_[0-9]+[EM]$"), \(x) { x <- as.numeric(x); replace(x, x < 0, NA) })) # negative numbers mark missing estimates

tracts <- table |>
  transmute(
    geoid = paste0(state, county, tract),
    county = factor(unname(counties[county])),
    population = B01003_001E,
    income = B19013_001E, income_moe = B19013_001M,
    rent = B25064_001E, rent_moe = B25064_001M,
    home_value = B25077_001E, home_value_moe = B25077_001M,
    age = B01002_001E,
    degree = round(100 * (B15003_022E + B15003_023E + B15003_024E + B15003_025E) / na_if(B15003_001E, 0), 1),
    renters = round(100 * B25003_003E / na_if(B25003_001E, 0), 1)
  )

shapes <- st_read(file.path(raw, "real/x/pa_tract"), quiet = TRUE) |>
  st_transform(26918) |>
  filter(GEOID %in% tracts$geoid)
simple <- rmapshaper::ms_simplify(shapes["GEOID"], keep = 0.2, keep_shapes = TRUE) |>
  st_set_precision(1) |>
  st_make_valid() # to the metre: small files, and neighbours still share their points
pairs <- \(x) { nb <- st_relate(x, pattern = "F***1****"); paste(x$GEOID[rep(seq_along(nb), lengths(nb))], x$GEOID[unlist(nb)]) }
message("pairs of neighbours before and after simplifying: ", length(pairs(shapes)) / 2, ", ", length(pairs(simple)) / 2,
  "; in both: ", length(intersect(pairs(shapes), pairs(simple))) / 2)

philadelphia <- simple |>
  st_cast("MULTIPOLYGON") |>
  inner_join(tracts, by = c(GEOID = "geoid")) |>
  select(geoid = GEOID, county, population:renters) |>
  arrange(geoid) |>
  as_tibble() |>
  st_as_sf()
st_geometry(philadelphia) <- "geometry"

schuylkill <- lapply(names(counties), \(c) {
  zip <- file.path(raw, sprintf("tiger2019/tl_2019_42%s_areawater/tl_2019_42%s_areawater.zip", c, c))
  to <- tempfile()
  unzip(zip, exdir = to)
  st_read(to, quiet = TRUE) |> filter(FULLNAME == "Schuylkill Riv")
}) |>
  bind_rows() |>
  st_transform(26918) |>
  st_union() |>
  st_simplify(dTolerance = 10) |>
  (\(g) st_sf(name = "Schuylkill River", geometry = g))()

# The degree sign in the description of the CRS is the only character that is not ASCII.
ascii <- \(x) { crs <- st_crs(x); crs$wkt <- gsub("\u00b0", " degrees ", crs$wkt); suppressWarnings(st_crs(x) <- crs); x }
philadelphia <- ascii(philadelphia)
schuylkill <- ascii(schuylkill)
stopifnot(st_crs(philadelphia) == st_crs(26918), nrow(philadelphia) == 998, all(st_is_valid(philadelphia)))

usethis::use_data(philadelphia, schuylkill, overwrite = TRUE, compress = "xz")
