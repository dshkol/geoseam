#' Census tracts around Philadelphia
#'
#' The 998 census tracts of Philadelphia and the four Pennsylvania counties
#' around it, with estimates of the American Community Survey for 2015 to 2019.
#' Values the Census Bureau does not publish are `NA`: ten tracts have no
#' residents, and others too few households for a median.
#'
#' Outlines are generalized and meant for maps of the whole area. Neighbouring
#' tracts still share their edges.
#'
#' @format An sf object with 998 rows and 13 columns, in UTM zone 18N
#'   (EPSG:26918):
#' \describe{
#'   \item{geoid}{Census identifier of the tract.}
#'   \item{county}{Bucks, Chester, Delaware, Montgomery or Philadelphia.}
#'   \item{population}{Residents.}
#'   \item{income, income_moe}{Median household income in dollars of 2019, and
#'     its margin of error.}
#'   \item{rent, rent_moe}{Median gross rent per month in dollars, and its margin
#'     of error.}
#'   \item{home_value, home_value_moe}{Median value of owner-occupied homes in
#'     dollars, and its margin of error.}
#'   \item{age}{Median age in years.}
#'   \item{degree}{Percent of residents aged 25 or over with a bachelor's degree
#'     or more.}
#'   \item{renters}{Percent of occupied homes that are rented.}
#'   \item{geometry}{Outline of the tract.}
#' }
#' Margins of error are for 90 percent confidence, as published. Divide by 1.645
#' for the standard error.
#' @source U.S. Census Bureau: 2015-2019 American Community Survey 5-year
#'   estimates, tables B01002, B01003, B15003, B19013, B25003, B25064 and
#'   B25077, and the 2019 cartographic boundary file of census tracts. This
#'   product uses Census Bureau data but is not endorsed or certified by the
#'   Census Bureau.
#' @seealso [schuylkill], the river that runs through the area.
#' @examples
#' library(sf)
#' plot(philadelphia["income"], border = NA)
"philadelphia"

#' The Schuylkill River
#'
#' The Schuylkill as the Census Bureau maps it, where it runs through the counties
#' of [philadelphia]. It is a polygon, as wide rivers often are, so give it to
#' [seam()] with `as = "barrier"`.
#'
#' @format An sf object with one row and the columns `name` and `geometry`, in
#'   UTM zone 18N (EPSG:26918).
#' @source U.S. Census Bureau, TIGER/Line 2019, area water.
#' @examples
#' library(sf)
#' plot(st_geometry(philadelphia), border = "grey80")
#' plot(st_geometry(schuylkill), col = "steelblue", border = NA, add = TRUE)
"schuylkill"
