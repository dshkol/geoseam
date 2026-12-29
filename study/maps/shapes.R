# Neighbours by shared border, tables and grids of the real maps, as plain files in maps/raw/mid/.
suppressMessages({library(sf); library(spdep); library(terra)}); sf_use_s2(FALSE); setwd("maps/raw"); dir.create("mid", showWarnings=FALSE)
snap <- function(g) st_make_valid(st_geometry(g))
out <- function(name, g, id, tab=NULL) {
  nb <- poly2nb(snap(g), queen=FALSE, row.names=as.character(id))
  e <- do.call(rbind, lapply(seq_along(nb), function(i) { j <- nb[[i]]; j <- j[j > i]; if (length(j)) cbind(i, j) }))
  write.table(e, file.path("mid", paste0(name, ".edges")), row.names=FALSE, col.names=FALSE)
  p <- suppressWarnings(st_coordinates(st_point_on_surface(snap(g))))
  d0 <- data.frame(id=as.character(id), px=p[,1], py=p[,2]); if (!is.null(tab)) d0 <- cbind(d0, tab)
  write.csv(d0, file.path("mid", paste0(name, ".csv")), row.names=FALSE)
  cat(name, nrow(g), "places", nrow(e), "borders", n.comp.nb(nb)$nc, "separate groups\n") }
rd <- function(f) st_read(f, quiet=TRUE)
job <- list(
  elect=function() { d <- rd("x/election/election.shp"); out("us_election", d, d$GEOID, st_drop_geometry(d)[, c("Demvotes12","GOPvotes12","total_2012","Demvotes16","GOPvotes16","total_2016","PST045214","AGE295214")]) },
  homic=function() { d <- rd("x/ncovr/NAT.shp"); v <- c("HR","RD","PS","UE","DV","MA","BLK"); out("us_homicide", d, d$FIPS, st_drop_geometry(d)[, c(paste0(v,"80"), paste0(v,"90"))]) },
  oax=function() { d <- rd("x/Oaxaca/oaxaca.shp"); v <- c("ppov","pepov","peduc","pheal","pss","pqdwel","pserv","pfood"); out("oaxaca", d, d$ID, st_drop_geometry(d)[, c(paste0(v,"_10"), paste0(v,"_20"))]) },
  tracts=function() for (a in list(c("cook","il_tract","031"), c("atlanta","ga_tract","063,067,089,121,135"), c("phoenix","az_tract","013"), c("philadelphia","pa_tract","017,029,045,091,101"))) {
    d <- rd(list.files(file.path("x", a[2]), "shp$", full.names=TRUE)); d <- d[d$COUNTYFP %in% strsplit(a[3], ",")[[1]], ]; out(a[1], d, d$GEOID) },
  brazil=function() for (u in c("mg","pr","ba","sp")) { d <- rd(paste0("shapes/br_", u, ".geojson")); out(paste0("br_", u), d, d$codarea) },
  city=function() { d <- rd("shapes/chi_beats.geojson"); d <- aggregate(d["geometry"], list(b=d$beat_num), length); out("chi_beats", d, d$b)
    d <- rd("shapes/nyc_zcta.geojson"); out("nyc_zip", d, d$modzcta, data.frame(zcta=d$zcta, label=d$label)) },
  nuts=function() { d <- st_set_crs(rd("shapes/nuts3.geojson"), NA); out("nuts3", d, d$NUTS_ID) },
  grids=function() for (a in list(c("sst","sst/sst.mnmean.nc","sst"), c("rain","gpcp/precip.mon.mean.nc","precip"))) {
    r <- rast(a[2], subds=a[3]); t <- as.Date(time(r)); y <- as.integer(format(t, "%Y")); m <- as.integer(format(t, "%m")); V <- NULL
    for (h in 1:0) for (k in 1:12) V <- cbind(V, values(mean(r[[which(y >= 1991 & y <= 2020 & y %% 2 == h & m == k)]])))
    colnames(V) <- c(paste0("o", 1:12), paste0("e", 1:12)); write.csv(cbind(row=rowFromCell(r, 1:ncell(r)), col=colFromCell(r, 1:ncell(r)), xyFromCell(r, 1:ncell(r)), V), paste0("mid/", a[1], ".grid.csv"), row.names=FALSE)
    cat(a[1], dim(r), format(range(t)), "\n") })
for (k in if (length(commandArgs(TRUE))) commandArgs(TRUE) else names(job)) job[[k]]()
