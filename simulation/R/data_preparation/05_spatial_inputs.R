# =============================================================================
# 05_spatial_inputs.R  -  STEP 5: DISTRICT MAP, NEIGHBOUR MATRIX, MODEL-READY AREA FILE
# Needs a 64-district boundary file. Either:
#   (A) the HDX COD-AB district shapefile (bgd_admin2.shp/.shx/.dbf/.prj/.cpg) in inputs_to_add/, or
#   (B) install.packages("bangladesh") and the script uses bangladesh::get_map("district").
# Output: district_map.rds (sf), district_adjacency.rds (spdep nb), district.graph (INLA graph),
#         area_model_data.rds (direct estimates + auxiliaries + map order index)
# =============================================================================
source("00_config.R")
for (p in c("sf", "spdep")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(sf); library(spdep)

shp <- list.files(ADD_DIR, pattern = "adm(in)?_?2.*\\.shp$", full.names = TRUE, ignore.case = TRUE)
if (length(shp)) {
  map <- st_read(shp[1], quiet = TRUE)
} else if (requireNamespace("bangladesh", quietly = TRUE)) {
  map <- bangladesh::get_map("district")
} else stop("No district boundary file. See the header of this script.")

pc <- intersect(c("ADM2_PCODE", "adm2_pcode"), names(map))[1]
stopifnot(!is.na(pc), nrow(map) == 64)
aux    <- readRDS(file.path(CLN_DIR, "district_auxiliary.rds"))
direct <- readRDS(file.path(CLN_DIR, "district_direct_estimates.rds"))

map <- map |> rename(adm2_pcode = all_of(pc)) |> select(adm2_pcode, geometry) |>
  left_join(aux, by = "adm2_pcode") |>
  left_join(direct |> select(-district, -division), by = "district_code") |>
  arrange(district_code) |> mutate(area_id = row_number())
if (any(is.na(map$district_code))) stop("Some polygons did not match a BBS geocode: check ADM2_PCODE format (BDddDD).")

# queen contiguity; districts with no land neighbour (e.g. Bhola island) are linked to nearest district
nb <- poly2nb(map, queen = TRUE)
iso <- which(card(nb) == 0)
if (length(iso)) {
  cen <- st_coordinates(st_centroid(st_geometry(map)))
  for (i in iso) {
    j <- order(sqrt(colSums((t(cen) - cen[i, ])^2)))[2]
    nb[[i]] <- sort(unique(c(nb[[i]][nb[[i]] > 0], j))); nb[[j]] <- sort(unique(c(nb[[j]][nb[[j]] > 0], i)))
  }
  message("Linked isolated district(s) to nearest neighbour: ", paste(map$district_bbs[iso], collapse = ", "))
}
nb2INLA(file.path(CLN_DIR, "district.graph"), nb)

saveRDS(map, file.path(CLN_DIR, "district_map.rds"))
saveRDS(nb, file.path(CLN_DIR, "district_adjacency.rds"))
saveRDS(st_drop_geometry(map), file.path(CLN_DIR, "area_model_data.rds"))
st_write(map, file.path(CLN_DIR, "district_map.gpkg"), delete_dsn = TRUE, quiet = TRUE)

lw <- nb2listw(nb, style = "W")
print(moran.test(map$dep_p, lw)); print(moran.test(map$anx_p, lw))
cat("SPATIAL: 64 districts, mean neighbours =", round(mean(card(nb)), 2), "\n")
