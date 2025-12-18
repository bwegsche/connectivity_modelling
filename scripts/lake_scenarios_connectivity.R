#Shapefile slicing for lake scenarios


library(tidyverse)
library(igraph)
library(sf)
library(viridis)
library(riverconn)
library(ggnetwork)
library(sfnetworks)
library(tidygraph)
library(mapview)

# 1.) River Network processing ----------------------------------------------

# Every river network contains confluences, i.e. points where two reaches merge into one. In the river graph defined above, confluences are edges (links) between nodes. To define confluences the pruned river shapefile is first simplified and its geometry is casted to "POINT". Note that for large shapefiles the function `rgeos::gLineMerge` might be more efficient than `sf::st_union`.

shape_river <- readRDS("data/river_net_simplified_rhine_oct25.rds")

# boundaries of lakes
shape_lakes <- st_read("C:/Users/bw21w307/OneDrive - Universitaet Bern/01_Wyss_Academy_for_Nature/analysis/data-dump/ch-spatial-reference/ch-lake-reference.shp")
# shape_lakes <- st_transform(shape_lakes, crs= st_crs(river_net_simplified))

# river_gdb <- "RiverConnectivity/output/ch_hydro_rhine_trace_network.gdb"
# st_layers(river_gdb)
# shape_river<- st_read(dsn = river_gdb, layer = "CH_Hydro_swiss_rhine_riverconn")

shape_river <- shape_river %>% 
  st_transform(crs=st_crs(shape_lakes))

# Simplify river shapefile
shape_river_simple <- shape_river %>%  #shape_river_small %>%
  st_as_sf %>%
  st_union()

# Convert shapefile to point object
river_to_points <- shape_river_simple %>%
  st_as_sf %>%
  st_cast("POINT") %>%
  mutate(id = 1:nrow(.))

# Since points are created at the extremes of every segment in the original shapefile, a confluence is delineated where three (or more) of such nodes are overlapping.

# nodes identification

# Check points that overlap
joins_selection <- river_to_points %>%
  st_equals() %>%
  Filter(function(x){length(x) > 2}, .) %>%
  lapply(., FUN = min) %>%
  unlist() %>%
  unique()

# Filter original point shapefile to retain only confluences
river_joins <- river_to_points %>% 
  filter(id %in% joins_selection)


lake_edges <- st_boundary(shape_lakes) %>% 
  st_union() %>%   # a single multilinestring
  st_as_sf()

mapview(lake_edges)

lake_points <- st_intersection(st_geometry(shape_river_simple), lake_edges) %>% 
  st_as_sf() %>% 
  st_cast("POINT") %>% 
  mutate(id=999)

mapview(lake_points)


# 2.) check if lake points fall directly on river network  --------------------
st_distance(lake_points, shape_river_simple) %>% sum
st_distance(river_joins, shape_river_simple) %>% sum

#there is some distance being created for the lake points when they are being casted to from line to point features
# we need to snap them to the network, otherwise the slicing step and graph creation won`t work properly

lake_points_sf <- lake_points %>% 
  rename(geometry= x) %>% 
  dplyr::select(-id) %>% 
  st_as_sf()

mapview(lake_points_sf)

max_dist <- 1000
lake_outlet_rhine_snapped_sf <- list()

# Loop over x rows
for (i in 1:nrow(lake_points_sf)){
  # Select the point that will be snapped
  barriers_i.snap <- lake_points_sf[i,]
  # Extract the nearest feature
  nf <- shape_river[st_nearest_feature(lake_points_sf[i,], shape_river),]
  # Check the distance between the point to snap and the nearest feature
  # if yes, then snap, otherwise do not snap and keep the original point
  # if ( as.numeric(st_distance(barriers_rhine_snapped[i,], nf)) < max_dist) {
  # # Snap the point to the nearest feature NOTE: st_snap is not working properly
  # Transform the nearest polyline to points
  nf.points <- st_cast(nf, "POINT")
  # Select the point that has the minimum distance to the point to snap
  nf.points.min <- nf.points[ which.min(st_distance(lake_points_sf[i,],nf.points)),]
  # Substitute the geometry of the point to snap with
  # the geometry of the closest point in the nearest feature (nf) object
  barriers_i.snap$geometry <- nf.points.min$geometry
  # # Check the distance
  # st_distance(x_i.snap, y_simple)
  # }
  # Create output data frame
  lake_outlet_rhine_snapped_sf[[i]] <- barriers_i.snap
  cat(paste0(i, " "))
}

lake_outlets <- lake_outlet_rhine_snapped_sf %>% bind_rows()

#check if snapping worked
#there are still distances present for many barriers
st_distance(lake_outlets, shape_river_simple) %>% sum


# 3.) join lake points  and joins to split river network -----------------------


#join the point layer for joins and lake inflow/outflows
river_joins_lakes <- river_joins %>% 
  mutate(type= "joins") %>% 
  rename(geometry= x) %>% 
  bind_rows(lake_outlets %>% 
            mutate(type= "lakes",
                   id= 999) %>% 
              dplyr::select(id,type,geometry)) %>% 
  mutate(id = 1:nrow(.))

mapview(river_joins_lakes,zcol="type")

# The last step -this step is needed later- is the splitting of the simplified shapefile
# where it intersects a confluence. 
# This allows to identify unequivocally the river sections that are comprised between two confluences. 
# Such elements will then became vertices of the graph. 
# The function `st_split` from the `lwgeom` package is used.
# This function splits an object of class 'sf' with 'MULTILINESTRING' geometry into and object of class 'sf' containing multiple 'LINESTRING' geometries records based on the position of the points.
# Note that for this function to work properly, the point object must perfectly overlap with the polyline (this can be checked with the function `sf::st_distance` applied to the points and the polyline, which must return a vector of zeroes).

# Split confluences polyline

shape_river_simplified <- lwgeom::st_split(shape_river_simple, river_joins_lakes) %>%
  st_collection_extract(.,"LINESTRING") %>%
  data.frame(id = 1:length(.), geometry = .) %>%
  st_as_sf() %>%
  mutate(length = st_length(.))


# 2) River network slicing -----------------------------------------------------------

#load snapped barrier file created in 04_damsProcessing.R script
barriers_snapped <- readRDS("data/barriers_rhine_snapped_oct25_sf.rds")
#load headwater barriers that have to be removed
headwater_barriers_rm <- readRDS("data/problem_barriers_headwater.rds")
#remove the barriers that have been identified as problem due to location in headwater region is script 03b_identify_problem_barriers.R

barriers_snapped_cleaned <- barriers_snapped %>% 
  mutate(id_barrier = 1:nrow(.)) %>% 
  filter(!id_barrier %in% headwater_barriers_rm$id_barrier)


# The last step is to slice the river shapefile based on the position of barriers, lake outlets and confluences. First a combined 'junctions' dataset is created, then the function `lwgeom::st_split` is applied again. note that the confluences are assigned NA values to the fields present in the dams shapefile. Note also that in the river network shapefile, the field length is calculated. Finally, a spatial join is performed with the original river shapefile to assign to each reach the corresponding upstream area. Note that HydroSheds expresses the upstream area in terms of cells (approximate cell width at this latitude is 450 m).

# join barriers and  lake/confluences shapfefiles
# Create junction point shapefile

barriers_snapped_cleaned %>% 
  st_drop_geometry() %>% 
  count(Type)

network_links <- barriers_snapped_cleaned %>% 
  bind_rows(river_joins_lakes %>%
              filter(type== "lakes") %>% 
              dplyr::select(type) %>%
              rename(Type= type,
                     Shape = geometry) %>% 
              mutate(id_barrier = NA,
                     Node_ID= NA,
                     cluster=NA,
                     Height=NA,
                     Type_Name="lake outlet",
                     pass_u = 0.1, 
                     pass_d = 0.8) %>%
              dplyr::select(id_barrier,Node_ID,cluster,Height,Type,Type_Name,pass_u,pass_d,Shape)) %>% 
  mutate(id_barrier = 1:nrow(.)) %>% 
  bind_rows(river_joins_lakes %>%
              filter(type== "joins") %>% 
              dplyr::select(type) %>%
              rename(Type= type,
                     Shape = geometry) %>% 
              mutate(id_barrier = NA,
                     Node_ID= NA,
                     cluster=NA,
                     Height=NA,
                     Type_Name="joins",
                     pass_u = NA, 
                     pass_d = NA) %>%
              dplyr::select(id_barrier,Node_ID,cluster,Height,Type,Type_Name,pass_u,pass_d,Shape)) %>%
  rename(type=Type) %>% 
  dplyr::select(id_barrier,type, pass_u, pass_d) %>% 
  mutate(id_links = 1:nrow(.))



mapview(network_links,zcol="type")

saveRDS(network_links,"data/Network_links_rhine_lakes_as_barriers_nov25.rds")

network_lake_links %>% count(type)

# Split river network
river_net_simplified <- lwgeom::st_split(shape_river_simple, network_links) %>%
  st_collection_extract(.,"LINESTRING") %>%
  data.frame(EdgeID = 1:length(.), geometry = .) %>%
  st_as_sf() %>%
  mutate(length = st_length(.))

saveRDS(river_net_simplified,"data/river_lake_net_simplified_rhine_nov25.rds")

#prep river network layer for connectivity scenarios with lakes
#identify if a river stretch intersects with a lake
lake_rivers <- river_net_simplified %>% 
  dplyr::select(EdgeID) %>% 
  st_filter(shape_lakes,.predicate = st_intersects) 

# #create a column in which all lengths of stretches within lakes are set to zero
# river_net_simplified_lakes <- river_net_simplified %>% 
#   mutate(lake= if_else(EdgeID %in% lake_rivers$EdgeID,TRUE,FALSE)) %>% 
#   mutate(riverconn_length= if_else(lake== TRUE,0,as.numeric(length)))

# add slope to the river network ------------------------------------------
# env_dat <- readRDS("I:/Wyss_Academy/sdm-results-share/sdm-run/FISH_2025_11_27_cf_yr1980/env_file.RDS")

# env_dat %>% mapview(zcol= "slope_log10_1")+
#   river_net_simplified_lakes

rhine_subc <- read_rds("C:/Users/bw21w307/OneDrive - Universitaet Bern/Wyss project/analysis/spatial_prioritization/spatial_prioritization/output/planning_units/subc_2km_rhine_planning_units.rds")
rhine_net <- read_rds("C:/Users/bw21w307/OneDrive - Universitaet Bern/Wyss project/analysis/spatial_prioritization/spatial_prioritization/output/planning_units/riverValues_missForestProcessed_AUG2025_filtered.rds")

#match crs
rhine_subc <- rhine_subc %>% 
  mutate(ID=TEILEZGNR) %>% 
  st_transform(crs=st_crs(rhine_net))

mapview(rhine_subc)
mapview(rhine_net)

#aggregate max slope at subcatchment level
subc_focal_max_slope <- st_intersection(rhine_subc,rhine_net) %>% 
  st_drop_geometry() %>% 
  group_by(TEILEZGNR) %>% 
  # slice_max(strahler_order) %>% #use Strahler order instead
  # slice_max(discharge_log10_0.1) %>% #use Strahler order instead
  # slice_max(slope) %>% 
  summarize(focal_max_slope= max(slope,na.rm = TRUE)) %>% 
  dplyr::select(TEILEZGNR,focal_max_slope) %>% 
  left_join(rhine_subc) %>% 
  st_as_sf()

subc_focal_max_slope %>% 
  mutate(log10_focal_max_slope= log10(focal_max_slope+0.1)) %>% 
  mapview(zcol="log10_focal_max_slope")

river_net_simplified_slope <- st_intersection(river_net_simplified,subc_focal_max_slope) %>% 
  st_drop_geometry() %>% 
  group_by(EdgeID) %>% 
  summarise(max_slope= max(focal_max_slope,na.rm = TRUE)) %>% 
  left_join(river_net_simplified) %>% 
  st_as_sf()

#in barrier and connectivity guideline, slopes over 20% are considered as barriers
mapview(river_net_simplified_slope %>% filter(max_slope>20),zcol="max_slope")

slope_over20_edgeID <- river_net_simplified_slope %>% 
  filter(max_slope>20) %>% 
  pull(EdgeID)


#create a column in which all lengths of stretches within lakes or slopes greater than 20% are set to zero
river_net_simplified_slope_lakes <- river_net_simplified %>% 
  mutate(lake= if_else(EdgeID %in% lake_rivers$EdgeID,TRUE,FALSE)) %>% 
  mutate(slope= if_else(EdgeID %in% slope_over20_edgeID,TRUE,FALSE)) %>% 
  mutate(riverconn_length= case_when(lake== TRUE ~ 0,
                                     slope== TRUE ~ 0,
                                     .default = as.numeric(length)))
  # mutate(riverconn_length= if_else(lake== TRUE,0,as.numeric(length)))

saveRDS(river_net_simplified_slope_lakes,"data/river_lake_slope_net_simplified_rhine_dec25.rds")

#load first network links with slopes not being a barrier
network_links <- readRDS("data/Network_links_rhine_lakes_as_barriers_nov25.rds")

# turn all network links in steep river stretches to barriers
steep_slope_stretches <- river_net_simplified_slope_lakes %>% 
  filter(slope== TRUE)

network_links_intersect_steep_slopes <- network_links %>% 
  st_filter(steep_slope_stretches,.predicate = st_intersects)

mapview(network_links_intersect_steep_slopes)+
  steep_slope_stretches

#check how many joints are to be modified because they are located within steep reaches
network_links_intersect_steep_slopes %>% 
  st_drop_geometry() %>% 
  count(type)

id_links_steep_slopes <- network_links_intersect_steep_slopes %>% 
  filter(type== "joins") %>% 
  pull(id_links)

#check highest number in barrier id
network_links %>% slice_max(id_barrier)


network_links_slope <- network_links %>% 
  mutate(pass_u= if_else(id_links %in% id_links_steep_slopes, 0.1, pass_u)) %>% 
  mutate(pass_d= if_else(id_links %in% id_links_steep_slopes, 0.8, pass_d)) %>% 
  mutate(id_barrier= if_else(id_links %in% id_links_steep_slopes, 99999, id_barrier)) %>% 
  mutate(type= if_else(id_links %in% id_links_steep_slopes, "steep_slope", type))
  

saveRDS(network_links_slope,"data/Network_links_rhine_steep_slope_lakes_as_barriers_dec25.rds")

# 3) Make gtype# 3) Make graph object -------------------------------------------------------
river_net_simplified <- readRDS("data/river_lake_slope_net_simplified_rhine_dec25.rds")
network_links <- readRDS("data/Network_links_rhine_steep_slope_lakes_as_barriers_dec25.rds")

source("scripts/00_loadPackages.R")
source("scripts/01_loadFunctions.R")

# network_links <- network_links_slope %>% 
#   dplyr::select(id_barrier,pass_u,pass_d,type,id_links) 

network_links %>% View()
#determine outlet at Basel
mapview(river_net_simplified)
outlet <- river_net_simplified %>% filter(EdgeID== 9740) %>% pull(EdgeID)
# outlet <- river_net_simplified %>% filter(EdgeID== 9666) %>% pull(EdgeID)
# outlet <- river_net_simplified %>% slice_max(CUM_LEN) %>% pull(EdgeID)

# river_graph <- create_network(network_links, river_net_simplified_lakes, outlet)
river_graph <- create_network(network_links, river_net_simplified, outlet)

saveRDS(river_graph,"data/River_graph_rhine_slope_lakes_Dec2025.rds")

#check graph components
igraph::is_connected(river_graph)

igraph::components(river_graph)

reaches <- igraph::as_data_frame(river_graph,"vertices")
links <- igraph::as_data_frame(river_graph,"edges")

river_graph %>% 
  tidygraph::as_tbl_graph() %>% 
  activate(nodes) %>% 
  as_tibble()

river_graph %>% 
  tidygraph::as_tbl_graph() %>% 
  activate(edges) %>% 
  as_tibble() %>% 
  distinct(type)

#retain info between artificial and natural drop
network_links_historic <- barriers_snapped_cleaned %>% 
  bind_rows(river_joins_lakes %>%
              filter(type== "lakes") %>% 
              dplyr::select(type) %>%
              rename(Type= type,
                     Shape = geometry) %>% 
              mutate(id_barrier = NA,
                     Node_ID= NA,
                     cluster=NA,
                     Height=NA,
                     Type_Name="lake outlet",
                     pass_u = 0.1, 
                     pass_d = 0.8) %>%
              dplyr::select(id_barrier,Node_ID,cluster,Height,Type,Type_Name,pass_u,pass_d,Shape)) %>% 
  mutate(id_barrier = 1:nrow(.)) %>% 
  bind_rows(river_joins_lakes %>%
              filter(type== "joins") %>% 
              dplyr::select(type) %>%
              rename(Type= type,
                     Shape = geometry) %>% 
              mutate(id_barrier = NA,
                     Node_ID= NA,
                     cluster=NA,
                     Height=NA,
                     Type_Name="joins",
                     pass_u = NA, 
                     pass_d = NA) %>%
              dplyr::select(id_barrier,Node_ID,cluster,Height,Type,Type_Name,pass_u,pass_d,Shape)) %>%
  rename(type=Type,
         type_name= Type_Name) %>% 
  dplyr::select(id_barrier,type,type_name, pass_u, pass_d) %>% 
  mutate(id_links = 1:nrow(.)) %>%
  st_drop_geometry() %>% 
  dplyr::select(id_barrier,type_name) %>% 
  drop_na()
  # distinct(type_name)
  # filter(type_name== "Drop natural")


# 4) compute scenarios for reach connectivity index -----------------------

#use for both scenarios even the length or the riverconn_length attribute as weighting factor to see how strong the effect of the length of the lake axis is on the RCI index
# 4.1) Scenario Lakes are passable: turn lakes into joins with NAs for id_barrier, pass_u and pass_d

river_graph_scenario1 <- river_graph %>% 
  tidygraph::as_tbl_graph() %>% 
  activate(edges) %>% 
  mutate(id_barrier= if_else(type== "lakes",NA,id_barrier),
         pass_u= if_else(type== "lakes",NA,pass_u),
         pass_d= if_else(type== "lakes",NA,pass_d)) %>% 
  activate(nodes) %>% 
  rename(scenario_weight= riverconn_length) %>% 
  tidygraph::as.igraph()

# 4.2) Scenario Lakes are not passable: keep lakes as barriers with pass_u and pass_d values

river_graph_scenario2 <- river_graph %>% 
  tidygraph::as_tbl_graph() %>% 
  activate(nodes) %>% 
  rename(scenario_weight= riverconn_length) %>% 
  tidygraph::as.igraph()
  
# 4.3) Scenario for natural conditions with only natural drops and Lakes as barriers; all artificial barriers are removed 
# are not passable: keep lakes as barriers with pass_u and pass_d values

river_graph_scenario3_lakes_passable <- river_graph %>% 
  tidygraph::as_tbl_graph() %>% 
  activate(nodes) %>% 
  rename(scenario_weight= riverconn_length) %>% 
  activate(edges) %>% 
  # as_tibble() %>% View()
  left_join(network_links_historic) %>% 
  mutate(pass_u= case_when(type_name== "Drop natural" |
                             type== "steep_slope" ~ pass_u,
                           .default = NA),
         pass_d= case_when(type_name== "Drop natural" |
                             type== "steep_slope" ~ pass_d,
                           .default = NA)) %>% 
  # distinct(type_name)
  # mutate(pass_u= if_else(type_name== "Drop natural", pass_u,NA),
  #        pass_d= if_else(type_name== "Drop natural", pass_d,NA),) %>% 
  # as_tibble() %>% 
  # distinct(type_name)
  tidygraph::as.igraph()

river_graph_scenario3_lakes_passable %>% 
  tidygraph::as_tbl_graph() %>% 
  activate(edges) %>% 
  as_tibble() %>% 
  View()


#lakes as barriers
river_graph_scenario3_lakes_barriers <- river_graph %>% 
  tidygraph::as_tbl_graph() %>% 
  activate(nodes) %>% 
  rename(scenario_weight= riverconn_length) %>% 
  activate(edges) %>% 
  left_join(network_links_historic) %>% 
  mutate(pass_u= case_when(type_name== "Drop natural" |
                             type_name == "lake outlet"|
                             type== "steep_slope" ~ pass_u,
                           .default = NA),
         pass_d= case_when(type_name== "Drop natural" |
                             type_name == "lake outlet"|
                             type== "steep_slope" ~ pass_d,
                           .default = NA)) %>%
  tidygraph::as.igraph()

#check if it worked
river_graph_scenario3_lakes_barriers %>% 
  tidygraph::as_tbl_graph() %>% 
  activate(edges) %>% 
  as_tibble() %>% 
  View()

# compute RCI index for lake scenario with length weighted to zero

# set barriers for inflows outflows of lakes to be passable; weight once including lake lengths and once with setting them to zero

# #set lake axis length to zero
rhine_rci_scenario1_LakeZero <- index_calculation(river_graph_scenario1,
                                    index_type = "reach",
                                    index_mode = "to",
                                    weight = "scenario_weight",
                                    dir_fragmentation_type = "asymmetric",
                                    B_ij_flag = FALSE)

saveRDS(rhine_rci_scenario1_LakeZero,"data/rci_scenarios/rhine_current_rci_LakePassable_LengthZero.rds")

# #include lake axis length
rhine_rci_scenario1 <- index_calculation(river_graph_scenario1,
                                                  index_type = "reach",
                                                  index_mode = "to",
                                                  weight = "length",
                                                  dir_fragmentation_type = "asymmetric",
                                                  B_ij_flag = FALSE)

saveRDS(rhine_rci_scenario1,"data/rci_scenarios/rhine_current_rci_LakePassable.rds")

# # compute RCI index for lake scenario with outflow and inflows treated as barriers
# #set lake axis length to zero
rhine_rci_scenario2_LakeZero <- index_calculation(river_graph_scenario2,
                                                  index_type = "reach",
                                                  index_mode = "to",
                                                  weight = "scenario_weight",
                                                  dir_fragmentation_type = "asymmetric",
                                                  B_ij_flag = FALSE)

saveRDS(rhine_rci_scenario2_LakeZero,"data/rci_scenarios/rhine_current_rci_LakeBarrier_LengthZero.rds")

# include lake axis length
rhine_rci_scenario2 <- index_calculation(river_graph_scenario2,
                                         index_type = "reach",
                                         index_mode = "to",
                                         weight = "length",
                                         dir_fragmentation_type = "asymmetric",
                                         B_ij_flag = FALSE)

saveRDS(rhine_rci_scenario2,"data/rci_scenarios/rhine_current_rci_LakeBarrier.rds")

# third scenario with historic/natural connectivity
rhine_rci_scenario3_LakeBarriers_LengthZero_sf %>% 
  filter(slope==TRUE)

barriers_snapped_cleaned %>% 
  mutate(Type= if_else(Type_Name== "Drop natural","Drop_natural",Type)) %>%
  mapview(zcol="Type")

# compute historic RCI index with only natural barriers
#set lake axis length to zero
rhine_rci_scenario3_LakePassable_LakeZero <- index_calculation(river_graph_scenario3_lakes_passable,
                                                  index_type = "reach",
                                                  index_mode = "to",
                                                  weight = "scenario_weight",
                                                  dir_fragmentation_type = "asymmetric",
                                                  B_ij_flag = FALSE)

saveRDS(rhine_rci_scenario3_LakePassable_LakeZero,"data/rci_scenarios/rhine_natural_rci_LakePassable_LengthZero.rds")

#include lake axis length
rhine_rci_scenario3_LakePassable <- index_calculation(river_graph_scenario3_lakes_passable,
                                         index_type = "reach",
                                         index_mode = "to",
                                         weight = "length",
                                         dir_fragmentation_type = "asymmetric",
                                         B_ij_flag = FALSE)

saveRDS(rhine_rci_scenario3_LakePassable,"data/rci_scenarios/rhine_natural_rci_LakePassable.rds")

# Scenario 3 with lakes as barriers
#set lake axis length to zero
rhine_rci_scenario3_Lake_Barriers_LengthZero <- index_calculation(river_graph_scenario3_lakes_barriers,
                                                               index_type = "reach",
                                                               index_mode = "to",
                                                               weight = "scenario_weight",
                                                               dir_fragmentation_type = "asymmetric",
                                                               B_ij_flag = FALSE)

saveRDS(rhine_rci_scenario3_Lake_Barriers_LengthZero,"data/rci_scenarios/rhine_natural_rci_Lake_Barriers_LengthZero.rds")

#include lake axis length
rhine_rci_scenario3_Lake_Barriers<- index_calculation(river_graph_scenario3_lakes_barriers,
                                                      index_type = "reach",
                                                      index_mode = "to",
                                                      weight = "length",
                                                      dir_fragmentation_type = "asymmetric",
                                                      B_ij_flag = FALSE)

saveRDS(rhine_rci_scenario3_Lake_Barriers,"data/rci_scenarios/rhine_natural_rci_Lake_Barriers.rds")

# 5.) visualize scenarios and export sf objects ---------------------------

#Scenario 1
rhine_rci_scenario1_sf <- rhine_rci_scenario1 %>%
  left_join(reaches) %>%
  rename(EdgeID= name) %>%
  mutate(EdgeID= as.numeric(EdgeID)) %>%
  left_join(river_net_simplified %>%
              dplyr::select(-length,-riverconn_length,-lake)) %>%
  st_as_sf()

rhine_rci_scenario1_sf%>%
  mapview(zcol= "index")


saveRDS(rhine_rci_scenario1_sf,"data/rci_scenarios/rhine_current_rci_LakePassable_sf.rds")

#lake to zero
rhine_rci_scenario1_LakeZero_sf <- rhine_rci_scenario1_LakeZero %>%
  left_join(reaches) %>%
  rename(EdgeID= name) %>%
  mutate(EdgeID= as.numeric(EdgeID)) %>%
  left_join(river_net_simplified %>%
              dplyr::select(-length,-riverconn_length,-lake)) %>%
  st_as_sf()

rhine_rci_scenario1_LakeZero_sf%>%
  mapview(zcol= "index")

saveRDS(rhine_rci_scenario1_LakeZero_sf,"data/rci_scenarios/rhine_current_rci_LakePassable_LakeZero_sf.rds")

# Scenario 2
rhine_rci_scenario2_sf <- rhine_rci_scenario2 %>%
  left_join(reaches) %>%
  rename(EdgeID= name) %>%
  mutate(EdgeID= as.numeric(EdgeID)) %>%
  left_join(river_net_simplified %>%
              dplyr::select(-length,-riverconn_length,-lake)) %>%
  st_as_sf()


saveRDS(rhine_rci_scenario2_sf,"data/rci_scenarios/rhine_current_rci_LakeBarrier_sf.rds")

# lake to zero
rhine_rci_scenario2_LakeZero_sf <- rhine_rci_scenario2_LakeZero %>%
  left_join(reaches) %>%
  rename(EdgeID= name) %>%
  mutate(EdgeID= as.numeric(EdgeID)) %>%
  left_join(river_net_simplified %>%
              dplyr::select(-length,-riverconn_length,-lake)) %>%
  st_as_sf()


saveRDS(rhine_rci_scenario2_LakeZero_sf,"data/rci_scenarios/rhine_rci_LakeBarrier_LakeZero_sf.rds")

#Scenario 3 with passable lakes
rhine_rci_scenario3_LakePassable_sf <- rhine_rci_scenario3_LakePassable %>% 
  left_join(reaches) %>%
  rename(EdgeID= name) %>% 
  mutate(EdgeID= as.numeric(EdgeID)) %>% 
  left_join(river_net_simplified %>% 
              dplyr::select(-length,-riverconn_length,-lake)) %>% 
  st_as_sf() 


saveRDS(rhine_rci_scenario3_LakePassable_sf,"data/rci_scenarios/rhine_rci_natural_LakePassable_sf.rds")

#lake to zero
rhine_rci_scenario3_LakePassable_LengthZero_sf <- rhine_rci_scenario3_LakePassable_LakeZero %>% 
  left_join(reaches) %>%
  rename(EdgeID= name) %>% 
  mutate(EdgeID= as.numeric(EdgeID)) %>% 
  left_join(river_net_simplified %>% 
              dplyr::select(-length,-riverconn_length,-lake)) %>% 
  st_as_sf() 


saveRDS(rhine_rci_scenario3_LakePassable_LengthZero_sf,"data/rci_scenarios/rhine_rci_natural_LakePassable_LengthZero_sf.rds")

# Scenario 3 with lakes as barriers
rhine_rci_scenario3_LakeBarriers_sf <- rhine_rci_scenario3_Lake_Barriers %>% 
  left_join(reaches) %>%
  rename(EdgeID= name) %>% 
  mutate(EdgeID= as.numeric(EdgeID)) %>% 
  left_join(river_net_simplified %>% 
              dplyr::select(-length,-riverconn_length,-lake)) %>% 
  st_as_sf() 


saveRDS(rhine_rci_scenario3_LakeBarriers_sf,"data/rci_scenarios/rhine_rci_natural_Lake_Barriers_sf.rds")

#lake to zero
rhine_rci_scenario3_LakeBarriers_LengthZero_sf <- rhine_rci_scenario3_Lake_Barriers_LengthZero %>% 
  left_join(reaches) %>%
  rename(EdgeID= name) %>% 
  mutate(EdgeID= as.numeric(EdgeID)) %>% 
  left_join(river_net_simplified %>% 
              dplyr::select(-length,-riverconn_length,-lake)) %>% 
  st_as_sf() 


saveRDS(rhine_rci_scenario3_LakeBarriers_LengthZero_sf,"data/rci_scenarios/rhine_rci_natural_Lake_Barriers_LengthZero_sf.rds")

#visualize maps
mapview(rhine_rci_scenario1_sf,zcol="index")+

mapview(rhine_rci_scenario1_LakeZero_sf,zcol="index")+

mapview(rhine_rci_scenario2_sf,zcol="index")+

mapview(rhine_rci_scenario2_LakeZero_sf,zcol="index")+

mapview(rhine_rci_scenario3_LakeBarriers_sf,zcol="index")+

mapview(rhine_rci_scenario3_LakeBarriers_LengthZero_sf,zcol="index")+

mapview(rhine_rci_scenario3_LakePassable_sf,zcol="index")+

mapview(rhine_rci_scenario3_LakePassable_LengthZero_sf,zcol="index")

#export maps for sharing
library(tmap)

source('scripts/00-load-spatial.R')

rci_list <- list(rhine_rci_scenario1_sf,
                   
                   rhine_rci_scenario1_LakeZero_sf,
                   
                   rhine_rci_scenario2_sf,
                   
                   rhine_rci_scenario2_LakeZero_sf,
                   
                   rhine_rci_scenario3_LakeBarriers_sf,
                   
                   rhine_rci_scenario3_LakeBarriers_LengthZero_sf,
                   
                   rhine_rci_scenario3_LakePassable_sf,
                   
                   rhine_rci_scenario3_LakePassable_LengthZero_sf)


scenarios <- c("current_rci_lakes_passable",
               "current_rci_lakes_passable_noLength",
               "current_rci_lakes_barrier",
               "current_rci_lakes_barrier_noLength",
               "natural_rci_lakes_barrier",
               "natural_rci_lakes_barrier_noLength",
               "natural_rci_lakes_passable",
               "natural_rci_lakes_passable_noLength"
               )

names(rci_list)<- scenarios


for (i in names(rci_list)) {
  
  rci_plot <- tm_shape(rci_list[[i]]) +
    tm_lines(col = "index", 
            palette = "viridis",
            # palette = c("#a5a6a8","#1f4bc9"),
            # style = "cat",
            colorNA = 'transparent', 
            legend.show = T)+ 
    tm_shape(lakes) +
    tm_polygons(border.col = "black", col = "white",alpha = 0, legend.show = F, lwd = 0.5) + 
    tm_layout(frame = F,
              bg.color = "transparent",
              title = paste0(i," index"))
  
  tmap_save(rci_plot,paste0("figures/",i,"_index.pdf"))
  
}

  

  
# Scenario: treating inflow/outflow points to lakes as barriers -----------

# mapview(network_links)
# 
# #compute lake buffer
# lake_buffer <- st_buffer(shape_lakes,500)
# 
# mapview(lake_buffer)+network_links+river_net_lakeID
# 
# lake_points <- network_links %>% 
#   st_filter(shape_lakes,.predicate = st_intersects) 
# 
# mapview(lake_points,zcol= "type")+river_net_lakeID
# 
# network_links_lakes <- network_links %>% 
#   mutate(type= if_else(id_links %in% lake_points$id_links, "lake",type)) %>% 
#   mutate(pass_u= if_else(type== "lake",0.1,pass_u)) %>% 
#   mutate(pass_d= if_else(type== "lake",0.1,pass_d))
#   
# river_graph_lakes <- create_network(network_links_lakes, river_net_lakeID, outlet)
# 
# saveRDS(river_graph_lakes,"RiverConnectivity/output/River_graph_lakes_noPassability.rds")
# 
# #compute RCI index
# 
# #give "lake barriers" an ID
# river_graph_lakes %>%
#   tidygraph::as_tbl_graph() %>% 
#   
#   
# 
# river_lake_barrier_rci <- index_calculation(river_graph_lakes,
#                                     index_type = "reach",
#                                     index_mode = "to",
#                                     weight = "length",
#                                     dir_fragmentation_type = "asymmetric",
#                                     B_ij_flag = FALSE)
# 
# saveRDS(river_lake_barrier_rci,"RiverConnectivity/output/rhine_reach_connectivity_lakeZero.rds")
# 
# reaches <- igraph::as_data_frame(river_lake_barrier_rci,"vertices")
# 
# reaches_rci_lake_barrier_sf <- river_lake_barrier_rci %>% 
#   left_join(reaches) %>%
#   rename(EdgeID= name) %>% 
#   mutate(EdgeID= as.numeric(EdgeID)) %>% 
#   left_join(river_net_lakeID %>% 
#               dplyr::select(-length,-riverconn_length,-lake,-CUM_LEN,-STRAHLE)) %>% 
#   st_as_sf()
# 
# mapview(reaches_rci_lake_barrier_sf,zcol= "index")
# 
# saveRDS(reaches_rci_lake_barrier_sf,"RiverConnectivity/output/rhine_reach_connectivity_lakeBarrier_sf.rds")
# 
# # Compare scenarios -------------------------------------------------------
# 
# 
# rci_scenario1 <- read_rds("RiverConnectivity/output/rhine_present_reach_connectivity_index_oct25_sf.rds")
# rci_scenario2 <- read_rds("RiverConnectivity/output/rhine_reach_connectivity_lakeZero_sf.rds")
# 
# mapview(rci_scenario1,zcol= "index")
# mapview(rci_scenario2,zcol= "index")
# 
# # 2) Scenario with inflow/outflow locations at lakes treated as barri --------
# 
# 
# lake_pts <- st_collection_extract(lake_rivers, "POINT")
# 
# mapview(lake_rivers)
# 
# rivers <- river_net_simplified %>% 
#   dplyr::select(EdgeID) %>% 
#   st_make_valid()
# 
# 
# raw_lake_pts <- suppressWarnings(st_intersection(st_geometry(rivers), shape_lakes))
# 
# lake_pts <- st_collection_extract(raw_lake_pts, "POINT")
# 
# if (length(lake_rivers) == 0) {
#   stop("No river–lake boundary crossings found. Try increasing 'snap_tol' or check your data/CRS.")
# }
# 
# 
# # calculate shortest paths between vertices
# net = as_sfnetwork(river_net_simplified) 
# 
# # identify nodes that belong to lakes and nodes that belong to rivers
# # weight edges by length
# net <- net %>%
#   mutate(lake_nodes = node_intersects(shape_lakes)) %>% 
#   activate("edges") %>%
#   mutate(weight = edge_length())
# 
# # extract lake points
# lake_points <- net %>% 
#   activate("nodes") %>% 
#   filter(lake_nodes== TRUE) %>% 
#   st_as_sf() 
# 
# # extract river points
# river_points <- net %>% 
#   activate("nodes") %>% 
#   filter(lake_nodes== FALSE) %>% 
#   st_as_sf() 
# 
# mapview(lake_points)+shape_lakes
# 
