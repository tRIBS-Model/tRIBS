<!--- CHANGELOG.md --->
# Changelog 
All notable changes to this project are documented in this file. Each entry is a brief summary; for full details, see the tRIBS Wiki or the linked pull request.

## [6.1.0] -[Unreleased]

### Added
* **Non-Delaunay Mesh Warning:** Meshes read from files (`OPTMESHINPUT = 1`) are now checked at startup to make sure they are Delaunay. Voronoi cells are built from triangle circumcenters, so a non-Delaunay triangle pair can make a cell non-convex or self-intersecting. Such cells get the wrong area and wrong resampled grid values. The model prints a warning with the number of affected edges and the node IDs and coordinates of the first 10, then continues. Meshes triangulated by tRIBS itself (`OPTMESHINPUT = 2`) are not checked, and model results do not change. ([#137](https://github.com/tRIBS-Model/tRIBS/pull/137))
* **Zero Rain for Missing Rainfall Grids:** A new optional keyword, `OPTMISSINGRAIN`, sets what happens when a rainfall grid is missing (`RAINSOURCE = 1`). With 0 (the default) the run stops at startup and lists the missing files. With 1 the interval has zero rain, so grids are only needed for intervals with rain. The number of missing grids is printed at the end of the run.

### Fixed
* **Energy Flux Outputs Under Snow:** Under snow, the ground energy balance does not run, and its outputs are meant to be zero, with the snowpack's fluxes in the `sn*` columns instead. `NetRad` and `Gflux` were never cleared, though. The other ground and snowpack fluxes were cleared only on some snow paths. The snowpack flux columns were also mislabelled `kJ_m2` but hold W/m² (positive toward the pack): pixel `snLHF`, `snSHF`, `snGHF`, `snPHF`, `snRLout`, `snRLin` and `snRSin`, and `.mrf` `AvSLHF` through `AvSRSI`, are now `_W_m2`. `U`, `DU` and `Uerror` stay `kJ_m2` (pack energy, and its change and error per ET step).
* **Channel Transmission Losses:** With `OPTPERCOLATION = 1` or `2`, the routing solver removed the full bed loss even when the channel held less water, and the reported loss (`ChannelPerc`) was booked repeatedly from recession depths that never drained. Losses are now capped at the water available at each node, the same value is used by the solver and the outputs, and reported losses match the water removed from the channel. Reported `ChannelPerc` drops substantially (40-65x lower in the Big Spring benchmark).
* **Hillslope Velocity at Low Stream Flow:** Hillslope travel velocity, `KINEMVELCOEF·(Q/A)^FLOWEXP`, used the minimum flow (`BASEFLOW`, now `HILLVELMINFLOW`, scaled by contributing area) only when the stream discharge was exactly zero. Any tiny nonzero discharge gave a velocity near zero, so runoff generated during recession tails got travel times of weeks to effectively forever and sat in the stream-node queues. The minimum flow is now a floor on the discharge used for the velocity, as documented in the original model documentation. Travel time is also capped at 10^6 hours.
* **Routing Solver Iteration Limit:** When the channel solver reached its iteration limit, it left the reach at the previous step's levels (dropping that step's inflow) and leaked its work arrays. It now keeps the last iterate.
* **Routing State on Restart:** Queued hillslope runoff at stream nodes was restored with step numbers from the original run, so it was never released after a restart (outlet volume lost). Reach outlet levels were matched by node ID, which reaches meeting at a confluence share, so in parallel runs the last record won. Queue steps are now shifted to the resumed clock and outlet levels are matched by reach position.
* **Solar Timing:** The sun position used for each ET/interception interval was computed one hour after the interval midpoint, so the modeled sun ran ahead of the meteorological forcing. The hour angle is now evaluated at the true midpoint of each interval. Sub-hourly ET/interception steps now include minutes and refresh the sun position every step. Sites at `UTCOFFSET = 0` also had a units error that shifted solar noon by several hours. This is fixed, and these sites must now give `CENTROIDLONG` as a signed value (west negative). ([#136](https://github.com/tRIBS-Model/tRIBS/pull/136))
* **Snow Energy Balance Error Output:** The snowpack energy-balance error is only computed when the full energy balance runs on an existing pack, but it was written to every node at every step. On all other steps (no snow, a new pack forming, or a pack melting out) a node reported the error left over from the previous node, or uninitialized memory at the start of a run, and that value was added to its cumulative total. The error is now 0 on those steps. Only the `Uerr`/`cUErr` columns in spatial outputs and `Uerror_kJ_m2` in pixel outputs change; all hydrologic outputs are unaffected. ([#137](https://github.com/tRIBS-Model/tRIBS/pull/137))
* **Sink Filling at the Basin Outlet:** When filling a closed depression, `tFlowNet::FillLakes` is meant to drain the depression straight to the basin outlet whenever the outlet borders it. After finding the outlet, though, it recorded the outlet's elevation as the lowest found so far. A neighboring node lower than the outlet that was checked afterwards then took its place, so whether a depression next to the outlet drained to it depended on the order the mesh stored its neighbors. The outlet now always takes priority. This only affects meshes with interior nodes lower than the outlet; other meshes give identical results. ([#137](https://github.com/tRIBS-Model/tRIBS/pull/137))
* **Lateral Groundwater Shape Factor Units:** Fixed a mm^2 to m^2 conversion (1.0E-5 instead of 1.0E-6) that over-applied the reduction of lateral groundwater flux into elongated Voronoi cells.
* **Wedge Collapse Mass Balance:** Fixed water being lost or created in `Perched_SurfSat` and `Storm_Unsat_Evol` when a wetting front or wedge reached the capillary fringe, mainly at sub-hourly `TIMESTEP`. These now collapse into the water table conservatively, as in `Perched_Evol`.
* **Impermeable Soils (`Ksat = 0`):** Fixed lateral inflow being discarded, soil moisture being reset every time step (which let groundwater drain the cell), and soil ET being created from nothing on cells with `Ksat = 0`.
* **Groundwater Recharge Output:** Fixed recharge output (pixel `Recharge`, spatial `RechDisch`) missing the water table change when a rising water table met a perched wedge. Hydrologic states are unaffected.
* **Verbose Mode:** Fixed verbose output (`-V`) changing model results. Verbose mode now only prints warnings.
* **Radiation Sheltering (`OPTRADSHELT` 1-3):** The sky view factor formula gave 0.785 on open flat ground instead of 1, which reduced diffuse shortwave and longwave radiation everywhere (Big Spring median 0.71, now 0.99). Horizon angles were stored under the opposite direction, only 8 of the 16 directions were distinct, and the direct-beam check always used the same horizon direction instead of the one facing the sun. Radiation reflected from surrounding terrain now uses 1 - sky view, which was negative with `OPTRADSHELT = 3`.
* **Snow Albedo in Canopy Sublimation:** The snow albedo is a single value shared by all nodes, and canopy snow sublimation read it before the current node had set its own. Each node therefore used the albedo of the node processed before it. Each node now sets its albedo at the start of the snow step.
* **Canopy Sublimation Without Observed Shortwave:** When incoming shortwave (`IS`) was missing from the weather data, canopy snow sublimation used the 9999.99 W/m² placeholder as the radiation. It now uses the modeled shortwave at the canopy.
* **Hillslope Albedo at Nodes Without a Canopy:** With `HILLALBOPT = 2`, snow-covered nodes without a canopy checked the previous node's canopy snow when choosing the hillslope albedo. They now use their own.
* **Snow Module With Pan Evaporation:** `OPTSNOW = 1` with `OPTEVAPOTRANS = 2` gave NaN snowpacks, because pan evaporation runs do not read the weather data the snow module needs. This combination now stops at startup with an error.
* **Snowpack Energy Balance:** Fixed seven bugs in the ground snowpack energy balance. Together they change snow accumulation, sublimation, and melt timing.
    * **Pack Temperature Reset:** The snowpack temperature was reset to air temperature (capped at 0 °C) every time step. This is now done only when a new pack forms.
    * **Rain Heat Counted Twice:** The latent heat of rain, and the cold content of new snow, were added to the pack energy twice. The heat flux also used precipitation above the canopy instead of what reaches the pack.
    * **Thin Packs:** Packs with less than 0.1 m of ice were given the heat capacity of a 0.1 m pack, which lost cold content each step. Pack temperature now uses the actual mass, and sensible heat and outgoing longwave are solved implicitly to keep thin packs stable.
    * **Stability Correction:** In very stable air, the aerodynamic resistance correction depended on vegetation height. The critical Richardson number is now 0.2 (was 0.1) and the correction uses the snow roughness length.
    * **Longwave Radiation:** Trees shaded the snow from sunlight but emitted no longwave to it. They now emit at air temperature over the same canopy fraction. Snow emissivity is now 0.97 for both emission and absorption (was 0.9 and 1.0), and with `OPTRADSHELT = 0` the sky view factor now reduces outgoing as well as incoming longwave.
    * **Cold Content Density:** Cold content was computed with the density of ice (920 kg/m³), but the pack mass is a water equivalent, so it was 8% too low. It now uses 1000 kg/m³.
    * **Small Leftover Packs:** Packs between 0.005 and 0.01 mm skipped the energy balance but were too large to be removed. Packs under 0.01 mm are now removed, and their water goes to the soil.
* **Canopy Snow Phase:** Rain falling on a snow-covered canopy was stored as snow, and canopy snow that unloaded was split into rain and snow by air temperature, so most of it became rain. These errors partly cancelled. The canopy now intercepts only snowfall, and unloaded snow reaches the pack as snow.
* **Canopy Interception with Gridded Land Use:** With `OPTLANDUSE = 1` or `2`, the check for whether a node has a canopy read the throughfall coefficient from the land use table, even when `TF` was gridded. 
* **Surface Energy Balance on Water-Limited Nodes:** The surface temperature was solved with latent heat computed from the soil stress factors, but the soil ET supply cap was applied afterwards. Where the column could not supply that ET, mostly nodes with the water table at bedrock, the energy balance kept a latent heat flux of up to about 250 W/m² that never left as water, and the surface stayed several °C too cool. The energy balance now uses the same cap, so latent heat matches the delivered ET.
* **Extra Row at the End of the MRF and RFT Files:** When `RUNTIME` was a multiple of `OPINTRVL`, the `.mrf` and `.rft` files ended with an extra row one output interval past the end of the run.
* **Partial Last Row in the MRF and RFT Files:** When `RUNTIME` was not a multiple of `OPINTRVL`, the last `.mrf` and `.rft` row covers less than one output interval but was averaged over the full interval and stamped with the end of that interval.
* **First Interval of Gridded Rainfall:** With `RAINSOURCE = 1`, the first rainfall grid was found but never applied, so the first interval of every run, including restarted runs, had zero rain. It is now applied.
* **Missing Rainfall Grids:** With the old `-A` option, intervals with a missing rainfall grid were given the rain of the next available file, so that rain was counted more than once. With `OPTMISSINGRAIN = 1`, which replaces `-A`, they have zero rain.
* **High Rainfall Rates:** Gauge rates above 200 mm/hr were treated as missing and replaced by the previous value, and gridded rates above 250 mm/hr were set to zero. Both are now used as given, with a warning.
* **Soil Heat Flux With Sub-Hourly Rainfall:** With `OPTSNOW = 1` and `RAININTRVL` shorter than `METSTEP`, the surface energy balance ran every rainfall interval, but its ground heat flux and soil temperature used `METSTEP`.
* **Groundwater Flow Near Bedrock:** Lateral groundwater flow into a neighboring node was blocked when that node's water table was deeper than the bedrock of the node the water came from. It is now compared with the neighbor's own bedrock depth.
* **Water Created When a Wetting Front Reached the Water Table:** When a surface-saturated wetting front met the water table, during a storm or as groundwater rose, the soil column was set to saturated even if it did not hold enough water.
* **Lateral Unsaturated Flow on Restart:** Restart files did not include the lateral unsaturated outflow (`Qpout`) of each node, so a restart during a storm changed soil moisture and water table depths, mainly with `Au` greater than 1.
* **Missing Data in the Sheltering DEM:** With `OPTRADSHELT` 1-3, nodata cells in `DEMFILE` were used as elevations, which gave wrong horizon angles and a sky view factor near zero at nodes along the edge of a clipped DEM. Nodata cells are now skipped. Nodes with no DEM data are not sheltered, and a warning gives their number.
* **Long `DEMFILE` Paths:** `DEMFILE` paths of 50 characters or more overflowed a fixed-size buffer and corrupted memory. The limit is now about 200 characters, as for other input files.
* **Input Grids That End North of the Basin's Southern Edge:** Nodes south of an input grid were given values from its northern edge.
* **Dynamic Land Use Grids at the Start of a Run:** With `OPTLANDUSE = 1`, grids dated before `STARTDATE` or after the end of the run were ignored. If the first grid found was dated after `STARTDATE`, which is common after a restart, the land use table value was used for part of the run. The grids on either side of the run are now used, and if there is no earlier grid the first one applies from the start.
* **Land Use Fractions of Exactly 1:** With `OPTLANDUSE` 1 or 2, a gridded albedo, throughfall, transmission, or vegetation fraction of 1 could stop the run as out of range, because averaging the grid over a mesh cell gave a value slightly above 1.

### Changed & Refactored
* **Missing Rain Gauge Data:** Missing gauge rainfall (blank, negative, or 9999 and above) was filled with the previous valid value without a warning. The run now stops at startup and reports the first missing time.
* **`BASEFLOW` Renamed to `HILLVELMINFLOW`:** The keyword never added baseflow to the channels. Its only use is as the minimum outlet discharge (scaled by contributing area) in the hillslope velocity relation, and the new name says so. Input files that still use `BASEFLOW` run unchanged and print a deprecation warning. If both keywords are present, `HILLVELMINFLOW` is used.
* **Channel Routing Scheme:** The kinematic wave solver in `tKinemat` created water during recessions, because its absolute convergence tolerance left channel depths frozen and the scheme produced negative depths that were clamped back to a positive value. Routing now uses an implicit upwind finite volume scheme with a flow-scaled convergence tolerance, and no longer creates water (Big Spring routing mass error went from 9% to under 0.1% of runoff). Peak flows and timing for larger events are nearly unchanged, but recession tails are slightly lower and outlet volumes are a few percent smaller, so existing calibrations should be rechecked.
* **Faster Startup on Large Meshes:** Sorting nodes into flow order at startup (`tFlowNet::SortNodesByNetOrder` and `SortStreamNodes`) took time proportional to the square of the node count. The sort now tracks the preceding node, and the stream sort scans only stream nodes on each pass. Nodes end up in the same order, so model results are identical.
* **Faster Basin-Average Output Accumulation:** Each time step, `tFlowNet::SurfaceFlow` added every node's contribution to the basin-average outputs through about 23 separate `store_saturation` calls per node, about 10% of serial runtime. The sums are now kept in a local array during the node loop and written to the output bins once per step.

### Removed
* **`-A` Option and `RAINSEARCH`:** The `-A` command-line option is replaced by the `OPTMISSINGRAIN` keyword. `RAINSEARCH` is no longer used and can be left in existing input files. Without `OPTMISSINGRAIN = 1`, a run now also stops when its first rainfall grids are missing; before, it searched ahead for the first available file.
* **Runon Module Disabled:** `OPTRUNON = 1` now stops the model at startup with an error. The existing runon scheme double-counted water routed from upslope cells and is being redesigned. Runs with `OPTRUNON = 0`, or without the keyword, are unaffected. ([#137](https://github.com/tRIBS-Model/tRIBS/pull/137))

---

## [6.0.1] - 10/29/2026
v6.0.1 is a minor release that fixes a bug in sub-hourly gridded precipitation and makes small improvements to the partitioning workflow introduced in v6.0.0.

### Added
* **Partition-Only Mode in Serial:** The partition-only mode introduced in v6.0.0 (`PARALLELMODE = 2`) could only run in the parallel executable and required one processor per partition, even though partitioning does not need more than one processor. It now also runs in the serial `tRIBS` executable. A new optional keyword, `NUMPARTITIONS`, sets the number of partitions to generate: it is required in serial and overrides the MPI process count in parallel. Only the mesh, channel, and reservoir inputs are read; soil, land use, groundwater, forcing, output, and restart inputs may be omitted. ([#134](https://github.com/tRIBS-Model/tRIBS/pull/134))

### Fixed
* **Sub-hourly Gridded Precipitation:** Fixed a bug that inflated sub-hourly gridded precipitation by a factor of 1/`RAININTRVL`. Gridded values are now read as rates in mm/hr, the same as point inputs. Hourly simulations were unaffected. ([#133](https://github.com/tRIBS-Model/tRIBS/pull/133))

### Changed & Refactored
* **Master-Only Partitioning in Parallel:** In v6.0.0, every processor rank partitioned the stream reach graph separately, and the model assumed all ranks reached the same result. Partitioning now runs only on the master rank, which broadcasts the result to the other ranks. If reading `GRAPHFILE` or partitioning fails, all ranks now exit together instead of crashing or hanging. ([#134](https://github.com/tRIBS-Model/tRIBS/pull/134))

---

## [6.0.0] - 08/25/2026
v6.0.0 is a major release focused on simplifying the user experience and streamlining the codebase, thus is not backwards compatible with previous versions. This version introduces a major rework of the main input file, standardized input/output file formats, complete rework of the restart module, improvements to snow physics, adds modern raster support via GDAL, and implements optimizations to improve simulation performance. **To view examples of the updated v6.0.0 input structure and the new snow parameter files (.spf), please visit our [Model Benchmark Repository](https://github.com/tRIBS-Model/tRIBS-benchmarks).**

The v6.0.0 changes listed below are abbreviated. For specific details refer to the tRIBS Wiki or the pull request links associated with the changes below.

### Added
* **GDAL Integration:** Added optional build configuration to link against GDAL, allowing tRIBS to read a wide variety of binary raster formats. Includes a new `WITH_GDAL` CMake flag. ([#103](https://github.com/tRIBS-Model/tRIBS/pull/103))
* **Static Land Use Grids:** Added `OPTLANDUSE = 2` to allow reading spatially variable but temporally constant land use parameters from non-timestamped rasters. ([#102](https://github.com/tRIBS-Model/tRIBS/pull/102))
* **Snow Parameter File:** Users can now provide a dedicated `.spf` file for snow physics constants, moving away from hardcoded defaults. ([#104](https://github.com/tRIBS-Model/tRIBS/pull/104))
* **New Snow Physics:** ([#104](https://github.com/tRIBS-Model/tRIBS/pull/104))
    * **Dynamic Density:** Implemented snow compaction and density evolution based on Jordan (1991) and Anderson (1976).
    * **Liquid Water Routing:** Added a physically-based routing scheme accounting for holding capacity and conductivity (Colbeck 1972).
    * **Phase Partitioning:** Added user-selectable thresholds for Wet-bulb or Air Temperature to determine precipitation phase.
* **Snow Outputs:** Added `Snow Depth` and `Snow Density` to standard pixel and dynamic output routines. ([#104](https://github.com/tRIBS-Model/tRIBS/pull/104))
* **Standardized Hydrologic Outputs:** All output files that report hydrologic variables have been standardized to CSV format with a single header line. ([#114](https://github.com/tRIBS-Model/tRIBS/pull/114))
* **Parallel Outputs:** Previously when running the model in parallel the outputs would get written to an individual file for each processor which required merging later by the user. All outputs are now merged on the head node before writing. ([#118](https://github.com/tRIBS-Model/tRIBS/pull/118))
* **Standardized Hydrologic Inputs:** All forcing and parameter input files were standardized to CSV format with a single header line. Centroid latitude, longitude, and UTC timezone offset are no longer specified in the station and gridded data files. ([#116](https://github.com/tRIBS-Model/tRIBS/pull/116))
* **Root Zone Depth:** Previously root zone depth used for determining soil moisture for calculating plant transpiration was hardcoded at 1m. Root zone depth is now a land use parameter that can be provided in the land use table or gridded. Users who do not want to use this feature can specify `9999.99` in the land use table to use the original default of 1m. ([#117](https://github.com/tRIBS-Model/tRIBS/pull/117))
* **Restart Module Overhaul:** The rarely used restart mechanism in the model was completely rewritten to only include the necessary variables for restarting the model. A restart file can be used to hot start any simulation (with the same mesh) with no dependence on simulation time/dates or the number of parallel processors used. ([#119](https://github.com/tRIBS-Model/tRIBS/pull/119))
* **Optional Stomatal Resistance Scaling:** In addition to the built-in diurnal stomatal resistance scaling, users can now provide a new parameter file that contains monthly scaling ratios. If left unspecified the default behavior is no motnhly scaling. ([#121](https://github.com/tRIBS-Model/tRIBS/pull/121))
* **Node Based Outputs:** Previously node based outputs in either the `*.pixel` or `*.qout` files could only be specified using the node ID which required the user to run the model first. The node input files were reworked to accept either the node ID, like before, or a XY coordinate pair. With the XY coordinates the model will find the closest node nearby and let the user node what was selected. ([#123](https://github.com/tRIBS-Model/tRIBS/pull/123))
* **Land Use Input Validation:** Land use parameters are now checked at startup for both the parameter table and time-varying grids. Non-numeric table entries and physically out-of-range values (e.g. `VegFraction > 1`, which corrupts the canopy water balance) stop the model with a descriptive message naming the parameter and its location. The `9999.99` no-data placeholder is still accepted for grid-supplied parameters. ([#125](https://github.com/tRIBS-Model/tRIBS/pull/125))
* **In-Process Reach Partitioning:** Running tRIBS in parallel no longer requires the standalone MeshBuilder tool and its external `gpmetis` and perl script workflow to produce a partition graph file. METIS (v5.2) is now included in the source tree and compiled into the binary, and the stream reach graph is built and partitioned at runtime. ([#126](https://github.com/tRIBS-Model/tRIBS/pull/126))
* **Partition-Only Mode:** Added `PARALLELMODE = 2`, which builds the mesh and stream network, writes the partition graph file, prints partition statistics, then exits without running the simulation. Statistics include per-partition reach, headwater, and node counts, the load balance and the floor set by the largest indivisible reach, and the channel and subsurface connections that cross processor boundaries. ([#126](https://github.com/tRIBS-Model/tRIBS/pull/126))

### Fixed
* **ET Partitioning:** Fixed a scaling bug in `tEvapoTrans` where unscaled vegetation rates were subtracted from potential ET. ([#107](https://github.com/tRIBS-Model/tRIBS/pull/107))
* **Snow Fluxes:** Removed the vegetation fraction scaling on sublimation and evaporation from the ground snowpack. ([#107](https://github.com/tRIBS-Model/tRIBS/pull/107))
* **tIntercept Memory Leak:** Resolved a crash occurring at simulation termination due to improper deallocation of grid filenames when interception was disabled. ([#102](https://github.com/tRIBS-Model/tRIBS/pull/102))
* **Sub-hourly Precipitation:** Resolved a bug when using sub-hourly precipitation inputs with the snow module turned on caused by the snow module using the wrong timestep. ([#111](https://github.com/tRIBS-Model/tRIBS/pull/111))
* **Channel Transmission Losses:** Refactored and fixed multiple bugs related to the channel transmission losses. Previous versions capped transmission losses to the available volume of lateral fluxes into the stream node at each timestep. ([#112](https://github.com/tRIBS-Model/tRIBS/pull/112))
* **Surface Temperature Inputs:** Fixed multiple bugs related to point or gridded surface temperature input. This feature is valuable but was rarely used, now functioning as expected: each timestep surface temperature is calculated using input surface temperature as the initial state. When surface temperature is not provided calculated surface temperature evolves freely from the energy balance (same as before). ([#116](https://github.com/tRIBS-Model/tRIBS/pull/116))
* **Groundwater Solver Hang (Lambert W):** Fixed an infinite loop in the water table solver (`tHydroModel::LambertW`) that could cause the model to hang indefinitely (100% CPU, no further output) for narrow combinations of saturated hydraulic conductivity, and the conductivity decay parameter `f`. An operator error in the Halley iteration's termination condition let the iteration count cap be bypassed. Additionally, when the Lambert W argument falls below the limit (`-1/e`), the solver now clamps to the value (`W₀(-1/e) = -1`) instead of driving the iteration into a non-convergent region. ([#124](https://github.com/tRIBS-Model/tRIBS/pull/124))
* **Unsaturated Zone Water Balance:** Fixed several mass-balance errors in `tHydroModel::UnSaturatedZone` that created or destroyed small amounts of water. Evapotranspiration is now supply-limited before it is committed so reported ET cannot exceed the water deliverable above the water table pinned at bedrock (`tHydroModel::MaxSoilETRate`); the `WTStaysAtSurf` and `WTGetsToSurf` surface-runoff partitions now conserve net influx when net rainfall is negative under lateral inflow; and the `Perched_Evol` wedge collapse conserves column moisture instead of resetting it to a fixed value. ([#125](https://github.com/tRIBS-Model/tRIBS/pull/125))
* **Snow Pack Mass Balance:** Corrected a sign error in `tSnowPack` where, when evaporation or sublimation demand exceeded the remaining liquid or ice store, the loss was recorded with the wrong sign, producing a mass-balance error as the pack disappeared. ([#125](https://github.com/tRIBS-Model/tRIBS/pull/125))
* **Channel Transmission Loss Reporting:** Fixed a unit mismatch that truncated the transient channel-conductivity period to zero under sub-hourly timesteps, and corrected the MRF `ChannelPerc` output, which booked the full Darcy loss rate off negligible flow depths and accumulated it with a hardcoded timestep. Reported losses are now capped at the water available to each stream node and integrated over the routing timestep; the routing solver itself is unchanged. ([#125](https://github.com/tRIBS-Model/tRIBS/pull/125))
* **Sub-hourly Forcing:** The original formulation of the snow module was not written to allow any input other than an hourly timestep with hourly forcing data. This has been fixed. Additionally, there were multiple problems with the output accumulators when using sub-hourly forcing that were corrected.
* **Transpiration Factor Units:** Fixed a unit mismatch in `tEvapoTrans::ComputeETComponents` where the psychrometric constant was used in kPa/K while the Clausius-Clapeyron slope was in Pa/K, causing the transpiration factor to be evaluated with a psychrometric term two orders of magnitude too small. Transpiration rates change in all simulations. ([#129](https://github.com/tRIBS-Model/tRIBS/pull/129))

### Changed & Refactored
* **Input Simplification:** Streamlined the `.in` file by removing legacy or unused options including:
    * Stochastic storm generator. ([#97](https://github.com/tRIBS-Model/tRIBS/pull/97))
    * RIBS-output compatibility and alternative visualization options. ([#107](https://github.com/tRIBS-Model/tRIBS/pull/107))
    * Conditional header writing (headers are now always written). ([#107](https://github.com/tRIBS-Model/tRIBS/pull/107))
    * Simplified gridded rainfall options; the model now standardizes on mm/hr for both point and gridded data. ([#98](https://github.com/tRIBS-Model/tRIBS/pull/98))
    * Removed HydroMetConverter options for converting meteorologcial inputs from various sources internally. ([#96](https://github.com/tRIBS-Model/tRIBS/pull/98))
    * Simplified `OPTEVAPOTRANS` to support only the Penman-Monteith method for calculating ET. ([#107](https://github.com/tRIBS-Model/tRIBS/pull/107))
    * Simplified `OPTMESHINPUT` to support only pre-generated 4-mesh files or points files. ([#107](https://github.com/tRIBS-Model/tRIBS/pull/107))
    * Simplified `OPTINTERCEPT` to support only the Rutter method for calculating canopy interception. ([#109](https://github.com/tRIBS-Model/tRIBS/pull/109))
    * Removed multiple command line options that were either dead code or neaver used in practice. ([#113](https://github.com/tRIBS-Model/tRIBS/pull/113))
    * Removed legacy forecast module. ([#115](https://github.com/tRIBS-Model/tRIBS/pull/115))
* **C++ Performance Optimizations:** ([#107](https://github.com/tRIBS-Model/tRIBS/pull/107), [#120](https://github.com/tRIBS-Model/tRIBS/pull/120)) 
    * Overall performance optimizations have shown to be around a 15 to 20% improvement in total wall time.
    * **Memory Management:** Refactored geometry functions (`FindIntersectionCoords`, `PlaneFit`, and `setRVtx`) to pass `tArray<double>` by `const` reference, eliminating massive heap allocation overhead.
    * **Math:** Replaced `pow()` calls with `x*x` and `sqrt()` in core physics loops to reduce CPU cycles.
    * **Standardization:** Unified platform-specific headers and replaced `sprintf` with `snprintf` for modern compiler compatibility.
    * **Basin Averaged Outputs:** The functions related to saving the array with the data for the *.mrf output were found to be very computationally intensive. The code was refactored to improve performance.
* **Error Warning Outputs:** While running the model in parallel there were multiple error messages that would be duplicated across all processor ranks or other issues resulting in massive log files. Many error messages modified to only print 10 times before being silenced.
* **Solar Position Calculation Inputs:** Previously the input values for solar position calculations were required in multiple input files. They have been moved to the main input file under the keywords: `UTCOFFSET`, `CENTROIDLAT`, and `CENTROIDLONG`. ([#116](https://github.com/tRIBS-Model/tRIBS/pull/116))
* **Vertical-normal Inputs:** Before v6.0.0 the initial groundwater depth and depth to bedrock were assumed to to be slope-normal. This resulted in the model outputs showing depths deeper than what the user input. Now the inputs are vertical depths. ([#128](https://github.com/tRIBS-Model/tRIBS/pull/128))

### Removed
* Removed legacy code related to changes in main input file listed above.
* Removed unused platform-specific `#ifdef` blocks in headers. ([#107](https://github.com/tRIBS-Model/tRIBS/pull/107))
* Removed legacy debug printing in `tTriangulator`. ([#107](https://github.com/tRIBS-Model/tRIBS/pull/107))
* Removed legacy command-line flags that were either never used or obsolete. ([#113](https://github.com/tRIBS-Model/tRIBS/pull/113))
* Removed optional humidity inputs. Relative humdity is the only accepted humidity forcing. ([#116](https://github.com/tRIBS-Model/tRIBS/pull/116))
* Removed optional `Kpan` parameter for `OPTEVPOTRANS = 2`. Any input ET forcing is now used directly as Potential ET. ([#116](https://github.com/tRIBS-Model/tRIBS/pull/116))
* Removed `OUTHYDROFILENAME` input file keyword. All outputs are now written based on the keyword `OUTFILENAME`. ([#118](https://github.com/tRIBS-Model/tRIBS/pull/118))
* Removed `*.ctrl` output. This file was never used and is a legacy output from a debugging workflow. ([#118](https://github.com/tRIBS-Model/tRIBS/pull/118))
* Removed `ActEvp_mm_h` from pixel output files. Subsequent columns shift by one position. ([#129](https://github.com/tRIBS-Model/tRIBS/pull/129))

---

## [5.3.1] - 10/15/2025
### Added
* **Input Validation:** Added timestamp validation to rainfall and meteorological station input timeseries. Warning, older models will no longer run if there is missing data in the data files. ([#95](https://github.com/tRIBS-Model/tRIBS/pull/95))

### Fixed
* Fixed bug in Rutter interception scheme that could result in small amount of negative wet canopy evaporation. ([#94](https://github.com/tRIBS-Model/tRIBS/pull/94))
* Fixed bug when reading gridded landuse data that would result in the landuse table values being used instead under specific conditions.

---

## [5.3.0] - 08/16/2025
### Fixed
* **Canopy Water Balance:** Refactored `InterceptRutter` to calculate evaporation from the wet canopy internally. This corrects a small discrepancy in the canopy water balance previously handled in `tEvapoTrans`. ([#83](https://github.com/tRIBS-Model/tRIBS/pull/83))
* **Snow Interception:** Fixed vegetation fraction scaling; intercepted SWE now represents the actual state of the canopy rather than being incorrectly scaled. ([#83](https://github.com/tRIBS-Model/tRIBS/pull/83))
* **Raster Resampling:** Improved numerical stability of raster resampling in `tResample.cpp`. Fixed a bug with specific Voronoi polygon geometry that resulted in `NaN` values and mass balance errors. ([#86](https://github.com/tRIBS-Model/tRIBS/pull/86))
* **Mesh Geometry:** Fixed `ComputeVoronoiArea` function which was assigning incorrect area values to nodes connected to the outlet (node 0). ([#83](https://github.com/tRIBS-Model/tRIBS/pull/83))
* **Land Use Logic:** Resolved a bug where dynamic land use grids reverted to table values prematurely after the final interpolation interval. ([#85](https://github.com/tRIBS-Model/tRIBS/pull/85))
* **Dynamic Land Use:** Fixed incorrect model behavior when using dynamic land use grids with the interpolation option turned off (`luInterpOption = 0`). ([#85](https://github.com/tRIBS-Model/tRIBS/pull/85))
* **Timing:** Corrected `nodeHour` misalignment issues in `tEvapoTrans.cpp` and synchronized `julianDay()` and `SetSunVariables()` with the central `tRunTimer`. ([#84](https://github.com/tRIBS-Model/tRIBS/pull/84))

### Added
* **Soil Layer Control:** Added optional input parameters `SURFACESOILDEPTH` and `ROOTZONEDEPTH` (in mm) to allow user-defined layer depths (defaulting to 100mm and 1000mm for backward compatibility).
* **Gridded Parameters:** Added support for soil moisture stress thresholds for soil evaporation (`SE`) and plant transpiration (`ST`) in the gridded data file (`.gdf`). ([#85](https://github.com/tRIBS-Model/tRIBS/pull/85))
* **New Output Variables:** Added `Qunsat` to the Mean Response File (MRF) and `shortRadSlope` to pixel files. ([#83](https://github.com/tRIBS-Model/tRIBS/pull/83))
* **Error Handling:** Added a fatal error check for cases where `luInterpOption = 1` is selected but only a single raster is provided.

### Changed & Refactored
* **Output Standard:** Modified writing of soil water state variables in pixel, dynamic, and MRF files to convert from sloped state variables to vertical depths.
* **Solar Radiation:** Centralized slope, albedo, and vegetation corrections into `inShortWave()`, reducing redundancy and improving consistency across the energy balance module. ([#84](https://github.com/tRIBS-Model/tRIBS/pull/84))
* **ET Partitioning:** Updated `tEvapoTrans` to prioritize potential evaporation partitioning: first to wet canopy, then transpiration, and lastly soil evaporation.
* **Snow Physics Refactor:** ([#84](https://github.com/tRIBS-Model/tRIBS/pull/84))
    * Updated albedo decay function with a minimum albedo threshold.
    * Refactored latent and sensible heat flux for ground snowpack to prevent temperatures from dropping below zero when liquid water is present.
    * Incorporated Bulk Richardson Number stability correction for aerodynamic resistance.
* **Technical Cleanup:** 
    * Replaced non-standard Variable Length Arrays (VLAs) with `std::vector` for improved stability.
    * Removed hardcoded version numbers from source headers and updated copyright notices.
    * Cleaned up extraneous debug `cout` statements and fixed C17 compatibility standards.

---

## Version 5.2.1
### 6/21/2024
* Modified how tRIBS accounts for the condition when Nwt = Bedrock depth, through setting conditional cutoffs in the beta functions.
* Fixed some issues where meteorological variables were not correctly being initalized and set.
* Added black box testing feature for both Happy Jack and Big Spring benchmarks.
* Updated CMake with option to set a release or debug flag when building model.
###  5/12/2024
* Increased precision of time step in .qout files to two decimal points.
* Call to inShortWaveCan in tSnowPack::computeSub was commented out and needs to be fixed or removed
* Resolved issue related to Tso not properly being set.
* Setup proper initialization of skycover_flag
* Removed CNode::setrsrf(double value), was not being used.
* Removed unused variable BasAltitude, it was a red herring for debugging purposes, but otherwise useless
* Fixed bug, where vegetation fraction = 1, so that unloaded snow is not lost from the system. This was accomplished by conditionally checking if VF =1, then setting it to 0.99.
* Commented out 2012 modification of vegHeight for coeffH < 1 and resetting of coeffV = 0.1 in tSnowPack::resFactCalc. In specific cases (i.e. where coeffH < 1) may have caused some reduction in evaporation and sublimation from the snowpack.


## Version 5.2.0 — Summer/Fall 2023
The below information records some of the modifications leading to version 5.2.0. This documents the initial efforts to centralize the tRIBS code base with modernized  tools. Note this is not by any mean a complete record of modifications that occurred at this time. Additional information can be found in the Git logs.
### Added
- Added check to reservoir option in tKinemat.cpp
- Added catch tEvapoTrans to set evapSoil = 0 when bedrock depth = 0 and if coeffV cerr w/ exit(1) since this behavior is currently not represented in the model physics.
- Removed update of variable limit in tFlowResults object to avoid undefined behavior when restart function is used (tFlowNet.cpp L: 676).
- added tRIBSCodeReference.pdf to doc/ with doxygen
- updated build system with CMake functionality (CMakeLists.txt)
- Merged fixes from different versions of tRIBS code including from Josh Cederstrom, Ara Ko, Carlos Lizarraga, and Xiaoyang Tang
- added #include "tTimer.h" to tTimer.cpp
- markdown (md) subdirectory to display markdown files on github
- Catch for when groundwater == bedrock in tHydromodel
- Added docker file

### Fixed
- In tEvapoTrans::initialLUGridAssignment added num*Files>1 to conditional if statement to catch case where only one given landuse gird is available.
- Fixed issues with memory allocation related to reading files in tVariant and tEvapoTrans by replacing numeric values (i.e. 10) with the macro kMaxExt
- Merged/refactored tSnowIntercept.cpp with tSnowPack;
    - There was an issue of creating a separate instance of tEvapoTrans in tSnowIntercept as it this instance was never initialized and a probable source undefined behavior, including calls to read in meteorological data from station files.
    - To fix this issue I simplified both tSnowPack and tSnowIntercept by removing unused functions and variables, replaced code snippets that were pulled from tEvapoTrans functions (e.g., interpolatLUGrids, integratedLUVars, etc), created new function for self-contained sections of code (i.e checkShelter, updateRipeSnowPack, etc..) and moved the content of tSnowIntercept into tSnowPack.cpp. Note tRestart.cpp, tSimul.cpp, and CMakeLists.txt also needed to be updated to account for references to tSnowIntercept.
    - Other minor fixes include replacing 3.1416 with macro PI in sublimation functions for callSnowIntercept and commenting out define albedo in callSnowIntercept since that is updated in tSnowPack. Also added in Xiaoyang's fix for routing liquid for snow pack in the case of no precipitation heat flux.
- Updated tOutput.cpp.
  -In CreatAndOpenPixel removed numbers from the front of variables, replaced commas, and forward slashes with underscores. This was done to facilitate easier reading of .pixel files into python.
    - Increased precision in WritePixelInfo to standard of 7 for all variables. Precision varied from 1 to 7 prior to this change. At somepoint someone might want to evaluate if different levels of precision are warranted--but I updated to improve post model run calcuations on water balance estimates. Increased precision showed a minor but still noticeable change in values.
    - In CreateAndOpenOutLet and SetrInteriorOulet I put an >= to if statement checking outlets as nodeId =0  is valid, especially in single element runs.
    - - Fixed Compiler errors for Linux HPC
- Fixed multiple issues in tSnow classes
- Compiler errors related to assert statements with null pointers
- Compiler error for tPtrList.h (L 873) newlist.insertAtBack to newlist->insertAtBack
- Issue in tResample::convertToVoronoiFormat where L 1615-1617 InOrOut variable was not allocating enough memory
- If optres == 0, would define tReservoir/tResData as dangling pointer, fixed by making tReservoir public and setting as null if optres == 0.
- Commented out #include t*(parallel code).cpp in parallel header files because it led to redefinition
- Fixed memory errors related to parallel operation 

### Removed
- tSnowIntercept.cpp see above for details
- doc/doc/ (created by doxygen) will update in future with pdf of readthedocs verison
- removed register calls (no longer supported at c++ 17 or earlier)
- removed old make file

### Changed
- layout of folder structure all tRIBS source code is now in the [src](./../src) folder.

## Return to [README](../../README.md)

