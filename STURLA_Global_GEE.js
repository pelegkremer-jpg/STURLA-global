// ============================================================================
// STURLA GLOBAL ANALYSIS - Google Earth Engine processing script
// ============================================================================
// Companion code for: Kremer, P. "Scaling urban structure-temperature analysis:
// Global application of the STURLA classification to 11,214 urban areas"
// (manuscript under review).
//
// This Earth Engine script computes the STURLA classification (Structure of
// Urban Landscapes) for each grid cell of every urban centre in the GHS-UCDB
// database, joined with summer Landsat 8/9 Collection 2 Level-2 surface
// temperature (LST). The output is one CSV per region (or per country, for
// large countries) with the following columns:
//
//   cell_id      - deterministic unique cell identifier
//   city_name, country, region, climate, population
//   city_lat, city_lon       - centroid of the urban area
//   latitude, longitude      - cell centroid (500 m grid)
//   resolution_m, threshold  - parameters
//   T, G, B, W, P, L, M, H   - fractional cover (0-1) of each STURLA component
//   sturla_code              - bitmask integer; bits T=1 G=2 B=4 W=8 P=16 L=32 M=64 H=128
//   LST                      - mean summer-daytime land surface temperature (degrees C)
//
// Methodological notes:
//   - LST is per-pixel QA-masked via QA_PIXEL (cloud, dilated cloud, cirrus,
//     cloud shadow, snow); scene-level CLOUD_COVER < 80% is permissive because
//     per-pixel masking handles cloud removal.
//   - latitude/longitude are CELL coordinates; city_lat/city_lon preserve the
//     UCDB centroid.
//   - sturla_code is computed in GEE; R post-processing converts it to a
//     class-name string (e.g., "TGPL") via bitwise unpacking.
//   - dropNulls: false retains all cells; downstream R filters non-finite LST.
//
// USAGE:
//   1. In Earth Engine Code Editor, paste this script into a new file.
//   2. Update CONFIG.UCDB_ASSET below to point to a FeatureCollection asset
//      containing GHS-UCDB urban-centre points with the field names listed
//      under CONFIG.FIELDS. See README for instructions on creating this asset
//      from the public GHS-UCDB release.
//   3. Uncomment one or more lines in the RUN PLAN block at the bottom of the
//      script to launch exports. Monitor progress in the Tasks panel.
// ============================================================================

// ----------------------------------------------------------------------------
// CONFIGURATION
// ----------------------------------------------------------------------------
var CONFIG = {
  // Earth Engine FeatureCollection asset containing GHS-UCDB urban-centre
  // points with the attribute fields under FIELDS below. Replace with the
  // path to your own uploaded asset.
  UCDB_ASSET: 'projects/YOUR_GEE_PROJECT/assets/GHS_UCDB_centroids',

  FIELDS: {
    cityName:   'F_GC_UCN_M',
    country:    'F_GC_CNT_G',
    region:     'F_GC_DEV_U',
    population: 'F_GC_POP_T'
  },

  minPopulation:     50000,
  resolution:        500,
  presenceThreshold: 0.05,
  cloudThreshold:    80,    // permissive: per-pixel masking handles cloud removal
  bufferDistance:    50000,
  tileScale:         4,

  exportFolder:      'STURLA_Global',     // Drive folder for exported CSVs

  startDate:         '2020-01-01',
  endDate:           '2023-01-01'
};

// ----------------------------------------------------------------------------
// DATA SOURCES
// ----------------------------------------------------------------------------
var worldcover = ee.Image('ESA/WorldCover/v200/2021').select('Map');
var ghsBuiltC  = ee.Image("JRC/GHSL/P2023A/GHS_BUILT_C/2018").select('built_characteristics');
var ghsSmod    = ee.Image("JRC/GHSL/P2023A/GHS_SMOD/2020").select('smod_code');
var landsat    = ee.ImageCollection("LANDSAT/LC08/C02/T1_L2")
                   .merge(ee.ImageCollection("LANDSAT/LC09/C02/T1_L2"));

// ----------------------------------------------------------------------------
// STURLA CLASSIFICATION
// ----------------------------------------------------------------------------
var computeSTURLA = function() {
  var trees   = worldcover.eq(10).or(worldcover.eq(95));
  var grass   = worldcover.eq(20).or(worldcover.eq(30)).or(worldcover.eq(40));
  var bare    = worldcover.eq(60);
  var water   = worldcover.eq(80).or(worldcover.eq(90));
  var builtWC = worldcover.eq(50);

  var heightCategory = ghsBuiltC.remap(
    [11,12,13,21,22,23,14,24,15,25],
    [ 1, 1, 1, 1, 1, 1, 2, 2, 3, 3], 0);

  var lowrise  = heightCategory.eq(1);
  var midrise  = heightCategory.eq(2);
  var highrise = heightCategory.eq(3);

  var anyBuilding = heightCategory.gte(1);
  var paved = builtWC.and(anyBuilding.not());

  return trees.rename('T')
    .addBands(grass.rename('G'))
    .addBands(bare.rename('B'))
    .addBands(water.rename('W'))
    .addBands(paved.rename('P'))
    .addBands(lowrise.rename('L'))
    .addBands(midrise.rename('M'))
    .addBands(highrise.rename('H'));
};

// ----------------------------------------------------------------------------
// LANDSAT C2L2 PER-PIXEL CLOUD MASKING
// QA_PIXEL bits: 0=Fill, 1=DilatedCloud, 2=Cirrus, 3=Cloud,
//                4=CloudShadow, 5=Snow, 6=Clear, 7=Water
// Bit 7 (Water) intentionally NOT masked because W is a STURLA class.
// ----------------------------------------------------------------------------
var maskL8L9SR = function(image) {
  var qaPixel = image.select('QA_PIXEL');
  var cloudBits = (1 << 1) | (1 << 2) | (1 << 3) | (1 << 4) | (1 << 5);
  var cloudMask = qaPixel.bitwiseAnd(cloudBits).eq(0);
  return image.updateMask(cloudMask);
};

// ----------------------------------------------------------------------------
// LAND SURFACE TEMPERATURE
// ----------------------------------------------------------------------------
var computeLST = function(geometry, lat) {
  var toLST = function(image) {
    return image.select('ST_B10')
      .multiply(0.00341802).add(149.0).subtract(273.15)
      .rename('LST');
  };

  // Hemisphere-specific summer windows
  var startMonth = ee.Algorithms.If(lat.gt(23.5), 6,
    ee.Algorithms.If(lat.lt(-23.5), 12, 1));
  var endMonth = ee.Algorithms.If(lat.gt(23.5), 8,
    ee.Algorithms.If(lat.lt(-23.5), 2, 12));

  return landsat
    .filterBounds(geometry)
    .filterDate(CONFIG.startDate, CONFIG.endDate)
    .filter(ee.Filter.lt('CLOUD_COVER', CONFIG.cloudThreshold))
    .filter(ee.Filter.calendarRange(startMonth, endMonth, 'month'))
    .map(maskL8L9SR)
    .map(toLST)
    .median();
};

// ----------------------------------------------------------------------------
// PROCESS ONE CITY
// ----------------------------------------------------------------------------
var processCity = function(cityFeature, resolution, threshold) {
  threshold  = threshold  || CONFIG.presenceThreshold;
  resolution = resolution || CONFIG.resolution;

  var cityName   = cityFeature.get(CONFIG.FIELDS.cityName);
  var country    = cityFeature.get(CONFIG.FIELDS.country);
  var region     = cityFeature.get('region');
  var climate    = cityFeature.get('climate');
  var population = cityFeature.get(CONFIG.FIELDS.population);
  var cityLat    = ee.Number(cityFeature.get('lat_wgs84'));
  var cityLon    = ee.Number(cityFeature.get('lon_wgs84'));

  var point      = ee.Geometry.Point([cityLon, cityLat]);
  var searchArea = point.buffer(CONFIG.bufferDistance);

  // Urban boundary
  var urbanMask = ghsSmod.eq(30).clip(searchArea);
  var urbanVector = urbanMask.selfMask().reduceToVectors({
    geometry: searchArea, scale: 1000, geometryType: 'polygon',
    maxPixels: 1e8, bestEffort: true
  });
  var urbanPolygons = urbanVector.filterBounds(point);
  var urbanBoundary = ee.Geometry(ee.Algorithms.If(
    urbanPolygons.size().gt(0),
    urbanPolygons.geometry().dissolve(100),
    point.buffer(10000)
  ));
  // Hard cap at the 50 km search radius to prevent pathological SMOD polygons
  // (coastal merges, date-line wraparounds) from blowing up reprojection.
  urbanBoundary = urbanBoundary.intersection(searchArea, 100);

  // Components at target resolution (fractions 0-1)
  var sturla = computeSTURLA();
  var targetProj = ee.Projection('EPSG:4326').atScale(resolution);
  var componentsWithProj = sturla.setDefaultProjection({crs: 'EPSG:4326', scale: 10});
  var maxPixels10 = Math.pow(Math.ceil(resolution / 10), 2);
  var componentsFraction = componentsWithProj
    .reduceResolution({reducer: ee.Reducer.mean(), maxPixels: maxPixels10})
    .reproject({crs: targetProj});

  // Presence-thresholded sturla code
  var T = componentsFraction.select('T').gte(threshold);
  var G = componentsFraction.select('G').gte(threshold);
  var B = componentsFraction.select('B').gte(threshold);
  var W = componentsFraction.select('W').gte(threshold);
  var P = componentsFraction.select('P').gte(threshold);
  var L = componentsFraction.select('L').gte(threshold);
  var M = componentsFraction.select('M').gte(threshold);
  var H = componentsFraction.select('H').gte(threshold);

  var sturlaCode = T.multiply(1)
    .add(G.multiply(2)).add(B.multiply(4)).add(W.multiply(8))
    .add(P.multiply(16)).add(L.multiply(32)).add(M.multiply(64)).add(H.multiply(128))
    .rename('sturla_code');

  // Masked LST aggregated to target resolution
  var lst = computeLST(urbanBoundary, cityLat);
  var maxPixels30 = Math.pow(Math.ceil(resolution / 30), 2);
  var lstResampled = lst.setDefaultProjection({crs: 'EPSG:4326', scale: 30})
    .reduceResolution({reducer: ee.Reducer.mean(), maxPixels: maxPixels30})
    .reproject({crs: targetProj});

  // Build a single multi-band image: components + code + LST + cell coords
  var combined = componentsFraction
    .addBands(sturlaCode)
    .addBands(lstResampled)
    .addBands(ee.Image.pixelLonLat().reproject(targetProj))
    .toFloat();

  // Sample directly. Properties take their names from band names.
  // No explicit projection arg: bands are already at targetProj from .reproject(),
  // and passing projection here triggers a region-wide reprojection that fails
  // for cities with very large urban polygons.
  var sampled = combined.sample({
    region: urbanBoundary,
    scale: resolution,
    geometries: false,
    dropNulls: false,      // keep cells where LST got fully masked (filter in R)
    tileScale: 16
  });

  // Attach city metadata + deterministic cell_id from cell coordinates
  sampled = sampled.map(function(f) {
    var lonStr = ee.Number(f.get('longitude')).format('%.6f');
    var latStr = ee.Number(f.get('latitude')).format('%.6f');
    var cellId = ee.String(cityName).cat('_').cat(lonStr).cat('_').cat(latStr);
    return f.set({
      'cell_id':       cellId,
      'city_name':     cityName,
      'country':       country,
      'region':        region,
      'climate':       climate,
      'population':    population,
      'city_lat':      cityLat,
      'city_lon':      cityLon,
      'resolution_m':  resolution,
      'threshold':     threshold
    });
  });

  return sampled;
};

// ----------------------------------------------------------------------------
// CITY LOADING
// ----------------------------------------------------------------------------
var loadCities = function() {
  var cities = ee.FeatureCollection(CONFIG.UCDB_ASSET);
  cities = cities.filter(ee.Filter.gte(CONFIG.FIELDS.population, CONFIG.minPopulation));

  cities = cities.map(function(f) {
    var coords = f.geometry().coordinates();
    var lon = ee.Number(coords.get(0));
    var lat = ee.Number(coords.get(1));
    var absLat = lat.abs();
    var climate = ee.Algorithms.If(absLat.lte(23.5), 'Tropical',
      ee.Algorithms.If(absLat.lte(35), 'Subtropical',
      ee.Algorithms.If(absLat.lte(50), 'Temperate', 'Continental')));
    return f.set({
      'lat_wgs84': lat,
      'lon_wgs84': lon,
      'climate':   climate,
      'region':    f.get(CONFIG.FIELDS.region)
    });
  });
  return cities;
};

var cities = loadCities();
print('Total cities loaded:', cities.size());

// ----------------------------------------------------------------------------
// REGIONS
// ----------------------------------------------------------------------------
var REGIONS = [
  'Europe', 'Northern America', 'Latin America and the Caribbean',
  'Eastern and South-Eastern Asia', 'Central and Southern Asia',
  'Northern Africa and Western Asia', 'Sub-Saharan Africa',
  'Australia and New Zealand', 'Oceania'
];

// ----------------------------------------------------------------------------
// REGIONAL EXPORT (full STURLA + LST + cell_id)
// ----------------------------------------------------------------------------
var exportRegion = function(regionName) {
  var regionCities = cities.filter(
    ee.Filter.stringContains(CONFIG.FIELDS.region, regionName)
  );

  var results = regionCities.map(function(city) {
    return processCity(ee.Feature(city), CONFIG.resolution, CONFIG.presenceThreshold);
  }).flatten();

  var cleanRegion = regionName
    .replace(/ and /g, '_').replace(/ /g, '_').replace(/[^a-zA-Z0-9_]/g, '');

  Export.table.toDrive({
    collection: results,
    description: 'STURLA_' + cleanRegion + '_' + CONFIG.resolution + 'm',
    folder: CONFIG.exportFolder,
    fileFormat: 'CSV',
    selectors: [
      'cell_id', 'city_name', 'country', 'region', 'climate', 'population',
      'city_lat', 'city_lon', 'latitude', 'longitude',
      'resolution_m', 'threshold',
      'T', 'G', 'B', 'W', 'P', 'L', 'M', 'H',
      'sturla_code', 'LST'
    ]
  });
};

// ----------------------------------------------------------------------------
// SPLIT-REGION EXPORT - use when a single regional export exceeds GEE size limits
// Splits cities in a region alphabetically into nParts equal chunks and exports
// the partIndex-th chunk (1-indexed).
// Example: exportRegionPart('Europe', 1, 4) exports the first quarter of Europe.
// ----------------------------------------------------------------------------
var exportRegionPart = function(regionName, partIndex, nParts) {
  var allRegionCities = cities.filter(
    ee.Filter.stringContains(CONFIG.FIELDS.region, regionName)
  ).sort(CONFIG.FIELDS.cityName);

  // Use server-side numbers but compute chunk via getInfo for slicing
  var size = allRegionCities.size();
  var chunkSize = size.divide(nParts).ceil();
  var start = chunkSize.multiply(partIndex - 1);

  var chunkCities = ee.FeatureCollection(allRegionCities.toList(chunkSize, start));

  var results = chunkCities.map(function(city) {
    return processCity(ee.Feature(city), CONFIG.resolution, CONFIG.presenceThreshold);
  }).flatten();

  var cleanRegion = regionName
    .replace(/ and /g, '_').replace(/ /g, '_').replace(/[^a-zA-Z0-9_]/g, '');

  Export.table.toDrive({
    collection: results,
    description: 'STURLA_' + cleanRegion + '_part' + partIndex + 'of' + nParts + '_' + CONFIG.resolution + 'm',
    folder: CONFIG.exportFolder,
    fileFormat: 'CSV',
    selectors: [
      'cell_id', 'city_name', 'country', 'region', 'climate', 'population',
      'city_lat', 'city_lon', 'latitude', 'longitude',
      'resolution_m', 'threshold',
      'T', 'G', 'B', 'W', 'P', 'L', 'M', 'H',
      'sturla_code', 'LST'
    ]
  });
};

// ----------------------------------------------------------------------------
// SINGLE-COUNTRY EXPORT - use for very large countries (China, India, USA, Russia)
// ----------------------------------------------------------------------------
var exportCountry = function(countryName) {
  var countryCities = cities.filter(
    ee.Filter.stringContains(CONFIG.FIELDS.country, countryName)
  );

  var results = countryCities.map(function(city) {
    return processCity(ee.Feature(city), CONFIG.resolution, CONFIG.presenceThreshold);
  }).flatten();

  var cleanCountry = countryName.replace(/ /g, '_').replace(/[^a-zA-Z0-9_]/g, '');

  Export.table.toDrive({
    collection: results,
    description: 'STURLA_' + cleanCountry + '_' + CONFIG.resolution + 'm',
    folder: CONFIG.exportFolder,
    fileFormat: 'CSV',
    selectors: [
      'cell_id', 'city_name', 'country', 'region', 'climate', 'population',
      'city_lat', 'city_lon', 'latitude', 'longitude',
      'resolution_m', 'threshold',
      'T', 'G', 'B', 'W', 'P', 'L', 'M', 'H',
      'sturla_code', 'LST'
    ]
  });
};

// ----------------------------------------------------------------------------
// SINGLE-COUNTRY ALPHABETICAL SPLIT - for huge countries (China, India)
// ----------------------------------------------------------------------------
var exportCountryPart = function(countryName, partIndex, nParts) {
  var allCountryCities = cities.filter(
    ee.Filter.stringContains(CONFIG.FIELDS.country, countryName)
  ).sort(CONFIG.FIELDS.cityName);

  var size = allCountryCities.size();
  var chunkSize = size.divide(nParts).ceil();
  var start = chunkSize.multiply(partIndex - 1);

  var chunkCities = ee.FeatureCollection(allCountryCities.toList(chunkSize, start));

  var results = chunkCities.map(function(city) {
    return processCity(ee.Feature(city), CONFIG.resolution, CONFIG.presenceThreshold);
  }).flatten();

  var cleanCountry = countryName.replace(/ /g, '_').replace(/[^a-zA-Z0-9_]/g, '');

  Export.table.toDrive({
    collection: results,
    description: 'STURLA_' + cleanCountry + '_part' + partIndex + 'of' + nParts + '_' + CONFIG.resolution + 'm',
    folder: CONFIG.exportFolder,
    fileFormat: 'CSV',
    selectors: [
      'cell_id', 'city_name', 'country', 'region', 'climate', 'population',
      'city_lat', 'city_lon', 'latitude', 'longitude',
      'resolution_m', 'threshold',
      'T', 'G', 'B', 'W', 'P', 'L', 'M', 'H',
      'sturla_code', 'LST'
    ]
  });
};

// ----------------------------------------------------------------------------
// SINGLE-COUNTRY ALPHABETICAL SPLIT EXCLUDING NAMED CITIES
// Use for USA (exclude New York) and Japan (exclude Tokyo, Osaka, Nagoya).
// excludeCities is an array of city-name substrings to filter out before chunking.
// ----------------------------------------------------------------------------
var exportCountryPartExcl = function(countryName, partIndex, nParts, excludeCities) {
  var allCountryCities = cities.filter(
    ee.Filter.stringContains(CONFIG.FIELDS.country, countryName)
  );

  // Drop megacities by name
  excludeCities.forEach(function(excl) {
    allCountryCities = allCountryCities.filter(
      ee.Filter.stringContains(CONFIG.FIELDS.cityName, excl).not()
    );
  });

  allCountryCities = allCountryCities.sort(CONFIG.FIELDS.cityName);

  var size = allCountryCities.size();
  var chunkSize = size.divide(nParts).ceil();
  var start = chunkSize.multiply(partIndex - 1);

  var chunkCities = ee.FeatureCollection(allCountryCities.toList(chunkSize, start));

  var results = chunkCities.map(function(city) {
    return processCity(ee.Feature(city), CONFIG.resolution, CONFIG.presenceThreshold);
  }).flatten();

  var cleanCountry = countryName.replace(/ /g, '_').replace(/[^a-zA-Z0-9_]/g, '');

  Export.table.toDrive({
    collection: results,
    description: 'STURLA_' + cleanCountry + '_excl_mega_part' + partIndex + 'of' + nParts + '_' + CONFIG.resolution + 'm',
    folder: CONFIG.exportFolder,
    fileFormat: 'CSV',
    selectors: [
      'cell_id', 'city_name', 'country', 'region', 'climate', 'population',
      'city_lat', 'city_lon', 'latitude', 'longitude',
      'resolution_m', 'threshold',
      'T', 'G', 'B', 'W', 'P', 'L', 'M', 'H',
      'sturla_code', 'LST'
    ]
  });
};

// ----------------------------------------------------------------------------
// SINGLE-CITY EXPORT - for very large megacities that exceed per-task limits
// ----------------------------------------------------------------------------
var exportCity = function(cityName) {
  var matched = cities.filter(
    ee.Filter.stringContains(CONFIG.FIELDS.cityName, cityName)
  );

  var results = matched.map(function(city) {
    return processCity(ee.Feature(city), CONFIG.resolution, CONFIG.presenceThreshold);
  }).flatten();

  var cleanCity = cityName.replace(/ /g, '_').replace(/[^a-zA-Z0-9_]/g, '');

  Export.table.toDrive({
    collection: results,
    description: 'STURLA_MegaCity_' + cleanCity + '_' + CONFIG.resolution + 'm',
    folder: CONFIG.exportFolder,
    fileFormat: 'CSV',
    selectors: [
      'cell_id', 'city_name', 'country', 'region', 'climate', 'population',
      'city_lat', 'city_lon', 'latitude', 'longitude',
      'resolution_m', 'threshold',
      'T', 'G', 'B', 'W', 'P', 'L', 'M', 'H',
      'sturla_code', 'LST'
    ]
  });
};

// ----------------------------------------------------------------------------
// SENSITIVITY EXPORTS (same pattern, with cell_id)
// ----------------------------------------------------------------------------
var exportSensitivitySample = function(nCitiesPerRegion, resolutions, thresholds) {
  resolutions = resolutions || [100, 250, 500, 1000, 2000];
  thresholds  = thresholds  || [0.01, 0.05, 0.10, 0.15, 0.20];

  var allResults = [];
  REGIONS.forEach(function(regionName) {
    var regionCities = cities.filter(
      ee.Filter.stringContains(CONFIG.FIELDS.region, regionName)
    );
    var sampledCities = regionCities.randomColumn('random', 42)
      .sort('random').limit(nCitiesPerRegion);

    resolutions.forEach(function(res) {
      thresholds.forEach(function(thresh) {
        allResults.push(
          sampledCities.map(function(city) {
            return processCity(ee.Feature(city), res, thresh);
          }).flatten()
        );
      });
    });
  });

  var combined = ee.FeatureCollection(allResults).flatten();

  Export.table.toDrive({
    collection: combined,
    description: 'STURLA_Sensitivity_n' + nCitiesPerRegion + 'perRegion',
    folder: CONFIG.exportFolder,
    fileFormat: 'CSV',
    selectors: [
      'cell_id', 'city_name', 'country', 'region', 'climate', 'population',
      'city_lat', 'city_lon', 'latitude', 'longitude',
      'resolution_m', 'threshold',
      'T', 'G', 'B', 'W', 'P', 'L', 'M', 'H',
      'sturla_code', 'LST'
    ]
  });
};

// ----------------------------------------------------------------------------
// SANITY CHECK - run interactively before kicking off exports
// ----------------------------------------------------------------------------
// var testCity = cities.filter(
//   ee.Filter.stringContains(CONFIG.FIELDS.cityName, 'Adelaide')
// ).first();
// var sample = processCity(ee.Feature(testCity), 500, 0.05);
// print('Sample size:', sample.size());
// print('First feature:', sample.first());
// // First feature should show: cell_id, city_name, latitude, longitude,
// // T..H fractions, sturla_code, LST (around 20-35 C for Adelaide)

// ----------------------------------------------------------------------------
// RUN PLAN
// Earth Engine has per-task export-size limits, so larger regions must be
// split. The lines below split the global urban set into ~140 export tasks.
// Each line is one task. Uncomment one or more, click Run, then start each
// task in the Tasks panel. Concurrent task limits apply; expect 1-3 days
// total wall time on a non-commercial Earth Engine account.
// ----------------------------------------------------------------------------

// === SMALL REGIONS - single export each ===
// exportRegion('Australia and New Zealand');
// exportRegion('Oceania');

// === EUROPE - 8 alphabetical parts ===
// exportRegionPart('Europe', 1, 8);
// exportRegionPart('Europe', 2, 8);
// exportRegionPart('Europe', 3, 8);
// exportRegionPart('Europe', 4, 8);
// exportRegionPart('Europe', 5, 8);
// exportRegionPart('Europe', 6, 8);
// exportRegionPart('Europe', 7, 8);
// exportRegionPart('Europe', 8, 8);

// === LATIN AMERICA AND THE CARIBBEAN - 4 parts ===
// exportRegionPart('Latin America and the Caribbean', 1, 4);
// exportRegionPart('Latin America and the Caribbean', 2, 4);
// exportRegionPart('Latin America and the Caribbean', 3, 4);
// exportRegionPart('Latin America and the Caribbean', 4, 4);

// === NORTHERN AFRICA AND WESTERN ASIA - 4 parts ===
// exportRegionPart('Northern Africa and Western Asia', 1, 4);
// exportRegionPart('Northern Africa and Western Asia', 2, 4);
// exportRegionPart('Northern Africa and Western Asia', 3, 4);
// exportRegionPart('Northern Africa and Western Asia', 4, 4);

// === SUB-SAHARAN AFRICA - 6 parts ===
// exportRegionPart('Sub-Saharan Africa', 1, 6);
// exportRegionPart('Sub-Saharan Africa', 2, 6);
// exportRegionPart('Sub-Saharan Africa', 3, 6);
// exportRegionPart('Sub-Saharan Africa', 4, 6);
// exportRegionPart('Sub-Saharan Africa', 5, 6);
// exportRegionPart('Sub-Saharan Africa', 6, 6);

// === CENTRAL AND SOUTHERN ASIA - India 40 + others as countries ===
// India alone has approximately 1,877 cities; split it into 40 alphabetical chunks.
// exportCountryPart('India', 1, 40);
// exportCountryPart('India', 2, 40);
// exportCountryPart('India', 3, 40);
// exportCountryPart('India', 4, 40);
// exportCountryPart('India', 5, 40);
// exportCountryPart('India', 6, 40);
// exportCountryPart('India', 7, 40);
// exportCountryPart('India', 8, 40);
// exportCountryPart('India', 9, 40);
// exportCountryPart('India', 10, 40);
// exportCountryPart('India', 11, 40);
// exportCountryPart('India', 12, 40);
// exportCountryPart('India', 13, 40);
// exportCountryPart('India', 14, 40);
// exportCountryPart('India', 15, 40);
// exportCountryPart('India', 16, 40);
// exportCountryPart('India', 17, 40);
// exportCountryPart('India', 18, 40);
// exportCountryPart('India', 19, 40);
// exportCountryPart('India', 20, 40);
// exportCountryPart('India', 21, 40);
// exportCountryPart('India', 22, 40);
// exportCountryPart('India', 23, 40);
// exportCountryPart('India', 24, 40);
// exportCountryPart('India', 25, 40);
// exportCountryPart('India', 26, 40);
// exportCountryPart('India', 27, 40);
// exportCountryPart('India', 28, 40);
// exportCountryPart('India', 29, 40);
// exportCountryPart('India', 30, 40);
// exportCountryPart('India', 31, 40);
// exportCountryPart('India', 32, 40);
// exportCountryPart('India', 33, 40);
// exportCountryPart('India', 34, 40);
// exportCountryPart('India', 35, 40);
// exportCountryPart('India', 36, 40);
// exportCountryPart('India', 37, 40);
// exportCountryPart('India', 38, 40);
// exportCountryPart('India', 39, 40);
// exportCountryPart('India', 40, 40);
//
// Then the rest of Central/Southern Asia (956 cities) in 2 parts:
// exportRegionPart('Central and Southern Asia', 1, 2);  // will include India - OK, but double-counts
// To avoid double-counting India, instead export the smaller countries individually:
// exportCountry('Pakistan');
// exportCountry('Bangladesh');
// exportCountry('Iran');
// exportCountry('Afghanistan');
// exportCountry('Sri Lanka');
// exportCountry('Nepal');
// exportCountry('Uzbekistan');
// exportCountry('Kazakhstan');
// exportCountry('Kyrgyzstan');
// exportCountry('Tajikistan');
// exportCountry('Turkmenistan');
// exportCountry('Bhutan');
// exportCountry('Maldives');

// === NORTHERN AMERICA ===
// exportCountry('Canada');
// USA in 7 parts EXCLUDING New York (which is exported separately):
// exportCountryPartExcl('United States', 1, 7, ['New York']);
// exportCountryPartExcl('United States', 2, 7, ['New York']);
// exportCountryPartExcl('United States', 3, 7, ['New York']);
// exportCountryPartExcl('United States', 4, 7, ['New York']);
// exportCountryPartExcl('United States', 5, 7, ['New York']);
// exportCountryPartExcl('United States', 6, 7, ['New York']);
// exportCountryPartExcl('United States', 7, 7, ['New York']);
// exportCity('New York');                               // megacity carve-out

// === EASTERN AND SOUTH-EASTERN ASIA ===
// China - 40 parts:
// exportCountryPart('China', 1, 40);
// exportCountryPart('China', 2, 40);
// exportCountryPart('China', 3, 40);
// exportCountryPart('China', 4, 40);
// exportCountryPart('China', 5, 40);
// exportCountryPart('China', 6, 40);
// exportCountryPart('China', 7, 40);
// exportCountryPart('China', 8, 40);
// exportCountryPart('China', 9, 40);
// exportCountryPart('China', 10, 40);
// exportCountryPart('China', 11, 40);
// exportCountryPart('China', 12, 40);
// exportCountryPart('China', 13, 40);
// exportCountryPart('China', 14, 40);
// exportCountryPart('China', 15, 40);
// exportCountryPart('China', 16, 40);
// exportCountryPart('China', 17, 40);
// exportCountryPart('China', 18, 40);
// exportCountryPart('China', 19, 40);
// exportCountryPart('China', 20, 40);
// exportCountryPart('China', 21, 40);
// exportCountryPart('China', 22, 40);
// exportCountryPart('China', 23, 40);
// exportCountryPart('China', 24, 40);
// exportCountryPart('China', 25, 40);
// exportCountryPart('China', 26, 40);
// exportCountryPart('China', 27, 40);
// exportCountryPart('China', 28, 40);
// exportCountryPart('China', 29, 40);
// exportCountryPart('China', 30, 40);
// exportCountryPart('China', 31, 40);
// exportCountryPart('China', 32, 40);
// exportCountryPart('China', 33, 40);
// exportCountryPart('China', 34, 40);
// exportCountryPart('China', 35, 40);
// exportCountryPart('China', 36, 40);
// exportCountryPart('China', 37, 40);
// exportCountryPart('China', 38, 40);
// exportCountryPart('China', 39, 40);
// exportCountryPart('China', 40, 40);
//
// Japan - 6 parts excluding Tokyo, Osaka, Nagoya megacities:
// exportCountryPartExcl('Japan', 1, 6, ['Tokyo', 'Osaka', 'Nagoya']);
// exportCountryPartExcl('Japan', 2, 6, ['Tokyo', 'Osaka', 'Nagoya']);
// exportCountryPartExcl('Japan', 3, 6, ['Tokyo', 'Osaka', 'Nagoya']);
// exportCountryPartExcl('Japan', 4, 6, ['Tokyo', 'Osaka', 'Nagoya']);
// exportCountryPartExcl('Japan', 5, 6, ['Tokyo', 'Osaka', 'Nagoya']);
// exportCountryPartExcl('Japan', 6, 6, ['Tokyo', 'Osaka', 'Nagoya']);
//
// Japanese megacity carve-outs:
// exportCity('Tokyo');
// exportCity('Osaka');
// exportCity('Nagoya');
//
// Other countries (one export each):
// exportCountry('Korea');
// exportCountry('Taiwan');
// exportCountry('Indonesia');
// exportCountry('Philippines');
// exportCountry('Thailand');
// exportCountry('Vietnam');
// exportCountry('Malaysia');
// exportCountry('Myanmar');
// exportCountry('Cambodia');
// exportCountry('Singapore');

// === SENSITIVITY (run after main exports) ===
// exportSensitivitySample(5, [100, 250, 500, 1000, 2000], [0.01, 0.05, 0.10, 0.15, 0.20]);