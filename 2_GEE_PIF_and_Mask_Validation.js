// =========================================================================
// STEP 2: SCENE COUNTS, 2015 TOA->SR PIF NORMALIZATION & MASK VALIDATION
// =========================================================================
var studyArea = ee.Geometry.BBox(104.060, 1.320, 104.220, 1.500);
var dem = ee.Image('USGS/SRTMGL1_003').clip(studyArea).rename('Elevation');

function maskS2(img) {
  var qa = img.select('QA60');
  var m = qa.bitwiseAnd(1 << 10).eq(0).and(qa.bitwiseAnd(1 << 11).eq(0));
  return img.updateMask(m).divide(10000);
}

// =========================================================================
// 1. EXACT ACQUISITION WINDOWS & SCENE COUNTS (Processing Cutoff: May 31, 2026)
// =========================================================================
var s2_2015_col = ee.ImageCollection('COPERNICUS/S2_HARMONIZED')
  .filterBounds(studyArea).filterDate('2015-06-23', '2015-12-31')
  .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 30));

var s2_2020_col = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
  .filterBounds(studyArea).filterDate('2020-01-01', '2020-12-31')
  .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 30));

var s2_2026_col = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
  .filterBounds(studyArea).filterDate('2026-01-01', '2026-05-31')
  .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 30));

var s1_2015_col = ee.ImageCollection('COPERNICUS/S1_GRD')
  .filterBounds(studyArea).filterDate('2015-01-01', '2015-12-31')
  .filter(ee.Filter.eq('instrumentMode', 'IW'))
  .filter(ee.Filter.eq('orbitProperties_pass', 'DESCENDING'));

var s1_2020_col = ee.ImageCollection('COPERNICUS/S1_GRD')
  .filterBounds(studyArea).filterDate('2020-01-01', '2020-12-31')
  .filter(ee.Filter.eq('instrumentMode', 'IW'))
  .filter(ee.Filter.eq('orbitProperties_pass', 'DESCENDING'));

var s1_2026_col = ee.ImageCollection('COPERNICUS/S1_GRD')
  .filterBounds(studyArea).filterDate('2026-01-01', '2026-05-31')
  .filter(ee.Filter.eq('instrumentMode', 'IW'))
  .filter(ee.Filter.eq('orbitProperties_pass', 'DESCENDING'));

print('=== 1. EXACT SCENE COUNTS (CUTOFF: MAY 31, 2026) ===');
print('S2 2015 (2015-06-23 to 2015-12-31, L1C TOA <30% cloud):', s2_2015_col.size());
print('S2 2020 (2020-01-01 to 2020-12-31, L2A SR <30% cloud):', s2_2020_col.size());
print('S2 2026 (2026-01-01 to 2026-05-31, L2A SR <30% cloud):', s2_2026_col.size());
print('S1 2015 (2015-01-01 to 2015-12-31, GRD IW Desc):', s1_2015_col.size());
print('S1 2020 (2020-01-01 to 2020-12-31, GRD IW Desc):', s1_2020_col.size());
print('S1 2026 (2026-01-01 to 2026-05-31, GRD IW Desc):', s1_2026_col.size());

// =========================================================================
// 2. REPRODUCIBLE 2015 TOA -> 2020 SR PIF LINEAR NORMALIZATION & VALIDATION
// =========================================================================
var bands = ['B2', 'B3', 'B4', 'B5', 'B6', 'B7', 'B8', 'B8A', 'B11', 'B12'];
var s2_15_raw = s2_2015_col.map(maskS2).median().select(bands).clip(studyArea);
var s2_20_ref = s2_2020_col.map(maskS2).median().select(bands).clip(studyArea);

// Identify radiometrically invariant targets (stable core mangrove + permanent water/bare)
var ndvi15 = s2_15_raw.normalizedDifference(['B8', 'B4']);
var ndvi20 = s2_20_ref.normalizedDifference(['B8', 'B4']);
var invariantMask = ndvi15.subtract(ndvi20).abs().lt(0.05)
  .and(s2_15_raw.select('B4').subtract(s2_20_ref.select('B4')).abs().lt(0.03))
  .rename('invariant');

// Sample 300 invariant points (70% calibration / 30% independent holdout validation)
var pifPoints = invariantMask.selfMask().stratifiedSample({
  numPoints: 300,
  classBand: 'invariant',
  region: studyArea,
  scale: 10,
  seed: 42,
  geometries: true
}).randomColumn('rand', 42);

var calPIF = pifPoints.filter(ee.Filter.lt('rand', 0.70));
var valPIF = pifPoints.filter(ee.Filter.gte('rand', 0.70));

var calSample = s2_15_raw.rename(bands.map(function(b) { return b + '_15'; }))
  .addBands(s2_20_ref.rename(bands.map(function(b) { return b + '_20'; })))
  .reduceRegions({ collection: calPIF, reducer: ee.Reducer.first(), scale: 10 });

var normBands = bands.map(function(b) {
  var fit = calSample.reduceColumns({
    reducer: ee.Reducer.linearFit(),
    selectors: [b + '_15', b + '_20']
  });
  var slope = ee.Number(fit.get('scale'));
  var intercept = ee.Number(fit.get('offset'));
  return s2_15_raw.select(b).multiply(slope).add(intercept).rename(b);
});

var s2_15_norm = ee.Image.cat(normBands);

// Evaluate Before vs. After Reflectance RMSE across Independent Validation PIFs
var valBefore = s2_15_raw.subtract(s2_20_ref).pow(2)
  .reduceRegion({ reducer: ee.Reducer.mean(), geometry: valPIF.geometry(), scale: 10, maxPixels: 1e8 });
var valAfter = s2_15_norm.subtract(s2_20_ref).pow(2)
  .reduceRegion({ reducer: ee.Reducer.mean(), geometry: valPIF.geometry(), scale: 10, maxPixels: 1e8 });

var rmseBefore = ee.Number(ee.Dictionary(valBefore).values().reduce(ee.Reducer.mean())).sqrt();
var rmseAfter  = ee.Number(ee.Dictionary(valAfter).values().reduce(ee.Reducer.mean())).sqrt();
var pctReduction = rmseBefore.subtract(rmseAfter).divide(rmseBefore).multiply(100);

print('=== 2. PIF LINEAR NORMALIZATION VALIDATION ===');
print('Calibration PIF count:', calPIF.size());
print('Independent Validation PIF count:', valPIF.size());
print('Mean Reflectance RMSE BEFORE PIF:', rmseBefore);
print('Mean Reflectance RMSE AFTER PIF:', rmseAfter);
print('PIF RMSE Reduction (%):', pctReduction);

// PIF CMRI Correlation over 500 sampled landscape points (2015 normalized vs 2020 SR)
var cmri15_norm = s2_15_norm.normalizedDifference(['B8','B4']).subtract(s2_15_norm.normalizedDifference(['B3','B11'])).rename('CMRI15');
var cmri20 = s2_20_ref.normalizedDifference(['B8','B4']).subtract(s2_20_ref.normalizedDifference(['B3','B11'])).rename('CMRI20');
var pifPts = cmri15_norm.addBands(cmri20).sample({region: studyArea, scale: 30, numPixels: 500, seed: 42});
print('PIF CMRI Correlation (2015 norm vs 2020 SR):', pifPts.reduceColumns(ee.Reducer.pearsonsCorrelation(), ['CMRI15', 'CMRI20']));

// =========================================================================
// 3. ECOLOGICAL MASK VALIDATION (CMRI > 0.12 & Elevation < 15 m)
// =========================================================================
var ecoMask20 = cmri20.gt(0.12).and(dem.lt(15)).unmask(0).rename('pred');
var refMangrove = ee.ImageCollection('LANDSAT/MANGROVE_FORESTS').mosaic().select('1').gt(0).unmask(0).rename('ref');
var valPts = ecoMask20.addBands(refMangrove).stratifiedSample({
  numPoints: 250, classBand: 'ref', region: studyArea, scale: 30, seed: 42
});
print('=== 3. ECOLOGICAL MASK CONFUSION MATRIX ===');
print('Ecological Mask Confusion Matrix (Ref vs Pred):', valPts.errorMatrix('ref', 'pred'));
