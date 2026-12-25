import json
import ee
import numpy as np
import pandas as pd

ee.Initialize(project='indo-gangetic-2026')

THERMAL_SITES = {
    'diablo': {
        'outfall': [-120.865, 35.206, -120.855, 35.214],
        'ambient': [-120.915, 35.220, -120.895, 35.235],
        'erode_m': 90,
        'start': '2021-01-01',
        'end': '2026-11-30',
        'min_px': 15,
    },
    'barakah': {
        'outfall': [52.248, 23.965, 52.268, 23.982],
        'ambient': [52.215, 24.005, 52.238, 24.022],
        'erode_m': 90,
        'start': '2020-01-01',
        'end': '2026-11-30',
        'min_px': 15,
    },
    'bushehr': {
        'outfall': [50.870, 28.820, 50.884, 28.832],
        'ambient': [50.820, 28.795, 50.848, 28.818],
        'erode_m': 90,
        'start': '2021-01-01',
        'end': '2026-11-30',
        'min_px': 15,
    },
    'yongbyon': {
        'outfall': [125.748, 39.788, 125.759, 39.798],
        'ambient': [125.762, 39.808, 125.774, 39.818],
        'erode_m': 0,
        'start': '2021-01-01',
        'end': '2026-11-30',
        'min_px': 5,
    },
    'chernobyl': {
        'outfall': [30.105, 51.355, 30.165, 51.395],
        'ambient': [30.180, 51.380, 30.220, 51.410],
        'erode_m': 30,
        'start': '2021-01-01',
        'end': '2026-11-30',
        'min_px': 15,
    },
    'fukushima': {
        'outfall': [141.033, 37.416, 141.048, 37.428],
        'ambient': [141.065, 37.445, 141.090, 37.465],
        'erode_m': 90,
        'start': '2021-01-01',
        'end': '2026-11-30',
        'min_px': 15,
    },
}

SAR_SITES = {
    'natanz': {
        'lon': 51.7275,
        'lat': 33.7248,
        'buffer_m': 2200,
        'baseline_start': '2021-07-01',
        'baseline_end': '2022-06-30',
    },
    'fordow': {
        'lon': 50.9980,
        'lat': 34.8842,
        'buffer_m': 1800,
        'baseline_start': '2021-07-01',
        'baseline_end': '2022-06-30',
    },
}

SAR_PERIODS = [
    ('2022-07-01', '2022-09-30'),
    ('2022-10-01', '2022-12-31'),
    ('2023-01-01', '2023-03-31'),
    ('2023-04-01', '2023-06-30'),
    ('2023-07-01', '2023-09-30'),
    ('2023-10-01', '2023-12-31'),
    ('2024-01-01', '2024-03-31'),
    ('2024-04-01', '2024-06-30'),
    ('2024-07-01', '2024-09-30'),
    ('2024-10-01', '2024-12-31'),
    ('2025-01-01', '2025-03-31'),
    ('2025-04-01', '2025-06-30'),
    ('2025-07-01', '2025-09-30'),
    ('2025-10-01', '2025-12-31'),
    ('2026-01-01', '2026-03-31'),
    ('2026-04-01', '2026-06-30'),
    ('2026-07-01', '2026-09-30'),
    ('2026-10-01', '2026-11-30'),
]

# Known Diablo Canyon single-unit refueling windows (50% station thermal output)
DIABLO_OUTAGE_WINDOWS = [
    ('2022-04-01', '2022-05-10', 50),
    ('2023-02-05', '2023-03-15', 50),
    ('2024-04-05', '2024-05-05', 50),
    ('2024-10-12', '2024-11-12', 50),
    ('2025-02-15', '2025-03-20', 50),
]

ERA5_HOURLY = ee.ImageCollection('ECMWF/ERA5/HOURLY')


def lookup_diablo_nrc(date_str):
    for start, end, pwr in DIABLO_OUTAGE_WINDOWS:
        if start <= date_str <= end:
            return pwr
    return 100


def clean_num(val, decimals=2, default=None):
    if val is None or pd.isna(val):
        return default
    f = float(val)
    if np.isnan(f) or np.isinf(f):
        return default
    return round(f, decimals)


def detect_changepoints(df):
    if len(df) < 5:
        return [None] * len(df)
    alerts = []
    vals = df['delta_t_c'].values
    for i in range(len(vals)):
        if i < 2:
            alerts.append(None)
            continue
        prev_med = float(np.median(vals[max(0, i - 4):i]))
        diff = vals[i] - prev_med
        if diff <= -2.2 and vals[i] < 1.8:
            alerts.append(f'Outage / drop detected ({prev_med:.1f} -> {vals[i]:.1f} °C)')
        elif diff >= 2.2 and prev_med < 2.0:
            alerts.append(f'Power ramp-up detected ({prev_med:.1f} -> {vals[i]:.1f} °C)')
        else:
            alerts.append(None)
    return alerts


def process_thermal_site(site_key, cfg):
    print(f'Fetching Landsat 8/9 + ERA5 wind for {site_key}...')
    outfall_roi = ee.Geometry.Rectangle(cfg['outfall'])
    ambient_roi = ee.Geometry.Rectangle(cfg['ambient'])
    centroid = outfall_roi.centroid()
    erode_m = cfg['erode_m']

    def mask_and_scale(image):
        qa = image.select('QA_PIXEL')
        cloud_bits = (1 << 1) | (1 << 2) | (1 << 3) | (1 << 4)
        clear_mask = qa.bitwiseAnd(cloud_bits).eq(0)

        lst_c = (
            image.select('ST_B10')
            .multiply(0.00341802)
            .add(149.0)
            .subtract(273.15)
            .rename('LST_C')
        )

        green = image.select('SR_B3').multiply(0.0000275).add(-0.2)
        swir1 = image.select('SR_B6').multiply(0.0000275).add(-0.2)
        water_mask = green.subtract(swir1).divide(green.add(swir1)).gt(0.05)

        if erode_m > 0:
            water_mask = water_mask.focalMin(radius=erode_m, units='meters')

        valid_water = clear_mask.And(water_mask)
        return lst_c.updateMask(valid_water).copyProperties(
            image, ['system:time_start', 'SPACECRAFT_ID', 'CLOUD_COVER']
        )

    def extract_metrics(image):
        lst = image.select('LST_C')
        outfall_stats = lst.reduceRegion(
            reducer=ee.Reducer.percentile([50, 95]).combine(ee.Reducer.count(), '', True),
            geometry=outfall_roi,
            scale=30,
            maxPixels=1e6,
        )
        ambient_stats = lst.reduceRegion(
            reducer=ee.Reducer.median().combine(ee.Reducer.count(), '', True),
            geometry=ambient_roi,
            scale=30,
            maxPixels=1e6,
        )

        outfall_count = ee.Number(outfall_stats.get('LST_C_count'))
        ambient_count = ee.Number(ambient_stats.get('LST_C_count'))
        both_valid = outfall_count.gt(0).And(ambient_count.gt(0))

        outfall_p95 = ee.Number(ee.Algorithms.If(both_valid, outfall_stats.get('LST_C_p95'), 0))
        ambient_med = ee.Number(ee.Algorithms.If(both_valid, ambient_stats.get('LST_C_median'), 0))
        delta_t = ee.Algorithms.If(both_valid, outfall_p95.subtract(ambient_med), None)

        diff_img = lst.subtract(ee.Image.constant(ambient_med))

        plume_area = ee.Algorithms.If(
            both_valid,
            ee.Number(
                diff_img.gt(1.5)
                .reduceRegion(reducer=ee.Reducer.sum(), geometry=outfall_roi, scale=30, maxPixels=1e6)
                .get('LST_C')
            ).multiply(0.0009),
            None,
        )

        thermal_excess = ee.Algorithms.If(
            both_valid,
            ee.Number(
                diff_img.max(0)
                .reduceRegion(reducer=ee.Reducer.sum(), geometry=outfall_roi, scale=30, maxPixels=1e6)
                .get('LST_C')
            ).multiply(0.0009),
            None,
        )

        # Match nearest ERA5 hourly wind speed (m/s) at overpass timestamp
        t = ee.Date(image.get('system:time_start'))
        era5_match = ERA5_HOURLY.filterDate(t.advance(-2, 'hour'), t.advance(2, 'hour'))
        wind_ms = ee.Algorithms.If(
            era5_match.size().gt(0),
            ee.Image(era5_match.first())
            .expression(
                'sqrt(u*u + v*v)',
                {
                    'u': ee.Image(era5_match.first()).select('u_component_of_wind_10m'),
                    'v': ee.Image(era5_match.first()).select('v_component_of_wind_10m'),
                },
            )
            .rename('wind_ms')
            .reduceRegion(reducer=ee.Reducer.first(), geometry=centroid, scale=27830, maxPixels=1e5)
            .get('wind_ms'),
            None,
        )

        return ee.Feature(None, {
            'date': t.format('YYYY-MM-dd'),
            'sensor': image.get('SPACECRAFT_ID'),
            'cloud_cover': image.get('CLOUD_COVER'),
            'delta_t_c': delta_t,
            'plume_area_km2': plume_area,
            'thermal_excess': thermal_excess,
            'water_area_km2': outfall_count.multiply(0.0009),
            'wind_ms': wind_ms,
            'valid_outfall_px': outfall_count,
            'valid_ambient_px': ambient_count,
        })

    l8 = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
    l9 = ee.ImageCollection('LANDSAT/LC09/C02/T1_L2')

    collection = (
        l8.merge(l9)
        .filterBounds(outfall_roi)
        .filterDate(cfg['start'], cfg['end'])
        .filter(ee.Filter.lt('CLOUD_COVER', 30))
        .map(mask_and_scale)
        .sort('system:time_start')
    )

    features = collection.map(extract_metrics).filter(ee.Filter.notNull(['delta_t_c']))
    rows = [f['properties'] for f in features.getInfo()['features']]

    if not rows:
        print(f'  No valid passes found for {site_key}.')
        return []

    df = pd.DataFrame(rows)
    df = df[
        (df['valid_outfall_px'] >= cfg['min_px'])
        & (df['valid_ambient_px'] >= cfg['min_px'])
        & (df['delta_t_c'] > -3.0)
        & (df['delta_t_c'] < 14.0)
    ].reset_index(drop=True)

    df['alert'] = detect_changepoints(df)

    passes = []
    for _, row in df.iterrows():
        wind_val = clean_num(row['wind_ms'], 1, None)
        cloud_val = int(clean_num(row['cloud_cover'], 0, 0))
        passes.append({
            'date': str(row['date']),
            'sensor': str(row['sensor']).replace('LANDSAT_', 'L'),
            'deltaT': clean_num(row['delta_t_c'], 2, 0.0),
            'areaKm2': clean_num(row['plume_area_km2'], 3, 0.0),
            'thermalExcess': clean_num(row['thermal_excess'], 2, 0.0),
            'waterAreaKm2': clean_num(row['water_area_km2'], 2, 0.0),
            'wind': wind_val,
            'windMs': wind_val,
            'cloud': cloud_val,
            'cloudPct': cloud_val,
            'nrcPower': lookup_diablo_nrc(str(row['date'])) if site_key == 'diablo' else None,
            'alert': None if pd.isna(row['alert']) else str(row['alert']),
        })

    print(f'  -> Saved {len(passes)} clean thermal passes for {site_key}.')
    return passes


def process_sar_site(site_key, cfg):
    print(f'Fetching Sentinel-1 IW VV SAR change for {site_key}...')
    roi = ee.Geometry.Point([cfg['lon'], cfg['lat']]).buffer(cfg['buffer_m'])

    s1_all = (
        ee.ImageCollection('COPERNICUS/S1_GRD')
        .filterBounds(roi)
        .filterDate(cfg['baseline_start'], '2026-11-30')
        .filter(ee.Filter.eq('instrumentMode', 'IW'))
        .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VV'))
    )

    # Lock to one orbit pass so radar look-angle geometry stays consistent over terrain
    desc_n = s1_all.filter(ee.Filter.eq('orbitProperties_pass', 'DESCENDING')).size().getInfo()
    asc_n = s1_all.filter(ee.Filter.eq('orbitProperties_pass', 'ASCENDING')).size().getInfo()
    orbit
