# Nuclear & Accelerator Anomaly Monitor

**Live Dashboard:** (https://karanveersinghb.github.io/Nuclear-Anomaly-Monitor/)

This project uses open-source satellite imagery (Landsat 8/9 and ERA5 weather data) to track whether nuclear reactors are running, shut down for refueling, or ramping up—without needing access to the facility. It also includes a second module that applies the same time-series anomaly detection logic to Beam Loss Monitor (BLM) and cryogenic heat-load thresholds modeled on CERN's LHC.

I built this as a computer science undergraduate interested in nuclear security and computational physics, starting from the basic thermodynamics and radiation physics I learned during JEE preparation and applying it to real satellite datasets.

---

## Core Idea (The Basic Physics)

1. **Waste Heat in Cooling Water:** Because of Carnot efficiency limits, a typical nuclear power plant converts roughly a third of its heat into electricity and dumps the remaining two-thirds into cooling water:
   $$Q_{\text{rejected}} = \dot{m} \, c_p \, \Delta T$$
   For reactors that discharge directly into an ocean or river (once-through cooling), that warm water creates a measurable surface temperature jump ($\Delta T$) compared to nearby ambient water.
2. **Canceling Out Weather & Seasons:** By subtracting the median temperature of an offshore ambient water box ($T_{\text{ambient}}$) from the discharge outfall box ($T_{\text{outfall}}$) inside the same satellite pass:
   $$\Delta T(t) = T_{\text{outfall}}(t) - T_{\text{ambient}}(t)$$
   seasonal temperature swings and atmospheric biases largely cancel out, leaving the thermal signature of the plant.
3. **Wind Mixing:** Strong coastal winds mix the surface water and shrink the visible thermal plume even when a reactor is at full power, so the pipeline also pulls hourly 10m wind speed from ECMWF ERA5 for each satellite pass.

---

## Sites Included

* **Diablo Canyon Power Plant (USA):** Used to calibrate and test the method. Because the U.S. NRC publishes daily reactor power status reports, I can compare satellite-measured $\Delta T$ directly against real refueling outages and calculate correlation ($R^2$) and outage detection F1 scores.
* **Barakah Nuclear Power Plant (UAE):** Four reactors came online one after another between 2020 and 2024, providing a step-by-step test of how the thermal plume grows as each unit starts up.
* **Yongbyon Nuclear Center (DPRK):** A real-world non-proliferation case study tracking cooling water discharge into the Kuryong River and estimating cumulative thermal energy ($\text{MWd}_{\text{th}}$) and approximate Pu-239 production bounds.
* **Chernobyl & Fukushima Daiichi (Negative Controls):** Shut-down accident sites used to verify that the detector does not trigger false-positive "active reactor" alerts when $\Delta T \approx 0^\circ\text{C}$, while tracking cooling-pond surface area changes at Chernobyl.
* **CERN LHC Complex & BLM Module:** Tracks surface cooling activity at Meyrin/Prévessin and includes a separate tab testing threshold and spike detection on LHC arc heat loads (175 W/half-cell quench limit) alongside a simple exponential concrete-shielding attenuation plot.

---

## How It Works

* **`fetch_gee.py`:** Connects to the Google Earth Engine Python API, merges Landsat 8 and Landsat 9 thermal bands (`ST_B10`), masks out clouds using `QA_PIXEL`, isolates water using MNDWI, and erodes coastal water masks inward by 90 meters so warm shoreline rocks and concrete do not contaminate the water temperature readings. It then attaches ERA5 wind speeds, flags sudden temperature drops or ramp-ups, and saves `all_sites_data.json`.
* **`index.html`:** A standalone HTML/JavaScript dashboard (Leaflet.js + Chart.js) that loads `all_sites_data.json` automatically, lets you scrub through historical satellite passes, adjust the $\Delta T$ detection threshold, view ROC/F1 sensitivity curves, and export a CSV report for any site.

---

Known Limitations:
Closed-Loop Cooling Towers: Roughly half of the world's reactors use cooling towers instead of discharging warm water into a river or ocean. 
Water $\Delta T$ tracking cannot see those plants; they require optical or radar (SAR) steam-plume monitoring instead.
Spatial Resolution: Landsat's thermal infrared band has a native resolution of 100 meters (resampled to 30 meters), which makes narrow rivers (like the Kuryong River at Yongbyon) noisier than open coastal outfalls.
Cloud Blind Windows: Optical and thermal satellites cannot see through clouds or coastal fog, creating multi-week observation gaps between valid passes.
No Direct Radiation Detection: Satellites cannot detect gamma rays or neutrons from orbit—they only measure indirect physical proxies like waste heat and water-surface changes.
