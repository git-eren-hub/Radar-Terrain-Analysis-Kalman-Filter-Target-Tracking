# Radar Terrain Analysis & Kalman Filter Target Tracking

This repository contains MATLAB tools and algorithms developed for processing Digital Elevation Models (DEM) and performing advanced target tracking. The project addresses two main engineering challenges: automated terrain data format conversion and statistical target state estimation using noisy radar measurements.

![3D Terrain Tracking](assets/last3d.jpg)
*Figure 1: 3D Visualization of True, Noisy (Measured), and Kalman Filtered target trajectories over a Digital Terrain Elevation Data (DTED) matrix.*

## Table of Contents
1. [Project Overview](#project-overview)
2. [Task 1: SRTM to DTED Conversion](#task-1-srtm-to-dted-conversion)
3. [Task 2: Target Tracking via Kalman Filter](#task-2-target-tracking-via-kalman-filter)
4. [Coordinate Transformations](#coordinate-transformations)
5. [Technologies & Skills](#technologies--skills)

---

## Project Overview
In radar and electronic warfare systems, understanding the terrain and accurately tracking objects (both near-ground and at fixed altitudes) is critical. This project involves parsing raw geographical data, injecting and handling measurement noise, and utilizing statistical filtering techniques to determine an object's state (e.g., whether a tracked object is a ground vehicle or an airborne target).

---

## Task 1: SRTM to DTED Conversion
Digital Terrain Elevation Data (DTED) is a standard format used for elevation data, often requiring specific header configurations (UHL, DSI, ACC) compared to raw Shuttle Radar Topography Mission (SRTM) data. 

* **Automated Batch Processing:** Developed a MATLAB pipeline to automatically scan directories for `SRTM1` (.hgt) files and convert them into structured `DTED2` (.dt2) formats.
* **Header Manipulation:** Engineered the correct metadata insertion (Security codes, Origin Lat/Lon, Accuracy metrics) into the 16-bit integer elevation matrices.
* **Void Handling & Validation:** Addressed anomalies such as radar shadows (voids represented by -32767/-32768) and performed statistical comparisons (RMSE, Bias, MAE) to validate the generated DTED files against standard samples.

![DTED Elevation Matrix](assets/dted.jpg)
*Figure 2: 2D Projection of the 3601x3601 DTED2 Elevation Matrix showcasing terrain features.*

---

## Task 2: Target Tracking via Kalman Filter
The core of the analysis involves tracking targets using a Linear Kalman Filter to mitigate radar measurement noise. The filter estimates the state of the object $[x, y, z, v_x, v_y, v_z]$ in a 3D space recursively.

### Filtering Noisy Radar Data
Radar measurements intrinsically contain noise. By fusing a defined motion model (State Transition) with the measurement model, the Kalman Filter applies optimal gain to correct the target's trajectory. 

![Kalman Filter Smoothing](assets/last_image.jpg)
*Figure 3: ENU Track demonstrating the filter's effectiveness. Red dots indicate noisy radar measurements, while the solid line represents the smoothed Kalman Filter trajectory.*

### Altitude Analysis (AGL vs. MSL)
Two specific scenarios were modeled:
1. **Near-Ground Tracking (AGL):** Determining if a target is navigating on the ground or flying at a very low altitude by continuously calculating the Root Mean Square Error (RMSE) between the target's trajectory and the terrain surface.
2. **Fixed-Altitude Tracking (MSL):** Tracking an object moving at a constant Mean Sea Level (MSL) altitude and calculating its real-time distance from the underlying terrain to prevent collisions or assist in situational awareness.

![MSL vs DTED Altitude](assets/plane_plot2.jpg)
*Figure 4: Real-time comparison of the Kalman-estimated target altitude (MSL) against the DTED ground elevation.*

---

## Coordinate Transformations
To achieve accurate tracking relative to a specific radar location, raw Geodetic coordinates (Latitude, Longitude, Altitude) extracted from the DTED matrices are not sufficient. The project implements a robust transformation pipeline:
1. **Geodetic to ECEF:** Converted raw coordinates to Earth-Centered, Earth-Fixed systems.
2. **ECEF to ENU:** Transformed coordinates to a local East-North-Up (ENU) Cartesian system, using the radar's exact position as the reference point for realistic physical tracking.

---

## Technologies & Skills
* **Languages:** MATLAB (Algorithms, Batch Scripting, Data Visualization)
* **Signal Processing:** Linear Kalman Filtering, Noise Injection, Error Smoothing
* **Geospatial Data:** SRTM, DTED, Geodetic / ECEF / ENU transformations, WGS84 Ellipsoid modeling
* **Statistical Analysis:** RMSE, Bias, Standard Deviation, Mean Absolute Error (MAE)