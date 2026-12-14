# ArrayTrack MATLAB Simulation

## 1. Setup

Use MATLAB R2018b or later on a standard computer. No additional libraries, toolboxes, or radio hardware are required. Extract the three MATLAB scripts into one folder and set it as the Current Folder in MATLAB.

## 2. Reproduce the figures

Run each command separately in the MATLAB Command Window. Runtimes are estimates.

| Report | Command | Output | Estimated runtime |
|---|---|---|---|
| Section V-A | `music_validation` | Single-path MUSIC spectrum and angle error | A few seconds |
| Fig. 2 | `spatial_smoothing` | Ordinary and smoothed MUSIC spectra, plus eigenvalues | A few seconds |
| Figs. 1 and 3 | `position_estimation` | Error CDF (Fig. 3), then location heatmap (Fig. 1) | About 1 minute |

**For Figs. 1 and 3**, change line 8 of `position_estimation.m` from `SNR_dB = -10;` to `SNR_dB = 0;` and save before running.

## 3. Data and analysis

Each script generates its own data using a fixed random seed. No input files or data folders are needed. After running `position_estimation`, inspect `results` in the MATLAB workspace for mean, median, and 90th-percentile errors by AP count. Save any plots or results before starting another script, since each clears the workspace and closes figures.
