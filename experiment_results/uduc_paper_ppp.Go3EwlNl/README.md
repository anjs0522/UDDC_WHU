# UDUC October 2020 and October 2024 PPP experiment

This run uses the same UDUC Linux executable verified on ALBH 2024 DOY 275.
No UDUC source or binary was modified. Settings use UDUC's default tropospheric
mapping and ionosphere process noise; the GIM constraint runs throughout the
dual-frequency session when available. This is a UDUC rerun of the article's
comparison design, not a rerun of the original GAMP estimator.

Stations: existing 20-station list in project/gamp/stations_20.json.
Dates: DOY 275–305 for each year. 2020 compares WRTG and USRG. 2024 additionally
compares CRTG and IRTG. GPS, static forward PPP, 30 s grid, 7 degree elevation mask.
The original day's four nominal 6 h starts are used where the paper's archived
common coverage includes the session. Actual epochs are limited to the common
coverage of the real-time products being compared. CODE SP3 and CLK products,
IGS20 ATX and the previously used year-specific weekly IGS SINEX files are used.
The SINEX and ANTEX subsets retain the records relevant to the original stations
and GPS. The clock subset retains only GPS records. Broadcast RINEX 2 GPS records
are converted to RINEX 3 without changing ephemeris values.

SF: direct GIM correction on L1, ten consecutive epochs with three-dimensional
error at most 1.5 m. The post-convergence 3D RMSE uses common epochs from 30 min
after the latest convergence through the end of the day, with at least 60 samples.
DF: independent L1/L2 cold starts at 00, 06, 12 and 18 GPST where covered; ten
consecutive epochs with horizontal error at most 0.10 m and 3D error at most
0.20 m. Median and IQR use converged windows. The configured GIM standard
deviation is the UDUC default (2.0 m). Products are replayed from archived IONEX.

Daily metrics and compressed position solutions are under results/<year>/<day>/.
summary.csv and all_metrics.csv are created by the dependent summary job.
coverage.json identifies any missing day explicitly.
