# UDUC float PPP prototype

jsan0522@whu.edu.cn

A small, standalone C11 implementation of a unified single-/dual-frequency
undifferenced uncombined (UDUC) GNSS PPP filter.  It is a simplified prototype
inspired by the UDUC design in LOONG-POS.

The current release is **float-only**: there is no ambiguity resolution, no
integer fixing, no smoothing/RTS and no PPP-AR.  It is intended as a compact,
readable reference implementation and smoke-test vehicle.

## What is implemented

- Unified UDUC measurement model for GPS, Galileo, BDS and GLONASS, with one
  band or several bands per system selected by configuration.  GLONASS G1/G2
  use the FDMA frequency-channel numbers from the RINEX header; G3 is CDMA.
- Static 3-axis receiver position, epoch-wise white-noise receiver clock,
  per-system inter-system bias (ISB), a dedicated BDS-2/BDS-3 clock-datum
  bias, zenith wet delay random walk, elevation-scaled per-satellite slant
  ionosphere random walk for multi-band processing, per-satellite/per-band
  metre ambiguities, and receiver inter-frequency code biases.
- SP3 orbits (10-point Lagrange interpolation), RINEX CLK satellite clocks
  (linear interpolation), and OSB records from a Bias-SINEX file (with
  automatic GPS broadcast TGD code-bias fallback when no OSB file is supplied).
- Broadcast navigation reader/evaluator (RINEX 3 mixed GPS/GAL/BDS/GLO):
  satellite health screening (default on), optional broadcast orbit/clock
  fallback when precise products are unavailable (default off), and GPS TGD
  fallback when no Bias-SINEX OSB file is loaded.  BDS GEO PRNs 1..5 and
  59..62 are handled with the broadcast inclined-plane/Earth-rotation special
  case.
- ANTEX satellite and receiver antenna PCO/PCV application on both code and
  phase, including receiver RINEX `ANTENNA: DELTA H/E/N` eccentricity.
- IERS 2010 degree-2/degree-3 solar and lunar solid Earth tide displacement
  (plus K1 radial correction in the tide-free convention matching IGS SINEX)
  and carrier-phase wind-up correction (Wu et al. 1993).
- IONEX/GIM slant delays for direct single-frequency correction and optional
  single-epoch mapping-function-scaled prior constraints on dual- or
  multi-frequency ionosphere states (applied once per satellite ionospheric arc
  initialization or post-gap reset).
- LLI, signal-identity/gap resets, geometry-free (GF) phase jumps for
  dual/multi-frequency arcs, and Doppler/time-differenced carrier phase
  (TDCP) residual checks across all configured bands.
- RTKLIB-style ECEF position output, console summary (including auxiliary-module counters), and
  reference-error reporting when `snx` or `ref_xyz` is supplied.

## Observation model

For receiver `r`, satellite `s`, system `k`, and band `j` with frequency
`f_j`:

```
P_{r,j}^s = rho + T + c(dt_r - dt^s) + gamma_j I_r^s + b_{k,j}
            + delta_BDS2 + IFB_{k,j} + A_{r,j}^s + eps_P

L_{r,j}^s = rho + T + c(dt_r - dt^s) - gamma_j I_r^s + B_{r,j}^s
            + b_{k,j} + delta_BDS2 + A_{r,j}^s + eps_L
```

where

- `rho` is the geometric range from the light-time/rotated satellite position
  to the instantaneous tide-displaced receiver position (`rec + dr_tide`, so
  the estimated receiver coordinates remain in the tide-free IGS SINEX frame).
- `T = m_h(el) ZHD + m_w(el) ZWD`; the hydrostatic delay is Saastamoinen and
  the wet delay uses a simple elevation mapping with an estimated `ZWD`.
- `c dt^s` is the satellite clock.  For precise CLK products it is the
  interpolated CLK value; for broadcast fallback it is the broadcast clock
  polynomial (`f0 + f1 dt` for GLONASS, quadratic otherwise).  The periodic
  relativistic term `-2 (r . v) / c^2` is added for both sources, matching
  LOONG's convention.  `dt_r` is the receiver clock state in metres,
  reinitialized as white noise at every epoch.
- `gamma_j = (f_0 / f_j)^2`, where `f_0` is the frequency of the first
  configured band of that system.  For GLONASS FDMA the two frequencies are
  formed from the same satellite FCN, so `gamma_j` uses the actual channel
  frequencies rather than the nominal band table value.  `I_r^s` is the slant
  ionospheric delay at `f_0`, estimated as a random walk per satellite.
- `b_{k,j}` is the system ISB for non-reference systems (on both code and
  phase); `delta_BDS2` is an extra bias for BDS-2 non-GEO satellites
  (PRN 6..16) on both code and phase.
- `IFB_{k,j}` is a code-only inter-frequency bias relative to the first
  configured band. It is estimated for the third and later bands, and for
  the second band of GPS, Galileo and BDS when using an external ionosphere
  constraint.
- `B_{r,j}^s` is the phase ambiguity in metres for each satellite/band arc.
- `A_{r,j}^s` is the frequency-dependent antenna correction (satellite and
  receiver PCO/PCV, plus receiver ARP eccentricity projected on the line of
  sight).  In the implementation it is subtracted from the raw code and phase
  observations before they enter the filter, which is equivalent to adding
  `A_{r,j}^s` to the geometric model as written above.
- Code and phase OSB values (in metres) are subtracted from the raw
  code/phase observations before entering the filter.  When no Bias-SINEX OSB
  file is supplied (`n_osb == 0`), GPS pseudoranges automatically fall back to
  broadcast `TGD` scaled by `(f_1 / f_j)^2 * c * TGD`.
- Carrier-phase wind-up (`phw * lambda_j`, in metres) is subtracted from the
  phase observations per satellite and band using continuous cycle tracking.

With one configured band, the filter uses code minus the GIM slant delay and
carrier phase plus the same delay. There is no estimated ionosphere state.
Satellites without a usable GIM delay are omitted.

With multiple bands, the filter estimates slant ionosphere as a random walk
with elevation-dependent process noise `iono_process_sigma_mpsqrt * M(el) * sqrt(dt)`,
where `M(el)` is the thin-shell mapping function (`R_e = 6371 km`, `H = 450 km`).
A covered GIM adds one prior slant-delay measurement per satellite ionospheric
arc at initialization (or after a gap/slip reset) with mapping-function-scaled
standard deviation `gim_iono_sigma_m * M(el)`, avoiding repeated injection of
correlated global GIM biases across later epochs. When the product does not
cover an epoch, the raw observations still update the filter.

Observation weights are `sigma^2 / sin(el)^2` (with a minimum sine clamp);
BDS observations use an additional factor of 2 in sigma.  No elevation mask
below `min_elev_deg` (default 7 deg) is accepted.  A built-in 50 m gross
innovation guard rejects extreme millisecond receiver jumps or anomalous
satellite clocks automatically; tighter statistical data gating is available
through `gate_sigma` (disabled by default, `0`).

### BDS clock datum handling

With the sample WUM rapid products, the CLK file has constellation/generation
clock-datum offsets relative to the SP3 clock column: about +263 m for GPS,
+261 m for Galileo, +273 m for BDS-2 IGSO/MEO (C06-C16), +263 m for BDS-3
(C19+), and a different/smaller offset for BDS-2 GEO (C01-C05).  Consequently:

- BDS GEO satellites (BDS-2 PRN 1..5 and BDS-3 PRN 59..62) are excluded by
  default (`exclude_bds_geo = 1`).
- BDS-2 non-GEO satellites (PRN 6..16) get a dedicated `bds_delta` state
  estimated on both code and phase (`bds_delta_init_sigma_m = 30`,
  `bds_delta_process_sigma_mpsqrt = 0.01`).

This removes the tens-of-metres BDS bias that appears when GEO satellites
and/or a single BDS ISB are used with this product set.  Set
`exclude_bds_geo = 0` only when using products whose GEO clocks are consistent
with the rest of BDS.  Note that the WUM CLK file itself is offset by about
+0.88 us (~263 m) from the SP3 header clock column and the broadcast clock
values; a common offset is absorbed by the receiver clock in normal precise
runs but causes an inconsistency when precise and broadcast clocks are mixed.

### GLONASS handling

- The RINEX 3 header `GLONASS SLOT / FRQ #` lines are parsed into a
  per-PRN frequency-channel number `k`.  G1 is
  `1602.000 + 0.5625 k` MHz and G2 is `1246.000 + 0.4375 k` MHz; G3 is the
  CDMA band at `1202.025` MHz.  A GLONASS FDMA satellite without a header FCN
  is skipped rather than assigned a wrong wavelength.
- Configured GLONASS bands default to `glo_bands = 1 2` (G1/G2 FDMA); band
  `3` selects G3 (`C3X/L3X` or `C3Q/L3Q`).  Signal selection, LLI, GF and
  Doppler/TDCP slip handling and OSB matching by signal name are shared with
  the other constellations.
- In mixed GPS+GLONASS runs, the estimated `isb_glo` state absorbs the
  GLONASS-GPS clock datum/hardware bias (for the sample WUM products it is
  about `-247.8 m`, or `-0.826 us`).  In a GLONASS-only run that constant is
  absorbed by the receiver clock state.  No frequency-dependent receiver
  inter-channel-bias (ICB) state is estimated; satellite OSB records and the
  common system ISB are applied.

## Cycle-slip handling

At each epoch, for every valid satellite/band:

1. LLI bits (when `use_lli = 1`), missing-track, arc-gap
   (`arc_gap_sec = 60 s`), or a change of signal pair/frequency marks a new
   arc (and a slip when the signal identity changes).
2. Dual/multi-frequency arcs: the geometry-free phase combination
   `L_a - L_b` change is compared with `gf_slip_m` (default 0.1 m).  If it is
   exceeded, both bands are marked as slipped because GF cannot identify which
   band slipped.
3. Doppler/TDCP check (available on both single- and dual-frequency arcs):
   compare the carrier-phase change with integrated Doppler over the same
   interval for each system and band. With at least three satellites, remove
   the group median to account for common clock changes. Use the opposite
   Doppler sign if the nominal sign has a median absolute residual above
   `doppler_slip_cycles` and the opposite sign passes that check. Skip this
   test when both signs fail. Flag individual deviations above the same
   threshold (default 15 cycles).

A slip resets the affected ambiguity state(s) at the epoch; the ionosphere
state is kept unless `reset_iono_on_slip = 1`.  Configured signal selection
tries signal pairs in a fixed priority order and uses the first pair for which
both code and phase are present in the epoch, so partial signal availability
can legitimately create a new arc.

## Products and models

- **SP3**: 10-point Lagrange interpolation of satellite position/velocity;
  orbit and clock are rejected outside the product time span (no
  extrapolation). Include coverage for the signal transmission times, which
  precede the observation epochs.
- **CLK**: linear interpolation of `AS` satellite clock records.
- **OSB**: Bias-SINEX reader accepts only `OSB` records with unit `ns`,
  validity begin/end times, and linear slope about the interval midpoint.
  `DOCB` day-boundary records are ignored.  Missing OSB values are treated as
  zero unless `require_code_osb = 1`.
- **Broadcast navigation**: RINEX 3 mixed navigation records for GPS, Galileo,
  BDS and GLONASS are parsed.  GPS/Galileo/BDS use broadcast Kepler elements
  (with the BDS GEO special case for PRN 1..5 and 59..62); GLONASS uses the
  broadcast state vector with Runge-Kutta integration.  Selected-record
  validity windows are 2 h for GPS, 3 h for Galileo, 6 h for BDS and 0.5 h for
  GLONASS.  The primary use is health screening (`nav_health_check = 1`):
  records with a nonzero broadcast health/svh flag reject the observed
  satellite at that epoch; a missing record (`-1`) is not treated as a
  rejection so precise products remain usable.  The optional broadcast
  fallback (`nav_fallback = 1`) supplies orbit/clock only for satellites
  lacking a complete precise SP3+CLK pair.  When no Bias-SINEX OSB file is loaded, GPS broadcast `TGD` is automatically
  applied to GPS pseudoranges as `(f_1 / f_j)^2 * c * TGD`; when an OSB file
  is supplied, Bias-SINEX OSB takes precedence.
- **ANTEX (ATX)**: satellite and receiver antenna entries with validity
  intervals and open-ended validity, frequency blocks, PCO (mm converted to
  m), and NOAZI or azimuth-dependent PCV grids (bilinear interpolation with
  azimuth wrap and zenith clamp).  Satellite entries prefer the latest
  `valid_from` at the epoch; receiver entries are ranked by antenna
  type/radome and serial.  Frequency blocks are matched by constellation and
  nominal frequency (within 0.1 MHz), with a cross-system same-frequency
  fallback used by receiver calibrations (for example Galileo E1 -> GPS G01).
  Satellite body frame is nadir/Sun nominal (Z nadir, Y normal to the
  Sun-satellite plane, X closing the right-handed triad); receiver geometry is
  local NEU with RINEX `ANTENNA: DELTA H/E/N` mapped to NEU `(N, E, U)`.
  PCO/PCV are applied equally to code and phase.  Missing satellite or
  receiver frequency calibrations use zero correction by default
  (`atx_missing_zero = 1`) and are counted/warned; `atx_missing_zero = 0`
  drops the affected band instead.  Unlike LOONG, this prototype applies PCV to code as well as phase
  (GAMP/RTKLIB-like) and evaluates satellite attitude at the reception
  epoch/frame.
- **Solid Earth tide & phase wind-up**: IERS 2010 degree-2/degree-3 solar and
  lunar solid Earth tide displacements plus K1 radial correction (tide-free
  convention matching IGS SINEX), and continuous carrier-phase wind-up
  correction (Wu et al. 1993) on all carrier-phase observations.
- **GIM / IONEX**: fixed-column IONEX parser for TEC maps (2D or 3D grids,
  `9999` missing values, exponent scaling, RMS maps skipped) and a
  single-layer thin-shell slant delay at the first grid height.  Latitude/longitude bilinear interpolation clamps at grid edges,
  handles north-to-south latitude ordering, and wraps across +/-180 deg when
  the grid spans the full longitude range.  The requested/first height map is
  used with the `1/cos(z)` (COSZ) single-layer mapping; the mapping-function
  header is parsed and recorded, but other mapping types are not separately
  implemented. The delay is evaluated at the first configured frequency.
- **Geometry**: transmit-time light-time iteration with Earth-rotation
  (Sagnac) rotation of the satellite position to reception ECEF.
- **Atmosphere**: Saastamoinen hydrostatic zenith delay and a simple wet
  mapping function; the ZWD state is initialized from `zwd_guess_m` with
  `zwd_init_sigma_m` and random-walk process noise.
- **Not modelled**: ocean tide loading, pole tides, second-order
  ionospheric terms, relativistic light deflection, tropospheric gradients,
  and GLONASS receiver ICB.  QZSS, IRNSS/NavIC and SBAS are not supported.
  Signal frequencies and code/phase pair priorities are listed in
  `src/util.c`.

## Input files: required vs optional

For rigorous static PPP the standard product set is observation, precise orbit
(SP3), precise clock (CLK), broadcast navigation (for health/fallback), antenna
model (ATX), and — when the precise clock is bias-referenced — a bias product
(Bias-SINEX BIA/OSB). Single-frequency processing also requires an IONEX file.

| File / config key | Role | Prototype status |
|---|---|---|
| `obs` (RINEX 3) | observations | required |
| `sp3` | precise satellite orbit | required |
| `clk` | precise satellite clock | required |
| `nav` (RINEX 3 broadcast nav) | satellite health, optional orbit/clock fallback, TGD metadata | required in config; health check on by default, fallback off by default |
| `atx` | satellite/receiver PCO/PCV and receiver ARP eccentricity | required in config; `use_atx = 1` by default |
| `osb` (BIA/OSB) | satellite code/phase signal biases | optional in config, but needed for consistency with this WUM CLK; see below |
| `gim` / IONEX | slant ionosphere correction or constraint | required for one band, optional for multiple bands |

Use an OSB product consistent with the clock product and the selected
observation signals. Use the bias metadata in the CLK header when available.

The prototype requires nonempty `obs`, `sp3`, `clk`, `nav` and `atx` paths in
the configuration. The `osb` path is optional. Use `use_atx = 0` to disable
antenna corrections while still loading the ATX file.

## Configuration

Configuration files are plain `key = value` text (not TOML sections).  Relative
paths are resolved against the directory containing the configuration file.
Strings may be quoted.  Run `uduc <config> --print-config` to print the
resolved configuration.

Common keys:

| Key | Default | Meaning |
|---|---|---|
| `obs`, `sp3`, `clk`, `nav`, `atx` | required | RINEX 3 observation, SP3 orbit, RINEX CLK, RINEX 3 broadcast nav, ANTEX files |
| `osb` | empty | optional Bias-SINEX OSB file |
| `gim` | empty | IONEX/GIM file, required if an enabled system uses one band |
| `out` | `result/uduc_float.pos` | RTKLIB-style ECEF `.pos` output path. Use a `.csv` extension for detailed diagnostics. |
| `systems` | `GPS` | enabled systems: `GPS`, `GAL`, `BDS`, `GLO` (aliases `G`, `E`, `C`, `R`) |
| `gps_bands`, `gal_bands`, `bds_bands`, `glo_bands` | `1 2`, `1 5`, `2 6`, `1 2` | configured band IDs |
| `ref_system` | `GPS` | clock datum system; falls back to first enabled system |
| `snx` | empty | optional SINEX station coordinates from `SOLUTION/ESTIMATE`. Matched by the first four characters of the RINEX `MARKER NAME`. |
| `ref_xyz` | unset | optional reference ECEF X Y Z (m). Used if no SINEX position was supplied or usable. Initial position comes from the RINEX header. |
| `min_elev_deg` | `7.0` | elevation mask (deg) |
| `code_sigma_m`, `phase_sigma_m` | `0.6`, `0.003` | observation sigmas (m) |
| `pos_sigma_m`, `clock_sigma_m` | `30`, `100` | position/epoch clock priors (m) |
| `isb_init_sigma_m`, `isb_process_sigma_mpsqrt` | `10`, `0.01` | ISB prior/random-walk sigma (m, m/sqrt(s)) |
| `bds_delta_init_sigma_m`, `bds_delta_process_sigma_mpsqrt` | `30`, `0.01` | BDS-2 delta prior/process sigma |
| `exclude_bds_geo` | `1` | exclude BDS GEO PRN 1..5 and 59..62 |
| `zwd_guess_m`, `zwd_init_sigma_m`, `zwd_process_sigma_mpsqrt` | `0.15`, `0.5`, `0.0001` | ZWD state |
| `iono_init_sigma_m`, `iono_process_sigma_mpsqrt` | `10`, `0.005` | per-satellite slant ionosphere state (scaled by mapping function) |
| `amb_init_sigma_m` | `30` | ambiguity prior sigma (m) |
| `ifb_init_sigma_m` | `100` | code IFB prior sigma for third+ band |
| `arc_gap_sec`, `iono_reset_gap_sec` | `60`, `300` | new-arc and iono reset gaps (s) |
| `gf_slip_m` | `0.1` | GF phase-jump threshold (m) |
| `doppler_slip_cycles` | `15` | TDCP deviation threshold (cycles) |
| `use_lli`, `reset_iono_on_slip` | `1`, `0` | slip options |
| `gate_sigma` | `0` | residual gating threshold in sigma (0 = off) |
| `require_code_osb`, `verbose` | `0`, `1` | OSB requirement and verbosity |
| `use_atx`, `atx_missing_zero` | `1`, `1` | apply ATX PCO/PCV; zero-fill missing frequency (0 = drop band) |
| `nav_health_check`, `nav_fallback` | `1`, `0` | reject broadcast-unhealthy satellites; allow broadcast orbit/clock fallback |
| `use_gim_iono`, `gim_iono_sigma_m` | `1`, `1.0` | enable GIM and set the zenith prior standard deviation (m), scaled by thin-shell `M(el)` once per ionospheric arc |

Verbosity: `verbose = 1` prints epoch summaries and the `Aux:` diagnostic line
(`nav_health_rejected`, `nav_fallback_sat_epochs`, `atx_sat_match`,
`atx_sat_miss`, `atx_rec_match`, `atx_rec_miss`, `gim_corrected`,
`gim_constraints`, `gim_rejected`, `gim_missing`, `doppler_reversed_groups`,
`doppler_unusable_groups`).
`verbose = 2` prints per-row residuals and first-time missing-ATX/health/fallback
debug messages to stderr; `verbose = 3` additionally prints antenna correction
components (satellite/receiver PCO/PCV and receiver eccentricity) per band.

Band IDs:

- GPS: `1` (L1: C1C/L1C, C1W/L1W, C1X/L1X), `2` (L2: C2W/L2W, C2X/L2X,
  C2L/L2L, C2S/L2S), `5` (L5: C5X/L5X, C5Q/L5Q).
- Galileo: `1` (L1: C1X/L1X, C1C/L1C), `5` (L5), `7` (E5b), `6` (E6), `8`
  (E5AltBOC).
- BDS: `2` (B1I: C2I/L2I), `6` (B3I: C6I/L6I), `1` (B1C: C1X/L1X, C1P/L1P),
  `5` (B2a), `9` (B2b: C7D/C7I/C7Z with matching L7D/L7I/L7Z).
- GLONASS: `1` (G1 FDMA: C1C/L1C, C1P/L1P), `2` (G2 FDMA: C2C/L2C,
  C2P/L2P), `3` (G3 CDMA: C3X/L3X, C3Q/L3Q).  G1/G2 wavelengths depend on
  the satellite FCN from the RINEX header.

## Build and run

Requirements: C11 compiler, CMake >= 3.16, and a generator such as Ninja.

```powershell
cd C:\workspace\UDUC
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
# Edit the input file paths in the corresponding configuration first.
.\build\uduc.exe configs\single_frequency.toml
.\build\uduc.exe configs\dual_frequency.toml
```

The [single-frequency configuration](configs/single_frequency.toml) requires
IONEX for direct correction. The [dual-frequency configuration](configs/dual_frequency.toml)
uses the unconstrained baseline with `gim = ""`. Set `gim` to an existing IONEX path
and `use_gim_iono = 1` to apply single-epoch mapping-function-scaled GIM priors
at each satellite ionospheric arc initialization. Both files contain example
values and comments. Supply your own input files at the paths you configure.

Options: `--print-config` prints the resolved paths/options, `--quiet` sets
`verbose = 0`. Each run writes a position file to the configured `out` path.
The default format is RTKLIB-style space-separated GPST and ECEF coordinates.
The quality flag is `6` for PPP, and `ns` counts satellites with accepted
observations. The covariance columns use signed square roots of the
ECEF cross covariances. Age and ambiguity ratio are zero because they do
not apply to this float PPP solution. E, N and U immediately before these
columns are coordinate differences from the reference station in metres.
The ENU axes are fixed at the reference coordinates. The program prefers
SINEX, then uses `ref_xyz` if present. Without either input, ENU is blank.
Use a `.csv` extension to keep the diagnostic columns and reference errors.
Both formats and reference RMS
include only epochs with accepted GNSS observation rows.

## Repository layout

```
CMakeLists.txt          C11 build definition
src/uduc.h              shared types, constants and interfaces
src/util.c              config parsing/defaults, time, signal tables, helpers
src/rinex.c             RINEX 3 epoch reader, signal selection, OSB application
src/products.c          SP3/CLK/OSB readers, interpolation and lookups
src/nav.c               RINEX 3 broadcast nav reader/evaluator/health
src/antex.c             ANTEX reader, selection, PCO/PCV interpolation
src/ionex.c             IONEX/GIM reader and slant-delay evaluation
src/filter.c            dynamic-slot sequential scalar EKF
src/solver.c            UDUC geometry, states, slips, rows, output
src/main.c              CLI entry point
configs/                single-frequency and dual-frequency templates
result/                 generated position outputs when using the template paths
```
