# Reading the evidence

All lengths are in metres, times in seconds and discharges in cubic metres per second unless the column states another unit.

| File | How to read it |
|---|---|
| [run.json](run.json) | Reference configuration, assumptions, hardware and numerical settings. |
| [water.csv](water.csv) | Signed boundary fluxes, nominal discharge coefficient, axial pressure drop in Pa, lip speed and the range of the final water discharge samples. |
| [checks.csv](checks.csv) | Engineering gates and information-only diagnostics. A small residual does not establish spatial or temporal resolution. |
| [settling.csv](settling.csv) | Final downward speed and the corresponding reference in still water. |
| [sweep.csv](sweep.csv) | One row per coupled case. Counts are computational parcels. Each has a constant statistical weight within its own case. |
| [history.csv](history.csv) | Equal-duration bins, including startup. Sum the leak column over the final half and divide by the sum of injections over those same bins. |
| [repeats.csv](repeats.csv) | Seed-offset reruns and absolute differences in capture fraction. |
| [retention.csv](retention.csv) | End-of-run particle inventory. Upstream means x < 0. The passage diagnostic combines parcels at or beyond the hole plane with main-outlet and leak escapes. |
| [controls.csv](controls.csv) | Dilute reruns with the higher-feed step size and coupling filter at the middle speed. |
| [inlet.csv](inlet.csv) | GPU tracks from the inlet. Passed means the particle travelled beyond the downstream cutoff. Unfinished means the step budget expired. |
| [gpu.csv](gpu.csv) | Separate local GPU releases near the crown. The local sampling region changes the denominator. |
| [comparison.csv](comparison.csv) | Difference between the shorter-step inlet GPU estimate and dilute MPPIC in percentage points. |
| [device.csv](device.csv) | Sampled NVIDIA telemetry during the GPU inlet study, including CPU field resampling between kernels. |

## Sweep columns

- **capture** is window_leak / window_injected. **first** and **last** use the two halves of that same observation window. A zero is an observation over finite time.
- **mass_kg** is the cumulative injected particle mass. **mass_error_pct** compares it with the retained cloud mass and patch counts multiplied by the mass represented by a parcel.
- **lip_fraction** is the time mean of the volume-weighted raw concentration in the lip zone. **carrier_deficit** uses the carrier volume fraction after limiting and, for the higher feed, averaging. **peak_raw_theta** is the maximum single-cell value anywhere during transport. Values exceeding unity indicate parcel sampling too coarse for individual cells.
- **Q** is the time mean of the carrier face flux on the leak patch. **Q_std** measures its variation. **Q_open** comes from steady water flow at the matching inlet speed. **Q_ratio** is their ratio. This diagnostic uses the carrier velocity flux, without an extra multiplication by liquid volume fraction.
- **mean_Co** averages the reported domain Courant number in time. **max_Co** is the highest local value recorded anywhere. The particle tracking Courant limit is a separate control.
- **St** uses the nominal hole area. **velocity_ratio** uses the specified main inlet speed. **error_bar** is a fraction, while a column ending in **_pct** is already a percentage.
- **wall_s** includes decomposition and solver execution. Cases ran concurrently, so summing this column overstates elapsed wall time.

The saved plane and track arrays are compact figure inputs. The trajectory galleries contain selected paths. Only the count tables and inlet histograms represent the full samples.
