# Effects of Muscle Fatigue on Selection Performance and Motor Behavior Across Task Demands

This repository contains the dataset and analysis code for our study of muscle fatigue, perceived exertion, and selection performance during sustained direct-touch pointing in virtual reality. The dataset links target activation and touch events to upper-limb kinematics, surface electromyography (sEMG) spectral indices, and Borg CR10 ratings.

## Study design and analysis sample

The study included 22 participants. Each participant completed seven blocks of nine rings. Each block covered all combinations of three movement amplitudes (15°, 30°, 45°) and three target widths (1.5°, 2.5°, 3.5°). Each ring comprised eight inter-target selections at a fixed amplitude and width.

A selection spans target activation through successful acquisition, including any retries. Selections were excluded if they lasted more than 6 seconds or if the first touch was closer to the starting target centre than to the destination centre in the task plane. The analysis sample comprises 10,907 selections across 1,386 rings, with 1,205,642 tracking frames.

## Data files

The 1,205,642 tracking frames are grouped by participant across 22 compressed CSV files. Each file contains a header and all frames for one participant. The analysis scripts read all files automatically.

All CSV files use UTF-8 with a byte order mark (BOM). Empty cells indicate missing values.

| File | Rows | Content | Row identifier |
|---|---|---|---|
| `data/tracking_P004.csv.gz` | 53,639 | Shoulder, elbow, wrist, and index-fingertip positions | `selection_id` + `time_relative_s` |
| `data/tracking_P006.csv.gz` | 42,171 | Shoulder, elbow, wrist, and index-fingertip positions | `selection_id` + `time_relative_s` |
| `data/tracking_P008.csv.gz` | 68,818 | Shoulder, elbow, wrist, and index-fingertip positions | `selection_id` + `time_relative_s` |
| `data/tracking_P009.csv.gz` | 56,255 | Shoulder, elbow, wrist, and index-fingertip positions | `selection_id` + `time_relative_s` |
| `data/tracking_P010.csv.gz` | 36,281 | Shoulder, elbow, wrist, and index-fingertip positions | `selection_id` + `time_relative_s` |
| `data/tracking_P011.csv.gz` | 58,861 | Shoulder, elbow, wrist, and index-fingertip positions | `selection_id` + `time_relative_s` |
| `data/tracking_P012.csv.gz` | 54,172 | Shoulder, elbow, wrist, and index-fingertip positions | `selection_id` + `time_relative_s` |
| `data/tracking_P013.csv.gz` | 61,384 | Shoulder, elbow, wrist, and index-fingertip positions | `selection_id` + `time_relative_s` |
| `data/tracking_P014.csv.gz` | 57,028 | Shoulder, elbow, wrist, and index-fingertip positions | `selection_id` + `time_relative_s` |
| `data/tracking_P015.csv.gz` | 62,186 | Shoulder, elbow, wrist, and index-fingertip positions | `selection_id` + `time_relative_s` |
| `data/tracking_P016.csv.gz` | 50,191 | Shoulder, elbow, wrist, and index-fingertip positions | `selection_id` + `time_relative_s` |
| `data/tracking_P017.csv.gz` | 52,863 | Shoulder, elbow, wrist, and index-fingertip positions | `selection_id` + `time_relative_s` |
| `data/tracking_P018.csv.gz` | 63,875 | Shoulder, elbow, wrist, and index-fingertip positions | `selection_id` + `time_relative_s` |
| `data/tracking_P019.csv.gz` | 57,152 | Shoulder, elbow, wrist, and index-fingertip positions | `selection_id` + `time_relative_s` |
| `data/tracking_P020.csv.gz` | 55,470 | Shoulder, elbow, wrist, and index-fingertip positions | `selection_id` + `time_relative_s` |
| `data/tracking_P021.csv.gz` | 72,537 | Shoulder, elbow, wrist, and index-fingertip positions | `selection_id` + `time_relative_s` |
| `data/tracking_P022.csv.gz` | 49,210 | Shoulder, elbow, wrist, and index-fingertip positions | `selection_id` + `time_relative_s` |
| `data/tracking_P023.csv.gz` | 46,790 | Shoulder, elbow, wrist, and index-fingertip positions | `selection_id` + `time_relative_s` |
| `data/tracking_P024.csv.gz` | 58,323 | Shoulder, elbow, wrist, and index-fingertip positions | `selection_id` + `time_relative_s` |
| `data/tracking_P026.csv.gz` | 48,607 | Shoulder, elbow, wrist, and index-fingertip positions | `selection_id` + `time_relative_s` |
| `data/tracking_P027.csv.gz` | 51,022 | Shoulder, elbow, wrist, and index-fingertip positions | `selection_id` + `time_relative_s` |
| `data/tracking_P029.csv.gz` | 48,807 | Shoulder, elbow, wrist, and index-fingertip positions | `selection_id` + `time_relative_s` |
| `data/events.csv` | 25,349 | Target activation and touch events | `selection_id` + `event_type` for activation, `selection_id` + `touch_ordinal` for touches |
| `data/ring_measures.csv` | 1,386 | Three muscle Dimitrov ratios and Borg CR10 | `participant_id` + `ring_order` |
| `data/baseline.csv` | 528 | Personal muscle and movement-direction references | `participant_id` + `muscle` + `selection_ordinal` |

### Record linkage

The event and tracking tables share a `selection_id` and a time origin at target activation. Each selection can contain multiple events and multiple tracking frames. The identifier has the format `P{participant_id}_R{ring_order}_S{selection_ordinal}`, with the participant and ring numbers padded to three digits.

For linkage, parse the three numeric components from `selection_id` in the event and tracking tables. The participant and ring identifiers link each selection to one record in `ring_measures.csv`. The participant identifier and direction position (`selection_ordinal`) link it to one reference per muscle in `baseline.csv`.

Selections are ordered by `participant_id`, `ring_order`, and `selection_ordinal`. Rows in `data/tracking_*.csv.gz` and `data/events.csv` follow this same selection order, sorted by ascending time within each selection.

## Data dictionary

### Identifiers and task conditions

- `selection_id` — Identifier shared by all events and frames in a selection.
- `participant_id` — Numeric participant study code.
- `ring_order` — Ring sequence position across the session, 1–63.
- `block` — Block number, 1–7.
- `within_block_position` — Ring position within a block, 1–9.
- `selection_ordinal` — Direction position within a ring, 1–8.
- `A_deg`, `W_deg` — Nominal movement amplitude and target width, in degrees.

### Tracking (`data/tracking_*.csv.gz`)

Tracking is recorded at a nominal rate of 90 Hz. Spatial coordinates and distances are in metres, with the world y axis pointing upward.

- `time_relative_s` — Time in seconds relative to target activation in the current selection (`0` at target activation).
- `shoulder_x/y/z`, `elbow_x/y/z`, `wrist_x/y/z`, `index_tip_x/y/z` — World-coordinate positions of each joint and the index fingertip, in metres.
- `cursor_plane_u/v` — Fingertip coordinates in the interaction plane, in metres.
- `cursor_plane_signed_distance` — Signed fingertip-to-plane distance, in metres.
- `tracking_valid` — Recorded tracking status (`1` for valid tracking, `0` for unavailable tracking).

### Events (`data/events.csv`)

`time_relative_s` gives the event time in seconds from target activation. The table holds 10,907 activation events and 14,442 touch events, including 10,907 successful acquisitions. On activation rows, `is_first_touch` and `is_success` are `0`, and touch-specific fields are empty.

- `event_type` — Either `formal_target_activated` or `target_touch`.
- `touch_ordinal` — Position of the touch within a selection, starting at 1. This field is empty on activation rows.
- `is_first_touch` — Indicator marking the first touch of a selection.
- `is_error` — Touch outcome (`1` for an unsuccessful touch, `0` for a successful touch).
- `is_success` — Indicator where `1` marks successful target acquisition.
- `touch_world_x/y/z`, `touch_plane_u/v` — Touch positions in world coordinates and in the interaction plane, in metres.
- `contacted_target_id` — Recorded identifier of the contacted target.
- `target_center_u/v`, `start_center_u/v` — Destination and starting target centres in the task plane in metres. These fields are empty on touch rows.

### Fatigue and ring measures (`data/ring_measures.csv`)

- `dimitrov_TB_ratio`, `dimitrov_AD_ratio`, `dimitrov_ECR_ratio` — Dimensionless baseline-relative Dimitrov ratios with a reference level of 1 for triceps brachii (TB, 1,309 available rings), anterior deltoid (AD, 1,332 available rings), and extensor carpi radialis (ECR, 1,333 available rings).
- `borg_cr10` — Borg CR10 rating recorded after the ring on the 0–10 scale (available for all 1,386 rings).
- `valid_selections` — Number of retained selections in that ring.

### Direction references (`data/baseline.csv`)

Each participant has eight direction references per muscle (528 rows total). For each muscle, the ring-level Dimitrov ratio is the geometric mean of the eight direction-specific ratios to baseline.

- `muscle` — Muscle code (`TB`, `AD`, or `ECR`).
- `direction_degrees` — Movement direction in degrees.
- `reference_fi` — Dimitrov reference value in Hz⁻⁶.
- `reference_log_fi` — Natural logarithm of `reference_fi`.
- `baseline_repeats` — Number of baseline repetitions associated with that reference.

## Running the analysis scripts

`01_fatigue.R` reads the ring measures directly. `02_performance.R` and `03_motor.R` call `prepare_metrics.py` to calculate performance and movement measures from the events and tracking frames.

The analysis requires Python, R, the R packages `cmdstanr` and `posterior`, CmdStan, and a C++ compiler. Run the following commands from the repository root.

```sh
python -m pip install -r requirements.txt
Rscript 01_fatigue.R
Rscript 02_performance.R
Rscript 03_motor.R
```

The scripts use `python` by default. Set `PYTHON` to select a different executable. Outputs are written to `results/`.
