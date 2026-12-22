"""Calculate Ring measures from the selection events and tracking coordinates."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator
from scipy.signal import butter, sosfiltfilt

ROOT = Path(__file__).resolve().parent / "data"
FS = 90
JOINTS = [f"{joint}_{axis}" for joint in ("shoulder", "elbow", "wrist") for axis in "xyz"]


def segments(frame, columns, order, cutoff):
    frame = frame.loc[frame.tracking_valid.eq(1)].dropna(subset=columns)
    time = frame.time_relative_s.to_numpy()
    coordinates = frame[columns].to_numpy()
    result = []
    for indices in np.split(np.arange(len(time)), np.flatnonzero(np.diff(time) > .050) + 1):
        if len(indices) < 4:
            continue
        t = time[indices]
        grid = t[0] + np.arange(int(np.floor((t[-1] - t[0]) * FS)) + 1) / FS
        if len(grid) < 5:
            continue
        x = PchipInterpolator(t, coordinates[indices], axis=0)(grid)
        sos = butter(order, cutoff, fs=FS, output="sos")
        x = sosfiltfilt(sos, x, axis=0, padtype="odd", padlen=min(3 * (2 * len(sos) + 1), len(grid) - 1))
        valid = np.ones(len(grid), dtype=bool)
        for left, right in zip(t[:-1][np.diff(t) > .040], t[1:][np.diff(t) > .040]):
            valid &= ~((grid > left) & (grid < right))
        v = np.gradient(x, 1 / FS, axis=0)
        a = np.gradient(v, 1 / FS, axis=0)
        j = np.gradient(a, 1 / FS, axis=0)
        result.append((grid, x, v, a, j, valid))
    return result


def motor_measures(frame, first_touch, target, start):
    he = ef = vp = correction = np.nan
    for t, x, *_ in segments(frame, JOINTS, 4, 8):
        if t[0] - 1 / FS <= first_touch <= t[-1] + 1 / FS:
            shoulder, elbow, wrist = np.array([np.interp(first_touch, t, x[:, k]) for k in range(9)]).reshape(3, 3)
            arm, forearm = elbow - shoulder, wrist - elbow
            if min(np.linalg.norm(arm), np.linalg.norm(forearm)) > .05:
                he = arm[1] / np.linalg.norm(arm)
                ef = np.degrees(np.arccos(np.clip(arm @ forearm / (np.linalg.norm(arm) * np.linalg.norm(forearm)), -1, 1)))
            break
    for t, x, v, a, j, valid in segments(frame, ["cursor_plane_u", "cursor_plane_v"], 2, 7):
        if t[0] > 1 / FS or t[-1] + 1 / FS < first_touch:
            continue
        keep = t <= first_touch
        t, x, v, a, j, valid = [z[keep] for z in (t, x, v, a, j, valid)]
        if len(t) < 15:
            continue
        direction = (target - start) / np.linalg.norm(target - start)
        moving = v @ direction >= .05
        onsets = np.flatnonzero(np.convolve(moving.astype(int), np.ones(5), "valid") == 5)
        if moving[0] or len(onsets) == 0:
            continue
        onset = onsets[0]
        if not valid[onset - 1:onset + 5].all():
            continue
        direction = target - x[onset]
        if np.linalg.norm(direction) <= .01:
            continue
        direction /= np.linalg.norm(direction)
        velocity, acceleration, jerk = [z @ direction for z in (v, a, j)]
        anchor = onset + np.argmin(acceleration[onset:])
        end, found = len(t) - 1, False
        for k in range(anchor + 1, len(t) - 4):
            if not valid[k - 1:k + 5].all():
                continue
            for signal, sign in ((velocity, -1), (acceleration, 1), (jerk, -1)):
                if signal[k - 1] * sign < 0 <= signal[k] * sign and (signal[k:k + 5] * sign >= 0).all():
                    end, found = k, True
                    break
            if found:
                break
        if valid[anchor:end + 1].all():
            vp = 1000 * velocity[onset:end + 1].max()
            correction = int(found)
        break
    return he, ef, vp, correction


def main():
    rings = pd.read_csv(ROOT / "ring_measures.csv")
    events = pd.read_csv(ROOT / "events.csv")
    tracking_files = (
        "tracking_P004.csv.gz",
        "tracking_P006.csv.gz",
        "tracking_P008.csv.gz",
        "tracking_P009.csv.gz",
        "tracking_P010.csv.gz",
        "tracking_P011.csv.gz",
        "tracking_P012.csv.gz",
        "tracking_P013.csv.gz",
        "tracking_P014.csv.gz",
        "tracking_P015.csv.gz",
        "tracking_P016.csv.gz",
        "tracking_P017.csv.gz",
        "tracking_P018.csv.gz",
        "tracking_P019.csv.gz",
        "tracking_P020.csv.gz",
        "tracking_P021.csv.gz",
        "tracking_P022.csv.gz",
        "tracking_P023.csv.gz",
        "tracking_P024.csv.gz",
        "tracking_P026.csv.gz",
        "tracking_P027.csv.gz",
        "tracking_P029.csv.gz",
    )
    tracking = pd.concat(
        (pd.read_csv(ROOT / name) for name in tracking_files),
        ignore_index=True,
    )
    activations = events.loc[events.event_type.eq("formal_target_activated")].set_index("selection_id")
    first = events.loc[events.is_first_touch.eq(1)].set_index("selection_id")
    success = events.loc[events.is_success.eq(1)].set_index("selection_id")
    rows = []
    for selection, frame in tracking.groupby("selection_id", sort=False):
        activation, touch = activations.loc[selection], first.loc[selection]
        target = activation[["target_center_u", "target_center_v"]].to_numpy(dtype=float)
        start = activation[["start_center_u", "start_center_v"]].to_numpy(dtype=float)
        axis = (target - start) / np.linalg.norm(target - start)
        error = 1000 * (touch[["touch_plane_u", "touch_plane_v"]].to_numpy(dtype=float) - target)
        tf, ts = float(touch.time_relative_s), float(success.loc[selection, "time_relative_s"])
        he, ef, vp, correction = motor_measures(frame, tf, target, start)
        participant, ring, _ = selection.split("_")
        rows.append(dict(participant_id=int(participant[1:]), ring_order=int(ring[1:]),
                         T_selection=1000 * ts, T_first=1000 * tf,
                         T_recovery=1000 * (ts - tf) * touch.is_error,
                         failure=touch.is_error, MAE_xy=np.linalg.norm(error),
                         axial=error @ axis, transverse=error @ np.array([-axis[1], axis[0]]),
                         HE=he, EF=ef, VP=vp, correction=correction))
    trials = pd.DataFrame(rows)
    group = trials.groupby(["participant_id", "ring_order"])
    means = group[["T_selection", "T_first", "T_recovery", "MAE_xy", "HE", "EF", "VP"]].mean()
    means["n"] = group.size()
    means["failure_count"] = group.failure.sum().astype(int)
    means["P_failure"] = means.failure_count / means.n
    means["sigma_xy"] = np.sqrt(group.axial.var(ddof=1) + group.transverse.var(ddof=1))
    means["correction_count"] = group.correction.sum().astype(int)
    means["correction_trials"] = group.correction.count()
    means["P_correction"] = means.correction_count / means.correction_trials
    rings.merge(means.reset_index(), on=["participant_id", "ring_order"]).to_csv(sys.stdout, index=False)


if __name__ == "__main__":
    main()
