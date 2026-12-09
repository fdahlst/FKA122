#!/usr/bin/env python3
"""Plot Task 3 Brownian motion trajectories (position and velocity vs. time).

Reads matching `positions_<tag>.csv` and `velocities_<tag>.csv` files from
`data/task3/` and saves plots in `plots/task3/`, formatted after Fig. 2 of
Li et al., Science 328, 1673 (2010).

Simulation units in `src/main.c`:
    - time:     ms
    - position: um  (converted to nm for plotting: 1 um = 1000 nm)
    - velocity: um/ms = mm/s
"""

from pathlib import Path
import re
import numpy as np
import matplotlib.pyplot as plt


DATA_DIR = Path("data/task3")
PLOT_DIR = Path("plots/task3")

CASE_LABELS = {
    "low": r"Low pressure ($\tau = 147.3\ \mu\mathrm{s}$)",
    "high": r"High pressure ($\tau = 48.5\ \mu\mathrm{s}$)",
}

DT_BY_CODE = {
    "5": 0.005,  # ms
    "1": 0.001,  # ms
}


def parse_tag(tag: str, n_points: int) -> tuple[str | None, str | None, float]:
    """Infer (case_name, dt_code, dt_ms) from a filename tag like 'low_5'."""
    match = re.fullmatch(r"(low|high)_(\d+)", tag.lower())
    if match:
        case_name, dt_code = match.groups()
        dt_ms = DT_BY_CODE.get(dt_code, 1.0 / n_points)
        return case_name, dt_code, dt_ms
    return None, None, 1.0 / n_points


def load_pair(pos_path: Path, vel_path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Load a position/velocity CSV pair and build the time array in ms."""
    pos_um = np.loadtxt(pos_path, delimiter=",")
    vel_mm_s = np.loadtxt(vel_path, delimiter=",")
    if pos_um.shape != vel_mm_s.shape:
        raise ValueError(
            f"Length mismatch between {pos_path.name} ({pos_um.shape}) "
            f"and {vel_path.name} ({vel_mm_s.shape})"
        )
    tag = pos_path.stem.removeprefix("positions_")
    _, _, dt_ms = parse_tag(tag, len(pos_um))
    time_ms = np.arange(len(pos_um)) * dt_ms
    pos_nm = pos_um * 1e3  # 1 um = 1000 nm
    return time_ms, pos_nm, vel_mm_s, dt_ms


def plot_single_trajectory(
    tag: str,
    time_ms: np.ndarray,
    pos_nm: np.ndarray,
    vel_mm_s: np.ndarray,
    dt_ms: float,
    out_path: Path,
) -> None:
    """Create a stacked position & velocity plot for one trajectory."""
    case_name, _, _ = parse_tag(tag, len(time_ms))
    case_title = CASE_LABELS.get(case_name, tag)

    fig, (ax_x, ax_v) = plt.subplots(2, 1, figsize=(8, 5.5), sharex=True)

    ax_x.plot(time_ms, pos_nm, color="tab:blue", linewidth=1.0)
    ax_x.set_ylabel("Position (nm)")
    ax_x.set_title(f"{case_title}, $\\Delta t = {dt_ms:g}\\ \\mathrm{{ms}}$")
    ax_x.grid(True, alpha=0.3)

    ax_v.plot(time_ms, vel_mm_s, color="tab:red", linewidth=1.0)
    ax_v.set_xlabel("Time (ms)")
    ax_v.set_ylabel("Velocity (mm/s)")
    ax_v.grid(True, alpha=0.3)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def plot_fig2_comparison(
    dt_code: str,
    high_data: tuple[np.ndarray, np.ndarray, np.ndarray, float],
    low_data: tuple[np.ndarray, np.ndarray, np.ndarray, float],
    out_path: Path,
) -> None:
    """Create a 2x2 comparison figure following Fig. 2 of Li et al. (2010)."""
    t_h, x_h, v_h, dt_ms = high_data
    t_l, x_l, v_l, _ = low_data

    fig, axes = plt.subplots(2, 2, figsize=(11, 6), sharex="col", sharey="row")

    # Top row: positions (A: High pressure, B: Low pressure)
    axes[0, 0].plot(t_h, x_h, color="tab:blue", linewidth=0.9)
    axes[0, 0].set_title(f"A: {CASE_LABELS['high']}")
    axes[0, 0].set_ylabel("Position (nm)")
    axes[0, 0].grid(True, alpha=0.3)

    axes[0, 1].plot(t_l, x_l, color="tab:blue", linewidth=0.9)
    axes[0, 1].set_title(f"B: {CASE_LABELS['low']}")
    axes[0, 1].grid(True, alpha=0.3)

    # Bottom row: velocities (C: High pressure, D: Low pressure)
    axes[1, 0].plot(t_h, v_h, color="tab:red", linewidth=0.9)
    axes[1, 0].set_title("C: Instantaneous velocity (High)")
    axes[1, 0].set_xlabel("Time (ms)")
    axes[1, 0].set_ylabel("Velocity (mm/s)")
    axes[1, 0].grid(True, alpha=0.3)

    axes[1, 1].plot(t_l, v_l, color="tab:red", linewidth=0.9)
    axes[1, 1].set_title("D: Instantaneous velocity (Low)")
    axes[1, 1].set_xlabel("Time (ms)")
    axes[1, 1].grid(True, alpha=0.3)

    fig.suptitle(f"Brownian Motion Trajectories ($\\Delta t = {dt_ms:g}\\ \\mathrm{{ms}}$)")
    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def main() -> None:
    PLOT_DIR.mkdir(parents=True, exist_ok=True)

    pos_files = sorted(DATA_DIR.glob("positions_*.csv"))
    if not pos_files:
        raise FileNotFoundError(f"No 'positions_*.csv' files found in {DATA_DIR}")

    grouped: dict[str, dict[str, tuple[np.ndarray, np.ndarray, np.ndarray, float]]] = {}

    for pos_path in pos_files:
        tag = pos_path.stem.removeprefix("positions_")
        vel_path = DATA_DIR / f"velocities_{tag}.csv"
        if not vel_path.exists():
            print(f"Skipping {pos_path.name}: matching {vel_path.name} not found.")
            continue

        data = load_pair(pos_path, vel_path)
        time_ms, pos_nm, vel_mm_s, dt_ms = data

        out_path = PLOT_DIR / f"trajectory_{tag}.png"
        plot_single_trajectory(tag, time_ms, pos_nm, vel_mm_s, dt_ms, out_path)
        print(f"Saved {out_path}")

        case_name, dt_code, _ = parse_tag(tag, len(time_ms))
        if case_name and dt_code:
            grouped.setdefault(dt_code, {})[case_name] = data

    for dt_code, cases in sorted(grouped.items()):
        if "high" in cases and "low" in cases:
            out_path = PLOT_DIR / f"fig2_dt_{dt_code}.png"
            plot_fig2_comparison(dt_code, cases["high"], cases["low"], out_path)
            print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
