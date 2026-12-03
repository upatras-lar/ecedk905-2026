#!/usr/bin/env python3
"""Regenerate the optional strong-actuator linear-MPC swing-up figure and GIFs."""

from __future__ import annotations

import math
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "gui"))

import pendulum_gui as pg
import sim_backend as sb

OUT = Path(__file__).resolve().parents[1] / "images"
RUNS = [
    (24.6e-3, "24.6 mN·m (3 V, rig limit)", pg.C_TH),
    (40.5e-3, "40.5 mN·m (0.76 G)", pg.C_OM),
    (45.0e-3, "45 mN·m (0.85 G)", pg.C_TAU),
    (52.96e-3, "53.0 mN·m (1.00 G)", pg.C_PH),
]
THRESHOLD_MN = np.array([24.6, 32.0, 36.0, 38.0, 40.0, 40.5, 41.0, 42.0, 45.0, 48.0, 53.0, 60.0])


def config_for(tau_max: float, duration: float = 12.0) -> dict:
    cfg = sb.default_config()
    cfg.update(
        controller="mpc",
        equilibrium="upright",
        swing_up=False,
        mpc_model="linear",
        mpc_horizon=6,
        mpc_sweeps=4,
        mpc_torque_fraction=1.0,
        theta0=0.0,
        omega0=0.0,
        duration=duration,
        noise=0.0,
        torque_limit=tau_max,
        voltage_limit=tau_max / cfg["torque_constant"],
    )
    return cfg


def run(tau_max: float, duration: float = 12.0) -> sb.Result:
    return sb.simulate(config_for(tau_max, duration), log=lambda *args: None)


def angle_error_deg(res: sb.Result) -> np.ndarray:
    return np.degrees(sb.wrap(res.theta_plant - math.pi))


def make_png() -> None:
    results = [(tau, label, color, run(tau)) for tau, label, color in RUNS]
    model = sb.PendulumModel(
        results[0][3].cfg["rod_mass"],
        results[0][3].cfg["point_mass"],
        results[0][3].cfg["length"],
        results[0][3].cfg["viscous"],
        results[0][3].cfg["coulomb"],
        results[0][3].cfg["gravity"],
    )
    fig, axes = plt.subplots(3, 1, figsize=(8.2, 7.6), sharex=False)
    ax_angle, ax_torque, ax_threshold = axes

    for tau, label, color, res in results:
        ax_angle.plot(res.t, angle_error_deg(res), color=color, lw=1.6, label=label)
        ax_torque.plot(res.t, res.tau_motor * 1e3, color=color, lw=1.1, label=label)
    ax_angle.axhline(0.0, color=pg.C_REF, ls=":", lw=1.0)
    ax_angle.set_ylabel("angle error to top (deg)")
    ax_angle.set_xlabel("time (s)")
    ax_angle.set_ylim(-190.0, 20.0)
    ax_angle.grid(alpha=0.25)
    ax_angle.legend(loc="lower right", fontsize=8, framealpha=0.95)

    ax_torque.axhline(0.0, color=pg.C_REF, ls=":", lw=1.0)
    ax_torque.axhline(24.6, color=pg.C_REF, ls="--", lw=1.0)
    ax_torque.axhline(-24.6, color=pg.C_REF, ls="--", lw=1.0)
    ax_torque.set_ylabel("motor torque (mN·m)")
    ax_torque.set_xlabel("time (s)")
    ax_torque.grid(alpha=0.25)
    ax_torque.legend(loc="upper right", fontsize=8, framealpha=0.95)

    taus_mn = THRESHOLD_MN
    errors_deg = []
    for tau_mn in taus_mn:
        errors_deg.append(np.degrees(run(tau_mn * 1e-3).metrics["worst_error"]))
    ax_threshold.plot(taus_mn, errors_deg, "o-", color=pg.C_TAU, lw=1.3, ms=4)
    ax_threshold.axvline(41.0, color=pg.C_REF, ls="--", lw=1.0, label="capture threshold ≈ 41 mN·m")
    ax_threshold.axvline(model.G * 1e3, color=pg.C_TH, ls=":", lw=1.2, label="G = 53.0 mN·m")
    ax_threshold.set_xlabel("torque limit (mN·m)")
    ax_threshold.set_ylabel("worst error in last 3 s (deg)")
    ax_threshold.set_ylim(-5.0, 190.0)
    ax_threshold.grid(alpha=0.25)
    ax_threshold.legend(loc="upper right", fontsize=8, framealpha=0.95)

    fig.suptitle("Linear MPC only, from rest at the bottom: stronger simulated actuator", fontsize=11)
    fig.tight_layout()
    fig.savefig(OUT / "mpc_swingup_strong_actuator.png", dpi=160)
    plt.close(fig)


def make_gifs() -> None:
    res = run(45.0e-3, duration=10.0)
    pg.save_animation_gif(str(OUT / "mpc_swingup_strong_actuator.gif"), res, fps=25, max_frames=500)
    pg.save_animation_gif(
        str(OUT / "mpc_swingup_strong_actuator_slow.gif"),
        res,
        fps=25,
        max_frames=500,
        speed=0.5,
    )


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    make_png()
    make_gifs()


if __name__ == "__main__":
    main()
