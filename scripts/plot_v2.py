"""Plot V2 Track 2 verification & quench-front results against Yamanouchi (1968) Eq. (8).
Usage: make quench && ./build/reflood_quench && python3 scripts/plot_v2.py"""
import csv
import math
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read_csv(path):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    return {k: [float(r[k]) for r in rows] for k in rows[0]}


def eq8_speed(phi, h_fb, k=23.26, rho=8100.0, cp=502.416, delta=1.0e-3):
    return math.sqrt(h_fb * k / delta) / (rho * cp * math.sqrt(phi * (phi + 1.0)))


os.makedirs("docs/figures", exist_ok=True)

fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8))

# Panel (a): Front position (xf - x_seed) vs time for the 3 demonstration runs
ax = axes[0]
cases = [
    ("results/v2_quench_case1_front.csv", r"Case 1: $300^\circ\mathrm{C},\,G_H=6$", "C0"),
    ("results/v2_quench_case2_front.csv", r"Case 2: $500^\circ\mathrm{C},\,G_H=6$", "C1"),
    ("results/v2_quench_case3_front.csv", r"Case 3: $500^\circ\mathrm{C},\,G_H=24$", "C2"),
]
for path, label, col in cases:
    d = read_csv(path)
    t = d["t_s"]
    dxf_mm = [(xf - xs) * 1e3 for xf, xs in zip(d["xf_m"], d["xseed_m"])]
    dxf_eq8_mm = [u * ti * 1e3 for u, ti in zip(d["u_eq8_mps"], t)]
    ax.plot(t, dxf_mm, "-", color=col, lw=2.0, label=label + " (num)")
    ax.plot(t, dxf_eq8_mm, "--", color=col, lw=1.2, alpha=0.85, label=label + r" ($u_{\mathrm{Eq.(8)}} t$)")

ax.set_xlabel("Time t [s]")
ax.set_ylabel(r"Front advance $x_f - x_{\mathrm{seed}}$ [mm]")
ax.set_title("(a) Quench-Front Trajectory vs Eq. (8) Slope")
ax.grid(True, alpha=0.3)
ax.legend(fontsize=7.5, loc="upper left")

# Panel (b): Axial temperature profiles at 5 times for Case 2
ax = axes[1]
prof = read_csv("results/v2_quench_case2_profiles.csv")
snap_ids = sorted(set(int(round(s)) for s in prof["snap_id"]))
for idx, sid in enumerate(snap_ids):
    mask = [int(round(s)) == sid for s in prof["snap_id"]]
    xs_mm = [x * 1e3 for x, m in zip(prof["x_m"], mask) if m]
    ts_c = [tc for tc, m in zip(prof["T_C"], mask) if m]
    tval = next(tv for tv, m in zip(prof["t_s"], mask) if m)
    ax.plot(xs_mm, ts_c, lw=1.7, label=f"t = {tval:.2f} s")

ax.axhline(150.0, color="k", ls=":", lw=1.0, label=r"$T_0 = 150^\circ\mathrm{C}$ switch")
ax.set_xlabel("Axial coordinate x [mm]")
ax.set_ylabel(r"Wall temperature $T$ [$^\circ\mathrm{C}$]")
ax.set_title(r"(b) Case 2 Profiles ($500^\circ\mathrm{C},\,G_H=6\,\mathrm{kg/hr}$)")
ax.grid(True, alpha=0.3)
ax.legend(fontsize=8, loc="lower right")

# Panel (c): Computed vs Yamanouchi Eq. (8) speed across the 13-case grid
ax = axes[2]
grid = read_csv("results/v2_quench_velocity_grid.csv")
gh_styles = [
    (60.0, "o", "C2", r"$G_H=60$ (Bi=54.2)"),
    (10.0, "s", "C1", r"$G_H=10$ (Bi=22.1)"),
    (1.8,  "^", "C0", r"$G_H=1.8$ (Bi=9.4)"),
    (0.0,  "D", "C3", r"Low-Bi=0.05 ($\Phi=3$)"),
]
phi_curve = [1.8 + 0.2 * i for i in range(29)]
for gh_val, marker, col, lbl in gh_styles:
    idxs = [i for i, g in enumerate(grid["G_H_kghr"]) if abs(g - gh_val) < 1e-9]
    phis = [grid["Phi"][i] for i in idxs]
    u_nums = [grid["u_num_mps"][i] * 1e3 for i in idxs]
    ax.plot(phis, u_nums, marker, color=col, ms=6, label=lbl + " (num)")
    if gh_val > 0.0:
        h_fb = 1.6282e5 * math.sqrt(gh_val)
        u_curve = [eq8_speed(p, h_fb) * 1e3 for p in phi_curve]
        ax.plot(phi_curve, u_curve, "-", color=col, lw=1.2, alpha=0.8)
    else:
        u_an_13 = grid["u_eq8_mps"][idxs[0]] * 1e3
        ax.plot([grid["Phi"][idxs[0]]], [u_an_13], "+", color="k", ms=8, label="Low-Bi Eq. (8)")

max_err_pct = max(grid["rel_err"]) * 100.0
ax.set_yscale("log")
ax.set_ylim(0.22, 35.0)
ax.set_xlabel(r"Superheat ratio $\Phi = (T_\infty - T_0)/(T_0 - T_{\mathrm{sat}})$")
ax.set_ylabel("Quench speed u [mm/s]")
ax.set_title(f"(c) 13-Case Grid vs Eq. (8) (max err = {max_err_pct:.2f}%)")
ax.grid(True, which="both", alpha=0.3)
ax.legend(fontsize=7.3, loc="upper right")

fig.suptitle(
    "V2 Track 2: Quench-Front Verification vs Yamanouchi (1968) Eq. (8) Only (No Experimental Data Comparison)",
    fontsize=11.5,
    fontweight="bold",
)
fig.tight_layout(rect=[0, 0, 1, 0.94])
out_path = "docs/figures/v2_quench_front.png"
fig.savefig(out_path, dpi=150)
print(f"saved {out_path} (max grid err = {max_err_pct:.3f}%)")
