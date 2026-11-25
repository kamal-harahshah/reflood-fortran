"""Plot V1 results: numerical vs analytical profiles and convergence.
Usage: python3 scripts/plot_v1.py   (run `make` and both V1 cases first)."""
import csv, math, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def read(path):
    with open(path) as f:
        r = csv.DictReader(f)
        rows = list(r)
    return {k: [float(x[k]) for x in rows] for k in rows[0]}

def root(n, bi):
    lo, hi = (n-1)*math.pi, (n-1)*math.pi + math.pi/2
    g = lambda z: z*math.sin(z) - bi*math.cos(z)
    for _ in range(200):
        mid = 0.5*(lo+hi)
        if g(lo)*g(mid) <= 0: hi = mid
        else: lo = mid
    return 0.5*(lo+hi)

def slab(x, fo, bi, nt=200):
    s = 0.0
    for n in range(1, nt+1):
        z = root(n, bi)
        s += 4*math.sin(z)/(2*z+math.sin(2*z))*math.exp(-z*z*fo)*math.cos(z*x)
    return s

os.makedirs("docs/figures", exist_ok=True)
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
p = read("results/v1_slab_bi1_profile.csv")
ax[0].plot(p["r_m"], p["T_K"], "o", ms=3, label="Fortran (CN, N=100)")
ax[0].plot(p["r_m"], [slab(x, 0.5, 1.0) for x in p["r_m"]], "-", label="analytical series")
ax[0].set(xlabel="x/L", ylabel="(T-Tinf)/(T0-Tinf)", title="Slab, Bi=1, Fo=0.5")
ax[0].legend()
c = read("results/v1_cyl_source_profile.csv")
R, k, h, Ti, q = 0.005, 3.0, 5000.0, 300.0, 3.0e8
ex = [Ti + q*R/(2*h) + q*(R*R-r*r)/(4*k) for r in c["r_m"]]
ax[1].plot([r*1e3 for r in c["r_m"]], c["T_K"], "o", ms=3, label="Fortran (BE, t=100 s)")
ax[1].plot([r*1e3 for r in c["r_m"]], ex, "-", label="analytical steady state")
ax[1].set(xlabel="r [mm]", ylabel="T [K]", title="Rod with generation")
ax[1].legend()
fig.tight_layout(); fig.savefig("docs/figures/v1_verification.png", dpi=130)
print("saved docs/figures/v1_verification.png")
