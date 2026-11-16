"""Analytic S1 planning calculation; no simulation evaluation data are used.

Computes deterministic risk-set-limit moments under the manuscript's
S1 model, applies the expressly assumed constant-drift Brownian formula,
and compares moment estimates from independent tuning pilots if present.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
from scipy.special import log_ndtr, ndtr

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = Path(__file__).with_name("brownian_check62.json")


def crossing_probability(h: float, d: float, information: float, alpha: float) -> float:
    if h <= 0 or information <= 0:
        return 0.0
    a = -math.log(alpha)
    m = h * d - h * h / 2
    scale = h * math.sqrt(information)
    reflected_log_term = 2 * m * a / (h * h) + log_ndtr((-m * information - a) / scale)
    return float(ndtr((m * information - a) / scale) + math.exp(reflected_log_term))


def censor_survival(t: float) -> float:
    # C = min(1 + Q, 8), Q geometric(.14) on {1,2,...}; isolated
    # calendar-boundary values do not affect the integrals.
    return 0.86 ** max(0, math.floor(t) - 1)


def moment_densities(t: float) -> tuple[float, float]:
    cure = 0.15
    hazard0 = 0.21
    hazard1 = hazard0 * 0.65
    surv0 = cure + (1 - cure) * math.exp(-hazard0 * t)
    surv1 = cure + (1 - cure) * math.exp(-hazard1 * t)
    risk0 = 0.5 * surv0 * censor_survival(t)
    risk1 = 0.5 * surv1 * censor_survival(t)
    event0 = 0.5 * (1 - cure) * hazard0 * math.exp(-hazard0 * t) * censor_survival(t)
    event1 = 0.5 * (1 - cure) * hazard1 * math.exp(-hazard1 * t) * censor_survival(t)
    treatment_fraction = risk1 / (risk0 + risk1)
    mean_score = event1 - treatment_fraction * (event0 + event1)
    information = treatment_fraction * (1 - treatment_fraction) * (event0 + event1)
    return mean_score, information


def main() -> None:
    mu = sum(quad(lambda t: moment_densities(t)[0], k, k + 1, epsabs=1e-12)[0] for k in range(8))
    variance = sum(quad(lambda t: moment_densities(t)[1], k, k + 1, epsabs=1e-12)[0] for k in range(8))
    drift = -mu / variance
    analytic_rows = []
    for alpha in (0.05, 0.025):
        for n in (100, 200, 500, 1000, 2000):
            info = n * variance
            optimum = minimize_scalar(
                lambda h: -crossing_probability(h, drift, info, alpha),
                bounds=(0.015, 1.25), method="bounded",
            )
            analytic_rows.append({
                "n": n, "alpha": alpha, "information": info, "drift": drift,
                "growth_h": drift,
                "growth_crossing": crossing_probability(drift, drift, info, alpha),
                "log_0_7_crossing": crossing_probability(-math.log(0.7), drift, info, alpha),
                "power_h": float(optimum.x), "power_crossing": float(-optimum.fun),
                "terminal_only_boundary_minimizer_h": math.sqrt(2 * -math.log(alpha) / info),
            })

    pilot_rows = []
    for n in (100, 200, 500, 1000, 2000):
        path = ROOT / "simulations" / "results" / f"pilot_S1_n{n}_exact.npz"
        if not path.exists():
            continue
        with np.load(path) as pilot:
            mean_u = pilot["annual_U"].mean(axis=0)
            mean_v = pilot["annual_V"].mean(axis=0)
            info = float(mean_v[-1])
            d = float(-mean_u[-1] / info)
            growth_index = int(np.argmax(pilot["terminal_loge"].mean(axis=0)))
            power_index = int(np.argmax((pilot["maximum_loge"] >= math.log(20)).mean(axis=0)))
            growth_h = float(-pilot["eta"][growth_index])
            power_h = float(-pilot["eta"][power_index])
            pilot_rows.append({
                "source": str(path), "n": n, "information": info, "drift": d,
                "cumulative_drift_by_year": (-mean_u / mean_v).tolist(),
                "growth_h": growth_h, "power_h": power_h,
                "brownian_growth_crossing": crossing_probability(growth_h, d, info, 0.05),
                "brownian_power_crossing": crossing_probability(power_h, d, info, 0.05),
                "note": "Pilot-selected quantities only; held-out evaluation belongs to empirical contributor.",
            })

    quadrature_checks = []
    for h, d, info, alpha in [(0.9, 0.38, 12.3, 0.05), (0.4, 0.38, 24.6, 0.05),
                              (0.35, 0.38, 61.7, 0.025), (0.5, 0, 100, 0.05)]:
        a = -math.log(alpha)
        m = h * d - h * h / 2
        integral = quad(
            lambda v: a / (h * math.sqrt(2 * math.pi * v**3))
            * math.exp(-(a - m * v)**2 / (2 * h * h * v)),
            0, info, epsabs=1e-12, epsrel=1e-12,
        )[0]
        closed = crossing_probability(h, d, info, alpha)
        quadrature_checks.append({"h": h, "d": d, "I": info, "alpha": alpha,
                                  "closed_form": closed, "density_integral": integral,
                                  "absolute_difference": abs(closed - integral)})

    output = {
        "interpretation": "Planning heuristic under constant score drift and Brownian functional approximation, not a finite-sample survival result.",
        "analytic_mean_U_per_subject": mu,
        "analytic_mean_V_per_subject": variance,
        "analytic_effective_drift": drift,
        "analytic_rows": analytic_rows,
        "independent_pilot_moment_comparison": pilot_rows,
        "formula_quadrature_checks": quadrature_checks,
    }
    OUTPUT.write_text(json.dumps(output, indent=2) + "\n")
    print(json.dumps({"output": str(OUTPUT), "analytic_rows": analytic_rows,
                      "max_formula_quadrature_error": max(x["absolute_difference"] for x in quadrature_checks)}, indent=2))


if __name__ == "__main__":
    main()
