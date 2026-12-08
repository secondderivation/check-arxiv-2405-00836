"""C1-C5 for arXiv:2405.00836 (standard library + sympy for the Appendix A derivation)."""
import hashlib, json, math, os
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
PV = json.load(open(os.path.join(HERE, "..", "paper_values.json")))
S = PV["sec21"]; res = {}
def within(x, printed, half): return abs(x - printed) < half
# ---- C1 ----
kB = 8.617333e-5; Tnu = (4 / 11) ** (1 / 3) * 2.7255 * kB  # eV
cnu50 = 3 * Tnu / 0.050
k0 = lambda m: math.sqrt(1.5) / 2997.92458 / (3 * Tnu / m)  # h/Mpc at z = 0
onu = 0.058 / 93.14; fnu = onu / PV["table1"]["phys"]["omm"]
E = lambda z: math.sqrt(0.3 * (1 + z) ** 3 + 0.7)
res["C1"] = {"T_nu_eV": Tnu, "c_nu_50meV_z0": cnu50, "c_nu_matches_1.0e-2": within(cnu50, 1.0e-2, 0.05e-2),
             "z_where_c_nu_is_1_for_50meV": 1 / cnu50 - 1, "z_nu_order_100": abs(math.log10(1 / cnu50) - 2) <= 0.5,
             "k_fs_z0_heaviest_50meV": k0(0.050), "k_fs_z0_m_equals_sum_58meV": k0(0.058),
             "k_fs_matches_0.04_heaviest": within(k0(0.050), 0.04, 0.005), "k_fs_matches_0.04_sum": within(k0(0.058), 0.04, 0.005),
             "k_fs_z_scaling_exact_over_printed": {str(z): (E(z) / (1 + z) ** 2) / (1 / (1 + z)) for z in (1, 2, 10)},
             "omega_nu_h2": onu, "omega_nu_matches_6e-4": within(onu, 6e-4, 0.5e-4), "f_nu": fnu, "f_nu_matches_4e-3": within(fnu, 4e-3, 0.5e-3)}
# ---- C2 ----
f, al = sp.symbols("f alpha")
# Appendix A: delta_cb'' + 4/(3t) delta_cb' = 2/(3t^2) (1-f) delta_cb (delta_nu ~ 0 below k_fs); delta ~ t^alpha
roots = sp.solve(sp.Eq(al * (al - 1) + sp.Rational(4, 3) * al - sp.Rational(2, 3) * (1 - f), 0), al)
grow = [r for r in roots if sp.limit(r, f, 0) == sp.Rational(2, 3)][0]
slope = sp.series(grow, f, 0, 2).removeO()
pa = sp.simplify(2 * slope * sp.Rational(3, 2))  # P ~ delta^2, a ~ t^(2/3): exponent in a
res["C2"] = {"growth_exponent_first_order_in_t": str(sp.expand(slope)), "P_exponent_in_a": str(sp.expand(pa)),
             "matches_minus_6f_over_5_log": sp.simplify(sp.expand(pa) - (2 - sp.Rational(6, 5) * f)) == 0,
             "clustering_fraction_term": str(sp.expand(sp.series((1 - f) ** 2, f, 0, 2).removeO()))}
sup = {}
for fv_name, fv in (("f_4e-3", 4e-3), ("f_C1", fnu)):
    for lg_name, lg in (("ln", math.log), ("log10", math.log10)):
        sup[f"{fv_name}_{lg_name}"] = 2 * fv + 1.2 * fv * lg(101 / 2)
res["C2"]["suppression_z1"] = sup
res["C2"]["matches_0.02"] = {k: within(v, 0.02, 0.005) for k, v in sup.items()}
res["C2"]["lensing_from_omega_m_1.7pct"] = 1 - (1 - S["omega_m_reduction"]) ** 2
res["C2"]["omega_m_precision_for_2sigma"] = S["omega_m_reduction"] / 2
# ---- C3 ----
T = PV["table1"]; c3 = {}
for k, col in T.items():
    s8 = col["sigma8"] * math.sqrt(col["omm"] / (col["H0"] / 100) ** 2 / 0.3)
    c3[k] = {"omb_plus_omc": round(col["omb"] + col["omc"], 6), "implied_omega_nu": round(col["omm"] - col["omb"] - col["omc"], 6),
             "implied_sum_eV": round((col["omm"] - col["omb"] - col["omc"]) * 93.14, 4),
             "S8_recomputed": round(s8, 5), "S8_printed": col["S8"][0], "S8_match": abs(s8 - col["S8"][0]) <= col["S8"][1] / 5}
d = T["phys"]["S8"][0] - T["tfree"]["S8"][0]
c3["S8_shift_in_col1_sigma"] = d / T["phys"]["S8"][1]
c3["S8_shift_in_quadrature_sigma"] = d / math.hypot(T["phys"]["S8"][1], T["tfree"]["S8"][1])
c3["S8_error_ratio"] = T["tfree"]["S8"][1] / T["phys"]["S8"][1]
c3["bound_ratio_tpos_over_phys"] = T["tpos"]["mnu_95"] / T["phys"]["mnu_95"]
c3["shift_matches_1.5"] = within(c3["S8_shift_in_col1_sigma"], 1.5, 0.05)
c3["error_increase_matches_40pct"] = abs((c3["S8_error_ratio"] - 1) - 0.40) <= 0.05
res["C3"] = c3
# ---- C4 ----
def conf(z): return {"z": z, "p_one_sided": math.erfc(z / math.sqrt(2)) / 2, "p_two_sided": math.erfc(z / math.sqrt(2)),
                     "conf_one_sided": 1 - math.erfc(z / math.sqrt(2)) / 2, "conf_two_sided": 1 - math.erfc(z / math.sqrt(2))}
m, up, dn = T["tfree"]["mnu"]
readings = {"G_mean_up": (m, up), "G_bf": (PV["abstract"]["mnu_meV"] / 1000, PV["abstract"]["err_meV"] / 1000), "G_sym": (m, (up + dn) / 2)}
c4 = {r: conf((0.058 - c) / s) for r, (c, s) in readings.items()}
c4["any_reading_reaches_3sigma"] = any(v["z"] >= 2.95 for v in c4.values() if isinstance(v, dict))
c4["any_reading_reaches_99pct_one_sided"] = any(v["conf_one_sided"] >= 0.99 for v in c4.values() if isinstance(v, dict))
c4["any_reading_reaches_99pct_two_sided"] = any(v["conf_two_sided"] >= 0.99 for v in c4.values() if isinstance(v, dict))
res["C4"] = c4
# ---- C5 ----
t = PV["tau"]; c5 = {}
for name, dt in (("linear", t["As_increase"] / 2), ("exact", math.log(1 + t["As_increase"]) / 2)):
    tt = t["planck18"][0] + dt
    c5[name] = {"delta_tau": dt, "tau_true": tt, "nsig_planck18": (tt - t["planck18"][0]) / t["planck18"][1],
                "nsig_alt_from_tau_true": [(tt - a[0]) / a[1] for a in t["alt"]]}
c5["printed_tau_true_0.098_nsig_alt"] = [(0.098 - a[0]) / a[1] for a in t["alt"]]
c5["tau_0_to_58"] = {"linear": t["planck18"][0] + t["As_increase_0_to_58"] / 2, "exact": t["planck18"][0] + math.log(1 + t["As_increase_0_to_58"]) / 2}
c5["nsig_0_to_58_from_printed_0.066"] = (0.066 - t["planck18"][0]) / t["planck18"][1]
c5["nsig_0_to_58_from_linear"] = (c5["tau_0_to_58"]["linear"] - t["planck18"][0]) / t["planck18"][1]
c5["As_scaled_2.5pct_per_58meV"] = {"from_-160": 0.025 * (0.058 + 0.160) / 0.058, "from_-156": 0.025 * (0.058 + 0.156) / 0.058}
res["C5"] = c5
res["_script_sha256"] = hashlib.sha256(open(__file__, "rb").read()).hexdigest()
json.dump(res, open(os.path.join(HERE, "out", "c1_c5_numbers.json"), "w"), indent=1)
print(res["C2"]["matches_minus_6f_over_5_log"], c4["any_reading_reaches_3sigma"], c4["G_bf"]["z"])
