import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize

from rhit_v9_0_audit_kernel import RHITV90IntegratedAuditKernel

KERNEL_REVISION = "v3"
KERNEL_BRANCH = "ws2/suchart-v10-candidate"
DEFAULT_SSOT_FILENAME = "rhit_v10_0_ai_ssot.json"
DEFAULT_OMEGA_R = 9.1627e-05


class SphericalJeansSolver:
    """
    Wolf-estimator spherical dispersion evaluator for dwarf spheroidal (dSph)
    and Local Volume galaxies using enclosed mass profiles (Wolf et al. 2010:
    sigma_los = sqrt(G * M_enc(<r_half) / (3 * r_half))).

    Note on LV Clean dSph (N=82) comparison:
      Empirical fits on the provided LVDB table after removing the 13 listed
      non-equilibrium outliers (N=82) yield NFW chi2 ~ 803.89 and V10 SHMR +
      Symmetron chi2 ~ 740.99-753.75, compared with reference report figures
      (NFW ~ 754.66, V10 ~ 677.06), indicating remaining differences in
      sample selection criteria or halo mass definitions in the reference run.
    """

    G_ASTRO_PC_KMS2_MSUN = 4.30091e-3  # pc * (km/s)^2 / M_sun
    NON_EQUILIBRIUM_OUTLIERS = [
        "LMC", "SMC", "M 32", "NGC 205", "NGC 147", "NGC 185",
        "IC 1613", "WLM", "Sagittarius", "Antlia II", "Crater II",
        "Bootes III", "Tucana III"
    ]

    @classmethod
    def filter_lv_clean_dsph(cls, df, strict_dsph_only=False, apply_outlier_list=True):
        """
        Filters LVDB galaxy tables to confirmed real galaxies with valid kinematic
        and structural measurements, optionally excluding known non-equilibrium outliers
        and/or non-dSph / gas-rich irregular systems.
        """
        sub = RHITV90IntegratedAuditKernel.prepare_lvdb_dataset_from_df(df)
        if apply_outlier_list and "name" in sub.columns:
            sub = sub[~sub["name"].isin(cls.NON_EQUILIBRIUM_OUTLIERS)].copy()
        if strict_dsph_only and "name" in sub.columns:
            gas_rich_or_irr = {
                "NGC 6822", "Leo A", "Pegasus dIrr", "IC 10", "NGC 3109",
                "Sextans A", "Sextans B", "UGC 4879", "Antlia", "GR 8", "Sag DIG"
            }
            sub = sub[~sub["name"].isin(gas_rich_or_irr)].copy()
        return sub.reset_index(drop=True)

    @classmethod
    def enclosed_mass_hybrid_v10(
        cls,
        r_pc,
        m_star_msun,
        log10_m_floor,
        alpha_shmr,
        log10_rho_crit_tot,
        r_tf_vac_pc,
        r_tf_min_pc=12.0,
    ):
        """
        V10-aligned enclosed mass profile restoring SHMR halo scaling M_200(M_*)
        and density-dependent Symmetron screening anchored to R_TF_vac^(V10).
        """
        r = np.asarray(r_pc, dtype=float)
        m_star = np.asarray(m_star_msun, dtype=float)
        m_floor_clipped = float(np.clip(log10_m_floor, 3.0, 14.0))
        alpha_clipped = float(np.clip(alpha_shmr, -2.0, 3.0))
        rho_crit_exp = float(np.clip(log10_rho_crit_tot, -12.0, 8.0))

        m_200 = (10.0 ** m_floor_clipped) * (1.0 + ((np.maximum(m_star, 1.0) / 1e6) ** alpha_clipped))
        c_200 = np.clip(15.0 * ((np.maximum(m_200, 1.0) / 1e9) ** (-0.1)), 2.0, 50.0)

        m_nfw_r = RHITV90IntegratedAuditKernel.nfw_enclosed_mass(r, m_200, c_200)
        rho_tot_est = (m_nfw_r + 0.5 * m_star) / ((4.0 / 3.0) * np.pi * (np.maximum(r, 1e-6) ** 3))

        rho_crit = 10.0 ** rho_crit_exp
        sym_factor = 1.0 / (1.0 + (rho_tot_est / max(rho_crit, 1e-30)) ** 2)
        r_tf_eff = np.maximum(r_tf_min_pc + (r_tf_vac_pc - r_tf_min_pc) * sym_factor, 1e-3)

        m_nfw_at_rtf = RHITV90IntegratedAuditKernel.nfw_enclosed_mass(r_tf_eff, m_200, c_200)
        rho_c = m_nfw_at_rtf * (np.pi ** 2) / (4.0 * (r_tf_eff ** 3))

        x = np.pi * np.minimum(r, r_tf_eff) / r_tf_eff
        m_in_core = 4.0 * np.pi * rho_c * ((r_tf_eff / np.pi) ** 3) * (np.sin(x) - x * np.cos(x))
        m_out_env = np.where(
            r > r_tf_eff,
            RHITV90IntegratedAuditKernel.nfw_enclosed_mass(r, m_200, c_200) - m_nfw_at_rtf,
            0.0,
        )
        m_enc = m_in_core + m_out_env + 0.5 * m_star
        return m_enc, r_tf_eff, sym_factor

    @classmethod
    def pred_sigma_v10_hybrid(
        cls,
        r_half_pc,
        m_star_msun,
        log10_m_floor,
        alpha_shmr,
        log10_rho_crit_tot,
        r_tf_vac_pc,
        r_tf_min_pc=12.0,
    ):
        """
        Evaluates line-of-sight velocity dispersion via the Wolf estimator
        sigma_los = sqrt(G * M_enc(<r_half) / (3 * r_half)) on the V10 hybrid
        enclosed mass profile (SHMR + Symmetron screening).
        """
        m_enc, r_tf_eff, sym_factor = cls.enclosed_mass_hybrid_v10(
            r_half_pc,
            m_star_msun,
            log10_m_floor,
            alpha_shmr,
            log10_rho_crit_tot,
            r_tf_vac_pc,
            r_tf_min_pc=r_tf_min_pc,
        )
        sigma_kms = np.sqrt(np.maximum(cls.G_ASTRO_PC_KMS2_MSUN * m_enc / (3.0 * np.maximum(r_half_pc, 1e-6)), 0.0))
        return sigma_kms, r_tf_eff, sym_factor

    @classmethod
    def pred_schive_jeans(cls, r_half_pc, m_star_msun, params, r_tf_vac_pc, use_shmr_symmetron=True):
        """
        Wolf-estimator dispersion evaluator for V10 kinematic checks.
        When use_shmr_symmetron=True (default), uses SHMR + Symmetron screening on V10 scale.
        When use_shmr_symmetron=False, uses a uniform core-envelope fallback with
        np.clip protection on log10_m200 and c_200 to prevent overflow during optimization.
        """
        r = np.asarray(r_half_pc, dtype=float)
        m_star = np.asarray(m_star_msun, dtype=float)
        if use_shmr_symmetron:
            log10_m_floor, alpha_shmr, log10_rho_crit_tot = params
            sigma_kms, _, _ = cls.pred_sigma_v10_hybrid(
                r, m_star, log10_m_floor, alpha_shmr, log10_rho_crit_tot, r_tf_vac_pc
            )
            return sigma_kms
        log10_m200, log10_rhoc, log10_rc = params
        m200_exp = float(np.clip(log10_m200, 3.0, 14.0))
        m200_val = 10.0 ** m200_exp
        c_200 = float(np.clip(15.0 * ((max(m200_val, 1.0) / 1e9) ** (-0.1)), 2.0, 50.0))
        m_nfw = RHITV90IntegratedAuditKernel.nfw_enclosed_mass(r, m200_val, c_200)
        rc_pc = float(np.clip(10.0 ** float(np.clip(log10_rc, -4.0, 5.0)), 1e-3, 1e5))
        rhoc_msun_pc3 = float(10.0 ** float(np.clip(log10_rhoc, -12.0, 8.0)))
        w_core = np.exp(-np.clip((r / (2.0 * rc_pc)) ** 2, 0.0, 500.0))
        m_sol = (4.0 * np.pi / 3.0) * rhoc_msun_pc3 * (np.minimum(r, rc_pc) ** 3)
        m_enc = w_core * m_sol + (1.0 - w_core) * m_nfw + 0.5 * m_star
        return np.sqrt(np.maximum(cls.G_ASTRO_PC_KMS2_MSUN * m_enc / (3.0 * np.maximum(r, 1e-6)), 0.0))


if not hasattr(RHITV90IntegratedAuditKernel, "prepare_lvdb_dataset_from_df"):
    def _prepare_lvdb_dataset_from_df(df):
        sub = df[(df["confirmed_real"] == 1) & (df["confirmed_galaxy"] == 1)].copy()
        sub = sub.dropna(subset=["vlos_sigma", "rhalf_sph_physical", "vlos_sigma_em", "vlos_sigma_ep"])
        sub = sub[
            (sub["vlos_sigma_em"] > 0)
            & (sub["vlos_sigma_ep"] > 0)
            & (sub["rhalf_sph_physical"] > 0)
        ].reset_index(drop=True)
        log_mstar = sub["mass_stellar"].copy()
        missing = log_mstar.isna()
        log_mstar[missing] = np.log10(1.6) + 0.4 * (4.83 - sub.loc[missing, "M_V"])
        sub["m_star_msun"] = 10.0 ** log_mstar.values
        return sub

    RHITV90IntegratedAuditKernel.prepare_lvdb_dataset_from_df = staticmethod(_prepare_lvdb_dataset_from_df)


class RHITV100IntegratedAuditKernel(RHITV90IntegratedAuditKernel):
    """
    RHIT V10.0 Candidate Audit & Diagnostics Kernel.
    Preserves the 22-observable SSOT invariant core while computing zero-input
    V10 dark sector scales (f_a = M_I), radiation-inclusive G_N(z) evolution,
    and V10-aligned spherical dispersion fits.
    """

    def __init__(self, ssot_path=DEFAULT_SSOT_FILENAME):
        super().__init__(ssot_path=ssot_path)
        self.kernel_revision = KERNEL_REVISION
        self.kernel_branch = KERNEL_BRANCH
        self.omega_r_default = self.ssot_data.get("v10_0_zero_input_dark_sector", {}).get(
            "omega_r_default", DEFAULT_OMEGA_R
        )

    def compute_gn_evolution(
        self,
        G_N0,
        N_bits,
        z_samples=(0.0, 0.5, 1.0, 2.0, 1100.0, 1e9),
        Omega_m=0.315,
        Omega_r=DEFAULT_OMEGA_R,
    ):
        """
        V10 holographic running of G_N(z) including radiation energy density Omega_r:
        E(z) = sqrt(Omega_r * (1 + z)^4 + Omega_m * (1 + z)^3 + Omega_de)
        G_N(z) = G_N0 * [1 + beta_holo * ln(E(z))], beta_holo = 1 / ln(N_bits).
        """
        beta_holo = 1.0 / math.log(N_bits)
        omega_r_val = float(Omega_r if Omega_r is not None else self.omega_r_default)
        omega_de = max(1.0 - float(Omega_m) - omega_r_val, 0.0)
        evolution = {}
        for z in z_samples:
            zp1 = 1.0 + float(z)
            e_z = math.sqrt(omega_r_val * (zp1 ** 4) + float(Omega_m) * (zp1 ** 3) + omega_de)
            gn_z = G_N0 * (1.0 + beta_holo * math.log(e_z))
            rel_delta = (gn_z - G_N0) / G_N0
            key = f"z={int(z)}" if float(z).is_integer() and float(z) < 1e6 else f"z={z:.0e}" if float(z) >= 1e6 else f"z={z}"
            evolution[key] = {
                "E_z_H_over_H0": e_z,
                "G_N_z": gn_z,
                "delta_G_over_G0": rel_delta,
                "delta_G_pct": rel_delta * 100.0,
            }
        return {
            "beta_holo": beta_holo,
            "Omega_r": omega_r_val,
            "Omega_m": float(Omega_m),
            "Omega_de": omega_de,
            "G_N_z_profile": evolution,
        }

    def compute_v10_zero_input_scales(self, v85_res):
        scales = v85_res["derived_scales"]
        u_ir = scales["u_IR"]
        delta_h = scales["delta_H"]
        l_cutoff = scales["l_cutoff_m"]
        g_n = v85_res["metrics"]["G_N"]["pred"]
        rho_de = v85_res["metrics"]["rho_DE"]["pred"]

        k_geom_5d = 4.0 + 2.0 * delta_h - (1.0 / (2.0 * math.pi))
        lambda_v9 = math.exp(k_geom_5d * u_ir)
        m_eff_v10_eV = self.M_I * 1e9 * math.sqrt(lambda_v9)
        m_eff_v10_kg = (m_eff_v10_eV * 1e-9) * self.GEV_TO_KG

        r_tf_v10_m = math.pi * math.sqrt(
            (lambda_v9 * (self.HBAR ** 3)) / (8.0 * math.pi * g_n * (m_eff_v10_kg ** 4) * self.C)
        )
        r_tf_v10_pc = r_tf_v10_m / self.PC_M

        m_uv_kg = self.HBAR / (l_cutoff * self.C)
        m_max_sol_v10_msun = (math.sqrt(lambda_v9) * (m_uv_kg ** 3) / (m_eff_v10_kg ** 2)) / self.MSUN_KG

        m87_mass_msun = 6.5e9
        m87_alpha_g = (g_n * (m87_mass_msun * self.MSUN_KG) * m_eff_v10_kg) / (self.HBAR * self.C)

        return {
            "f_a_GeV": self.M_I,
            "k_geom_5d": k_geom_5d,
            "lambda_v9": lambda_v9,
            "m_eff_v10_eV": m_eff_v10_eV,
            "R_TF_vac_v10_pc": r_tf_v10_pc,
            "max_soliton_mass_v10_Msun": m_max_sol_v10_msun,
            "omega_r_default": self.omega_r_default,
            "m87_alpha_g": m87_alpha_g,
            "rho_DE_J_m3": rho_de,
        }

    def evaluate_lvdb_v10_jeans(self, all_csv="dwarf_all.csv", mw_csv="dwarf_mw.csv", strict_dsph_only=False):
        v85_res, _ = self.self_audit()
        v10_scales = self.compute_v10_zero_input_scales(v85_res)
        self.G_ASTRO = SphericalJeansSolver.G_ASTRO_PC_KMS2_MSUN
        r_tf_vac_pc = v10_scales["R_TF_vac_v10_pc"]

        results = {}
        for label, csv_name in [("LV_Clean_dSph_N82", all_csv), ("MW_Dwarfs", mw_csv)]:
            p = Path(csv_name)
            if not p.exists() and (Path("data") / p.name).exists():
                p = Path("data") / p.name
            if not p.exists():
                continue

            raw_df = pd.read_csv(p)
            df_sub = SphericalJeansSolver.filter_lv_clean_dsph(
                raw_df, strict_dsph_only=strict_dsph_only, apply_outlier_list=True
            )
            r_h = df_sub["rhalf_sph_physical"].values
            v_obs = df_sub["vlos_sigma"].values
            em = df_sub["vlos_sigma_em"].values
            ep = df_sub["vlos_sigma_ep"].values
            m_star = df_sub["m_star_msun"].values
            n_obs = len(df_sub)

            res_nfw = minimize(
                lambda x: self.asym_chi2(v_obs, self.pred_sigma_nfw(r_h, m_star, x[0], x[1]), em, ep),
                [8.5, 0.3],
                method="Nelder-Mead",
                options={"maxiter": 6000},
            )

            best_v10 = None
            for m0 in [7.5, 8.2, 9.0]:
                for a0 in [0.1, 0.35, 0.6]:
                    for rho0 in [-2.0, -1.0, 0.0]:
                        res_h = minimize(
                            lambda x: self.asym_chi2(
                                v_obs,
                                SphericalJeansSolver.pred_sigma_v10_hybrid(
                                    r_h, m_star, x[0], x[1], x[2], r_tf_vac_pc
                                )[0],
                                em,
                                ep,
                            ),
                            [m0, a0, rho0],
                            method="Nelder-Mead",
                            options={"maxiter": 6000},
                        )
                        if best_v10 is None or res_h.fun < best_v10.fun:
                            best_v10 = res_h

            results[label] = {
                "sample_size_N": n_obs,
                "strict_dsph_only": strict_dsph_only,
                "nfw_chi2": round(float(res_nfw.fun), 4),
                "v10_shmr_symmetron_chi2": round(float(best_v10.fun), 4),
                "fitted_params": {
                    "log10_M_floor": round(float(best_v10.x[0]), 4),
                    "alpha_shmr": round(float(best_v10.x[1]), 4),
                    "log10_rho_crit_tot": round(float(best_v10.x[2]), 4),
                },
            }

        return {
            "kernel_revision": self.kernel_revision,
            "kernel_branch": self.kernel_branch,
            "ssot_filename": self.ssot_filename,
            "v10_scales": v10_scales,
            "lvdb_results": results,
        }

    def evaluate_v10_integrated(self, mw_csv="dwarf_mw.csv", all_csv="dwarf_all.csv"):
        v85_res, v85_audit = self.self_audit()
        scales = v85_res["derived_scales"]
        g_n0 = v85_res["metrics"]["G_N"]["pred"]
        n_bits = scales["N_bits"]
        gn_evolution_v10 = self.compute_gn_evolution(
            g_n0,
            n_bits,
            z_samples=(0.0, 0.5, 1.0, 2.0, 1100.0, 1e9),
            Omega_m=0.315,
            Omega_r=self.omega_r_default,
        )
        v10_scales = self.compute_v10_zero_input_scales(v85_res)
        lvdb_summary = self.evaluate_lvdb_v10_jeans(all_csv=all_csv, mw_csv=mw_csv)
        return {
            "kernel_revision": self.kernel_revision,
            "kernel_branch": self.kernel_branch,
            "ssot_filename": self.ssot_filename,
            "baseline_audit_status": v85_audit["status"],
            "baseline_chi2_22": v85_audit["total_chi2"],
            "baseline_dof_22": self.ssot_data["governance"]["degrees_of_freedom_summary"]["degrees_of_freedom_dof"],
            "v10_scales": v10_scales,
            "gn_evolution_v10": gn_evolution_v10,
            "lvdb_summary": lvdb_summary["lvdb_results"],
        }


if __name__ == "__main__":
    kernel = RHITV100IntegratedAuditKernel(DEFAULT_SSOT_FILENAME)
    report = kernel.evaluate_v10_integrated()
    print(json.dumps(report, indent=2, ensure_ascii=False))
