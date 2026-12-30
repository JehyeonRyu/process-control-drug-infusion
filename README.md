# Multivariable PI Control of a Drug Infusion System

**Holding mean arterial pressure and cardiac output at target with two interacting drugs.**

![MATLAB](https://img.shields.io/badge/MATLAB-R2026a-0076A8)
![Simulink](https://img.shields.io/badge/Simulink-model--based-D95319)
![Topic](https://img.shields.io/badge/control-2%C3%972%20MIMO-2B8A8A)
![Method](https://img.shields.io/badge/design-FOPDT%20%C2%B7%20RGA%20%C2%B7%20ITAE%20PI-555)

Two drugs — **SNP** (sodium nitroprusside, a vasodilator) and **DPM** (dopamine, an inotrope) — are infused to hold a patient's **MAP** (mean arterial pressure) and **CO** (cardiac output) at target at the same time. Each drug moves both outputs, and SNP moves them in opposite directions, so the loops fight each other. The plant is the Simulink simulated-patient model `cpc_drug.mdl`.

```
Identification  →  RGA pairing  →  ITAE PI design  →  Closed-loop stability
                                                              ↓
          Decoupling study  ←  Disturbance rejection  ←  Detuning  ←  SISO vs MV-SISO
```

> All results are specific to the simulated-patient model and the test conditions chosen here. Clinical applicability was not validated.

---

### Start Here

| If you want to… | Go to |
|---|---|
| Understand the whole project in one read | **[Core Summary](notes/drug-infusion-core-summary.md)** — method, reasoning, and review questions |
| See the headline numbers | [Results at a Glance](#results-at-a-glance) below |
| Run the analysis yourself | [Execution Order](#execution-order) |
| Read the formal write-up | [`07.Reports/`](07.Reports) · [`08.Presentation/`](08.Presentation) *(Korean)* |

**The three things this project actually demonstrates:**

1. **RGA screens, stability analysis decides.** RGA only mildly favored Cross pairing (0.556 vs 0.444), but closing both loops showed Diagonal was outright unstable.
2. **Single-loop margin does not predict multivariable performance.** Direct synthesis had the better GM (3.14 vs 2.13) yet lost on every two-loop metric.
3. **Interaction is not always harmful.** Decoupling removed the cross-coupling *and* the helpful interaction, more than doubling CO deviation under disturbance — so it was rejected.

---

## Results at a Glance

| Item | Result |
|---|---|
| Model | FOPDT on all four paths, least-squares fit, independent +5 step validation R² ≥ 0.99 |
| Pairing | **Cross** (MAP ← DPM, CO ← SNP). RGA λ = 0.56; Diagonal is unstable with both loops closed |
| Controller | ITAE load PI, detuning factor **α = 0.8** |
| Tracking | Target MAP 110 / CO 160 → final **110.0005 / 159.9739** |
| Detuning effect | Damping ratio 0.24 → 0.45, combined ITAE −4.96 % |
| Disturbance (elastance −10 %) | ITAE: MAP −5.37 %, CO −4.03 % (peak deviation increased) |
| Decoupling | Static is exact, but dynamic D₁₂ needs a 0.75 min time advance → not applied |

---

## 1. Process Overview

| Type | Variable | Baseline → Target |
|---|---|---|
| Manipulated (MV) | SNP, DPM | 0 µg/kg/min, range 0–10 |
| Controlled (CV) | MAP | 120 → **110** mmHg |
| | CO | 130 → **160** mL/kg/min |

- SNP lowers MAP and raises CO; DPM raises both. Each drug moves both outputs, hence the interaction.
- Setpoint change at t = 5 min; disturbance (elastance −10 %) at t = 60 min.
- The model includes input saturation, dead time, and measurement noise (σ ≈ 0.33–0.36).

## 2. Model Identification (FOPDT)

One input is stepped at a time (+1 at t = 5 min, observed for 60 min), and K, τ, θ are obtained by minimizing the sum of squared residuals over the full record with `fminsearch`. The models are then validated independently against a +5 step and compared against SOPDT.

$$
G_{ij}(s) = \frac{K_{ij}\, e^{-\theta_{ij} s}}{\tau_{ij} s + 1}
$$

| Path | K | τ (min) | θ (min) | Validation R² | Fit (%) |
|---|---|---|---|---|---|
| G11 · SNP → MAP | −5.9292 | 0.7898 | 1.0478 | 0.9972 | 94.71 |
| G12 · DPM → MAP | 3.0799 | 2.4277 | 1.8000 | 0.9906 | 90.30 |
| G21 · SNP → CO | 11.959 | 0.6893 | 1.0855 | 0.9996 | 98.00 |
| G22 · DPM → CO | 4.9625 | 5.1635 | 2.1700 | 0.9982 | 95.76 |

- RMSE/σ = 1.006–1.034 — the residual is at the measurement-noise level.
- SOPDT gave almost no RMSE improvement, so FOPDT was kept.
- SNP paths are fast (θ ≈ 1.05 min); DPM paths are slow (θ ≈ 1.8–2.2 min, τ up to 5.2 min).

**Change from the midterm report**: the midterm used a graphical method on a 0→2 step. Following feedback on its reliance on graphical reading and its lack of goodness-of-fit and independent validation, the models were re-identified by least squares and validated against a +5 step. The two sets of gains differ by under 2.3 %.

## 3. Loop Pairing (RGA · Niederlinski)

| Λ | SNP | DPM |
|---|---|---|
| MAP | 0.4441 | 0.5559 |
| CO | 0.5559 | 0.4441 |

| Pairing | λ | NI | max Re(p), both loops closed | Verdict |
|---|---|---|---|---|
| Diagonal (MAP←SNP, CO←DPM) | 0.4441 | 2.25 | +0.17735 | Unstable |
| **Cross** (MAP←DPM, CO←SNP) | 0.5559 | 1.80 | −0.14318 | **Stable** |

RGA mildly favors Cross, but λ is far from 1 for both options. The decision was made on closed-loop poles (3rd-order Padé approximation). All four individual SISO loops were stable on their own.

## 4. PI Design (ITAE Load)

$$
K_c = \frac{0.859}{K}\left(\frac{\theta}{\tau}\right)^{-0.977},
\qquad
\tau_I = \frac{\tau}{0.674\,(\theta/\tau)^{-0.680}},
\qquad
K_I = \frac{K_c}{\tau_I}
$$

ITAE penalizes errors that linger, yielding a well-damped, conservative controller. The derivative term was dropped to avoid amplifying measurement noise.

| Final loops (α = 0.8 applied) | Kc | τI (min) | KI |
|---|---|---|---|
| MAP ← DPM | 0.298872 | 2.9389 | 0.101696 |
| CO ← SNP | 0.036871 | 1.3927 | 0.026475 |

(Before detuning: MAP ← DPM Kc 0.37359, CO ← SNP Kc 0.04609)

## 5. Input Constraints: SISO vs MV-SISO

- Steady-state inversion Δu = K⁻¹Δy gives SNP 2.14 and DPM 0.88, both inside the 0–10 range.
- But infusion rates cannot be negative. Lowering MAP with a single loop would require a negative DPM command, so the target is never reached and the integrator winds up.

| Final 10-min mean | MAP | CO |
|---|---|---|
| SISO MAP loop only | 120.02 | 129.98 |
| SISO CO loop only | 105.01 | 159.98 |
| **MV-SISO** | **109.99** | **159.95** |

A single loop can satisfy only one target; MV-SISO met both.

## 6. Detuning

Kc and KI are scaled by a common factor α while τI is held fixed. Among candidates α = 0.3–1.0, **α = 0.8** gave the lowest combined normalized ITAE among those meeting the tracking requirement (α = 0.9 failed the sustained-settling condition).

| Metric | α = 1.0 | α = 0.8 |
|---|---|---|
| Dominant poles | −0.143 ± 0.579i | −0.232 ± 0.465i |
| Damping ratio | 0.24 | 0.45 |
| MAP ITAE | 874.20 | 768.96 (−12.0 %) |
| CO ITAE | 740.51 | 756.24 (+2.1 %) |
| MAP settling (min) | 37.08 | 44.68 |
| CO settling (min) | 32.50 | 30.84 |

## 7. Disturbance Rejection (t = 60 min, elastance −10 %)

| Metric | MAP: base → α 0.8 | CO: base → α 0.8 |
|---|---|---|
| Peak deviation | 1.614 → 1.691 | 1.351 → 1.573 |
| ITAE (moving average) | 555.22 → 525.42 (−5.37 %) | 541.92 → 520.08 (−4.03 %) |
| Post-disturbance mean | 109.96 → 109.93 | 160.03 → 159.99 |

Time-weighted accumulated error fell while peak deviation rose. The 1-minute moving average is used for analysis only and is not part of the controller.

## 8. Decoupling Study

- Static decoupling: D₁₂ = 1.9251, D₂₁ = −0.4150 → compensated gain diag(5.54, 21.51), so steady-state interaction can be removed exactly.
- Dynamic decoupling: D₁₂(s) requires e^{+0.7522s}, a time advance, and is therefore non-causal. D₂₁(s) is realizable.
- Given the time advance and the input constraints, decoupling was not applied.

## 9. Assignment Questions

| Question | Answer |
|---|---|
| Q1. Was detuning necessary for MV-SISO? | Not for stability — Cross is stable even at α = 1. α = 0.8 was applied to improve damping and reduce ITAE. |
| Q2. Is MV-SISO sufficient? | Under Cross pairing it tracked both targets simultaneously. Diagonal was unstable. |
| Q3. Should decoupling be used? | Steady-state compensation works, but the dynamic form needs a time advance and input constraints apply, so it was not validated in practice. |
| Q4. What further work is needed? | Anti-windup for input saturation, robustness to patient-to-patient parameter variation, and constraint-aware control. |

---

## Repository Layout

```
01.Raw_Data/               simulation records (CSV + MAT)
  Baseline, SNP/DPM_step1 (+1 identification), step5 (+5 validation)
  Closedloop_Setpoint, Closedloop_Disturbance
  SISO_*, MV_SISO_*        single-loop / dual-loop tracking (command, pre/post saturation, applied input)
  Detuning_Study/          tracking results for alpha = 0.3-1.0
  Detuning_Disturbance/    disturbance results for alpha = 0.8, 1.0
  Final_Model_Verification/  re-run of the final models
02.MATLAB_Code/            analysis scripts (execution order below)
03.Simulink_Models/        cpc_drug.mdl (simulated patient) and the control models
04.Figures/                figures for the report and presentation (PNG)
05.Analysis_Results/       result tables (CSV/XLSX/MAT)
  Identification/          FOPDT and SOPDT parameters, evaluation, validation
  Design_and_Stability/    RGA, PI tuning, stability, detuning, decoupling, feasible region
  Closedloop_Performance/  tracking, noise, disturbance, SISO comparison
06.Simulation_Settings/    controller, noise, saturation, step and filter settings; MATLAB environment
07.Reports/                final and midterm reports (PDF)
08.Presentation/           final presentation (PDF)
09.Midterm_Identification/ graphical identification from the midterm stage (0->2 step, 20 min)
10.Personal_Assignment/    individual assignment (normalized model + decoupler, separate from the team model)
11.Received_Code/          an independent MATLAB script set for the same plant (different conditions)
notes/                     core summary note
```

### Simulink Models

`cpc_drug.mdl` was provided with the course and is included here with the instructor's permission.

| File | Purpose |
|---|---|
| `cpc_drug.mdl` | original simulated-patient model (preserved unmodified) |
| `cpc_drug_SISO_MAP.slx`, `cpc_drug_SISO_CO.slx` | single-loop tracking |
| `cpc_drug_closedloop.slx` | MV-SISO tracking |
| `cpc_drug_disturbance.slx` | MV-SISO disturbance |
| `cpc_drug_final.slx`, `cpc_drug_final_disturbance.slx` | final controller (α = 0.8), tracking and disturbance |
| `drug_PID_basic.slx` | initial PID wiring test |

### Execution Order

Scripts in `02.MATLAB_Code` read and write folders under the repository root via relative paths.

| Stage | Scripts |
|---|---|
| 1. Raw data | `Export_Raw_Data.m`, `Verify_Raw_Data.m` |
| 2. Identification | `FOPDT_identification.m` → `FOPDT_evaluation.m` → `FOPDT_validation.m` → `SOPDT_identification.m` |
| 3. Pairing and design | `RGA_analysis.m` → `PI_tuning.m` → `SISO_Stability_analysis.m` → `Stability_analysis.m` → `Feasible_region.m` |
| 4. Closed-loop performance | `Closedloop_performance.m`, `Closedloop_noise_evaluation.m`, `Closedloop_disturbance_performance.m`, `Closedloop_disturbance_filtered.m` |
| 5. SISO comparison | `Run_SISO_Comparison.m` → `SISO_Comparison_Performance.m`, `Run_SISO_Feasible.m` |
| 6. Detuning | `Run_Detuning_Study.m` → `Detuning_Performance.m` → `Detuning_Stability.m`, `Run_Detuning_Disturbance.m` → `Detuning_Disturbance_Performance.m` |
| 7. Final models and decoupling | `Create_Final_Models.m` → `Verify_Final_Models.m`, `Decoupling_Analysis.m` |
| 8. Settings | `Export_Simulation_Settings.m` |

`Run_*` scripts re-run the Simulink simulations and overwrite `01.Raw_Data`. To inspect existing results, run only the analysis scripts.

## Reproducibility

- MATLAB / Simulink R2026a (Update 5), ode45 variable step, RelTol 10⁻³, AbsTol 10⁻⁶
- Noise seeds: MAP 100, CO 231
- The final tracking and disturbance models were re-run and confirmed to reproduce the stored time, MAP, and CO records.

## References

**Theory and methods**
1. E. H. Bristol, "On a new measure of interaction for multivariable process control," *IEEE Trans. Automatic Control*, 11(1), 1966.
2. A. Niederlinski, "A heuristic approach to the design of linear multivariable interacting control systems," *Automatica*, 7(6), 1971.
3. A. M. Lopez et al., "Controller tuning relationships based on integral performance criteria," *Instrumentation Technology*, 14(11), 1967.
4. D. E. Seborg et al., *Process Dynamics and Control*, 4th ed., Wiley, 2017.

**Prior work**
5. H. Kumar et al., "Genetic algorithm based PID controller for blood pressure and cardiac output regulation," *IEEE ICPEICES*, 2016.
6. S. Enbiya et al., "Model reference adaptive scheme for multi-drug infusion for blood pressure control," *J. Integrative Bioinformatics*, 8(3), 2011.
7. S. Westvold et al., "Model reference adaptive control of a circulatory model for combined nitroprusside-dopamine therapy," *IFAC Proc. Vol.*, 25, 1992.
8. C. Yu et al., "Multiple-model adaptive predictive control of mean arterial pressure and cardiac output," *IEEE Trans. Biomed. Eng.*, 39(8), 1992.

**Data and tools**
9. U.S. National Library of Medicine, DailyMed — Sodium Nitroprusside / Dopamine Hydrochloride prescribing information.
10. Process Control course materials and the simulated-patient model `cpc_drug.mdl`, 2026.
11. The MathWorks, MATLAB and Simulink R2026a.
