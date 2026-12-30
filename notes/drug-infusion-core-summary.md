# Multivariable Control of a Drug Infusion System — Core Summary

Two drugs, **SNP** (sodium nitroprusside, vasodilator) and **DPM** (dopamine, inotrope), are infused to hold a patient's **MAP** (mean arterial pressure) and **CO** (cardiac output) at target. The plant is the Simulink simulated-patient model `cpc_drug.mdl`.

This file is a study note written to stand alone: read it and you can explain the whole project. Where numbers vary between runs, the condition that produced them is noted in parentheses.

---

## 1. The Problem

### Physiology
```
MAP = CO × SVR          (mean arterial pressure = cardiac output × systemic vascular resistance)
```
- **SNP** releases NO, dilating arteries and veins → SVR ↓ → **MAP falls**. Afterload also drops, so **CO rises**. Onset ~30 s, peak ~2 min.
- **DPM** stimulates β1 receptors → heart rate and contractility ↑ → **CO rises**, and **MAP rises** with it. Slower than SNP (peak ~10 min).

Each drug moves both outputs, and SNP moves them in **opposite directions**. That is the physical source of the interaction.

### Variables and constraints (read directly from `cpc_drug.mdl`)

| Type | Variable | Baseline | Constraint |
|---|---|---|---|
| MV | SNP (u₁) | 0 µg/kg/min | 0–10, **cannot go negative** |
| MV | DPM (u₂) | 0 µg/kg/min | 0–10, **cannot go negative** |
| CV | MAP (y₁) | 120 mmHg | noise σ ≈ 0.36, sample 0.08 min |
| CV | CO (y₂) | 130 mL/kg/min | noise σ ≈ 0.33, sample 0.1 min |

Disturbance: ventricular elastance reduced by 10 %, triggered by a 0→1 flag. All times in minutes.

**The non-negativity constraint drives everything downstream** — the feasible-region check, the failure of single-loop control, and the need for anti-windup.

---

## 2. Model Identification (FOPDT)

```
            K · e^(−θs)
G_ij(s) = ─────────────
             τs + 1
```
K = steady-state gain, τ = time constant (63.2 % of final value), θ = dead time.

Step response: `y(t) = y₀ + K·Δu·[1 − e^(−(t−tₛ−θ)/τ)]`, with `y = y₀` for `t < tₛ+θ`.

### Procedure
1. Take the pre-step mean (or median) as `y₀`; work in deviation variables.
2. Step **one drug at a time** at t = 5 min, observe 40–60 min, so the four paths separate.
3. Minimize the **sum of squared residuals over the whole record** with `fminsearch`.
4. Constrain τ and θ positive by change of variables.
5. Validate with a **step of a different size** that was not used for fitting.

**Why the change of variables?** `fminsearch` is unconstrained, so τ or θ could go negative — a negative time constant means a diverging response, which is physically meaningless. Two forms were used:
- `τ = exp(z₁)` — positive for any real input
- `θ = θ_max/(1 + e^(−z₂))` — a sigmoid that confines θ to **[0, θ_max]**, also preventing absurdly large delays

The gain K is **not** passed to the nonlinear search. Once τ and θ fix the response shape, K is just a scale factor and follows from linear least squares:
```
K = (shapeᵀ(y − y₀)) / (M · shapeᵀshape)
```
This reduces the search from three parameters to two.

**Local minima.** `fminsearch` converges to different answers depending on where it starts, so the fit is run from a grid of initial guesses (τ₀ ∈ {0.5, 2, 5} × delay₀ ∈ {0.5, 1.5, 3}, nine runs) and the lowest-error result is kept.

### Results

The plant's true gains can be read from the model file: −8.9955/1.4993 ≈ **−6.00**, **3**, 17.9910/1.4993 ≈ **12.00**, **5**. Comparing against these shows whether identification worked.

| Path | K | τ (min) | θ (min) | Error vs. true gain |
|---|---|---|---|---|
| G₁₁ SNP→MAP | −5.93 to −5.99 | 0.69–0.79 | 1.05–1.08 | 0.2–1.2 % |
| G₁₂ DPM→MAP | 3.02 to 3.13 | 2.19–2.43 | 1.80–2.09 | 0.6–4.2 % |
| G₂₁ SNP→CO | 11.96 to 12.00 | 0.69 | 1.08–1.09 | 0.0–0.3 % |
| G₂₂ DPM→CO | 4.96 to 5.00 | 5.10–5.16 | 2.14–2.19 | 0.0–0.8 % |

Across different step sizes (+1, +2.5, +5), fitting methods, and noise realizations, every estimate lands within **1–4 % of the true gain**. Identification is sound; the spread shows how much the estimate moves with test conditions.

Representative matrix (least squares, Δu = 1):
```
          ⎡ −5.9292 e^(−1.0478s)/(0.78975s+1)    3.0799 e^(−1.8s)/(2.4277s+1)  ⎤
G(s) =    ⎢                                                                     ⎥
          ⎣  11.959 e^(−1.0855s)/(0.68928s+1)   4.9625 e^(−2.17s)/(5.1635s+1)  ⎦
```

**SNP paths are faster than DPM paths** (θ ≈ 1.05–1.09 vs 1.8–2.19; τ 0.69–0.79 vs 2.4–5.16). This asymmetry is what later makes the dynamic decoupler non-causal.

### Goodness of fit — three measures together
```
R²  = 1 − Σ(y−ŷ)² / Σ(y−ȳ)²
Fit = 100·[1 − ‖y−ŷ‖ / ‖y−ȳ‖]      (%)
RMSE/σ                              (is the residual at the noise level?)
```

| Path | Validation R² | Fit (%) | RMSE/σ |
|---|---|---|---|
| SNP→MAP | 0.993–0.997 | 91–95 | 0.99–1.03 |
| DPM→MAP | 0.991–0.998 | 90–95 | 1.03–1.10 |
| SNP→CO | 0.999–1.000 | 98 | 0.99–1.01 |
| DPM→CO | 0.998 | 96 | 1.01–1.08 |

**RMSE/σ ≈ 1 is the key result**: what the model fails to explain is the size of the measurement noise. A richer model would only memorize noise. Indeed, moving to **SOPDT improves RMSE by ~0.0001**, so FOPDT was kept.

### Validation discipline
Fitting used a small step (+1 or +2.5); validation used a **different** step (+5, or +0.7 and +2). Evaluating on the fitting data cannot detect overfitting. During validation K, τ, θ are **frozen** — prediction only, no refitting.

One rule matters: **`y₀` must still come from pre-step data during validation.** Deriving the baseline from post-step data is itself a fit, which would void the test.

**An offset correction is not validation.** Adding a constant (+0.0409 mmHg, the mean residual from an earlier run) to the DPM→MAP prediction applies a value obtained under one condition back to that same condition. That is a repeat-condition comparison, not independent validation — and the code says so in its own header comment. Writing down that limitation is the habit worth copying.

### Linearity and limits
Gains fitted separately per step size differ by only **0.1–0.5 %**, so the process is linear over this range and standard tuning correlations apply.

Remaining limitations:
- The lower input bound of 0 means **decreasing-step tests are impossible**.
- Residuals spike near θ, because FOPDT starts with a sharp corner the real response does not have.
- The noise seed is fixed, so repeated tests share the same noise; averaging across them gains nothing.

---

## 3. Loop Pairing (RGA and Niederlinski)

```
Λ = K ∘ (K⁻¹)ᵀ          (∘ = element-wise product)
```
λ_ij compares the gain with **all other loops open** against the gain with **all other loops closed**:
- λ = 1 → closing other loops changes nothing. No interaction. Ideal.
- λ = 0.5 → closing other loops doubles the apparent gain. Strong interaction.
- λ < 0 → closing other loops **flips the sign**. Never pair here.

For a 2×2 system λ₁₁ determines everything:
```
          1                  K₁₂K₂₁
λ₁₁ = ───────── ,  κ = ─────────────
         1 − κ             K₁₁K₂₂
```
Here κ ≈ −1.21, giving λ₁₁ ≈ 0.44.

| Λ | SNP | DPM |
|---|---|---|
| MAP | 0.444 | **0.556** |
| CO | **0.556** | 0.444 |

| Pairing | Loops | λ | 1/λ | NI | max Re(p), both loops closed | Verdict |
|---|---|---|---|---|---|---|
| Diagonal | MAP←SNP, CO←DPM | 0.444 | 2.25 | 2.25 | **+0.177** | Unstable |
| **Cross** | MAP←DPM, CO←SNP | 0.556 | 1.80 | 1.80 | **−0.143** | **Stable** |

**Niederlinski Index** `NI = det(Kₚ)/(Kₚ,₁₁·Kₚ,₂₂)`: NI < 0 guarantees instability (necessary condition), but NI > 0 does **not** guarantee stability. Both options passed, so NI could not decide either.

> **This is the most instructive point in the project.** RGA only mildly favored Cross (0.556 vs 0.444) — textbook rules alone left the choice ambiguous. Closing both loops and computing poles showed Diagonal was **clearly unstable**. RGA is a screening tool; the verdict comes from stability analysis.

**Why Diagonal oscillates.** The MAP←SNP loop raises SNP to lower MAP, but SNP raises CO strongly (K₂₁ ≈ +12, the largest of the four). The CO←DPM loop then cuts DPM to bring CO down, and less DPM lowers MAP further. The two loops push each other into a sustained oscillation — confirmed in simulation with **211 % CO overshoot** that never settles.

---

## 4. PI Controller Design

### Why PI, not PID
Measurement noise (σ ≈ 0.33–0.36) would be amplified by a derivative term, making the infusion command jitter. With θ/τ = 1.3–1.6, the predictive benefit of derivative action is small anyway. **No D term.**

### Three tuning methods were compared

**① Direct synthesis (IMC)**
```
         τ
Kc = ───────── ,   τI = τ
      K(τc + θ)
```
With τc = θ this gives GM = π, PM = 61°. Simple, and generous single-loop margins. The variant τc = λτ lets λ trade speed against robustness.

**② ITAE setpoint correlation** — optimized for setpoint changes.

**③ ITAE load (disturbance) correlation** ← **selected**
```
       0.859   ⎛ θ ⎞^(−0.977)            τ
Kc = ───────── ⎜───⎟            τI = ──────────────────
          K    ⎝ τ ⎠                 0.674·(θ/τ)^(−0.680)
```
`ITAE = ∫ t·|e(t)| dt` weights error by time, penalizing **errors that linger**. The result is a well-damped, conservative controller — appropriate when the actuator is a drug pump.

**Load rather than setpoint**: in surgery the real problem is disturbance (bleeding, depth of anesthesia, elastance change), not setpoint tracking.

### Comparison under MV-SISO, Cross pairing

| Method | Kc (CO←SNP / MAP←DPM) | τI (min) | CO +10: OS / settle | MAP −3: OS / settle | Disturbance settle MAP/CO |
|---|---|---|---|---|---|
| Direct synthesis (τc = θ) | 0.0263 / 0.1739 | 0.686 / 2.194 | 23.5 % / 11.1 min | 19.0 % / 21.4 min | 9.7 / 12.8 min |
| ITAE setpoint | 0.0321 / 0.2030 | 0.892 / 2.513 | 22.4 % / 10.8 min | 11.5 % / 10.8 min | 9.4 / 12.2 min |
| **ITAE load** | **0.0457 / 0.2985** | **1.392 / 3.149** | **19.9 % / 9.4 min** | **9.1 % / 5.4 min** | **8.1 / 5.2 min** |

Direct synthesis has the better **single-loop** margin (GM 3.14 vs 2.13), yet ITAE load wins on every multivariable metric.

> **Single-loop margin does not predict multivariable performance.** The design was started with direct synthesis and switched after seeing the MV-SISO results. The reason: ITAE load has a larger Kc but also a longer τI (1.4–2×), so integral action is less aggressive. When closing both loops inflates the apparent gain by 1/λ ≈ 1.8, the loop with gentler integration copes better.

### Final parameters

| Path | K | τ | θ | θ/τ | Kc | τI (min) | KI |
|---|---|---|---|---|---|---|---|
| G₁₁ SNP→MAP | −5.9292 | 0.790 | 1.048 | 1.327 | −0.10991 | 1.4201 | −0.07739 |
| **G₁₂ DPM→MAP** | 3.0799 | 2.428 | 1.800 | 0.741 | **0.37359** | **2.9389** | 0.12712 |
| **G₂₁ SNP→CO** | 11.959 | 0.689 | 1.086 | 1.575 | **0.04609** | **1.3927** | 0.03309 |
| G₂₂ DPM→CO | 4.9625 | 5.164 | 2.170 | 0.420 | 0.40376 | 4.2489 | 0.09503 |

Bold rows are the loops actually used under Cross pairing. **A negative K gives a negative Kc** — SNP→MAP lowers the output when the input increases, so the controller sign must invert.

---

## 5. Closed-Loop Stability

### Handling dead time — Padé approximation
`e^(−θs)` is not rational, so `roots()` cannot be applied directly.
```
1st:  e^(−θs) ≈ (2 − θs)/(2 + θs)
2nd:  ≈ (θ²s² − 6θs + 12)/(θ²s² + 6θs + 12)
3rd:  ≈ (−θ³s³ + 12θ²s² − 60θs + 120)/(θ³s³ + 12θ²s² + 60θs + 120)
```
The order is raised (1→2→3, or 2→4→6) to confirm **the conclusion does not change**. If it flips with order, the approximation is inadequate.

With the Control System Toolbox, `allmargin(L)` gives GM / PM / delay margin while keeping the delay exact. Without it, the characteristic polynomial can be built from `conv` and solved with `roots`. Both routes were used and agreed.

### 2×2 characteristic equation
```
det[I + G(s)C(s)] = 0
```
Diagonal:
```
(1 + G₁₁Gc₁)(1 + G₂₂Gc₂) − G₁₂G₂₁Gc₁Gc₂ = 0
```
Cross:
```
(1 + G₂₁Gc₁)(1 + G₁₂Gc₂) − G₁₁G₂₂Gc₁Gc₂ = 0
```
**The trailing `−G₁₂G₂₁Gc₁Gc₂` is the interaction term.** Without it the loops would be independent SISO systems. **All multivariable instability lives in that term.**

### Results

Individual loops (other loop open, 3rd-order Padé):

| Path | max Re(p) | GM | PM | Verdict |
|---|---|---|---|---|
| SNP→MAP | −0.427 | 2.59 | 76.7° | Stable |
| DPM→MAP | −0.280 | 2.13 | 60.1° | Stable |
| SNP→CO | −0.381 | 2.61 | 77.2° | Stable |
| DPM→CO | −0.176 | 1.78 | 35.5° | Stable |

**All four single loops are stable**, yet Diagonal is unstable when both are closed (+0.177).

→ **Loop-by-loop stability says nothing about multivariable stability.**

### How much margin is there?
Scaling the designed gains by a factor f and tracking the poles quantifies it:

| Pairing | Stability limit | Design point (f = 1) | Detuning required? |
|---|---|---|---|
| **Cross** | f < 1.52 | **66 % of the limit** | No |
| Diagonal | f < 0.59 | **already past it** | Yes, Kc × 0.43 or lower |

Forcing Diagonal to work requires cutting the gain to 0.43×, and even then settling degrades to **28.6 min**. Cross has 1.5× headroom as designed.

---

## 6. Input Constraints: SISO vs MV-SISO

### Feasible region
Required infusion at steady state follows from `Δu = K⁻¹Δy`:

```
MAP 110 / CO 160 (Δy = [−10, +30])  →  SNP 2.14, DPM 0.88   feasible
CO +10, MAP held                     →  SNP 0.45, DPM 0.91   feasible
MAP −3 and CO +10                    →  SNP 0.68, DPM 0.36   feasible
MAP −5, CO held                      →  DPM < 0              infeasible
MAP +5, CO held                      →  SNP < 0              infeasible
```

Mapping the corners of the input box [0,10]×[0,10] through `y = y₀ + K·u` draws the **attainable output region** (a parallelogram). A target is achievable only if it falls inside.

**This dictates test design.** Lowering MAP alone is infeasible, so the single-loop MAP test was run at **+3, not −3** — DPM by itself can only raise MAP.

### Single-loop control fails (final 10-min mean, target 110/160)

| Structure | MAP | CO | Note |
|---|---|---|---|
| SISO MAP loop only | 120.02 | 129.98 | **Target never reached**, settling undefined |
| SISO CO loop only | 105.01 | 159.98 | CO met, MAP dragged to 105 |
| **MV-SISO (both loops)** | **109.99** | **159.95** | **Both met** |

The SISO MAP loop cannot reach its target because the required DPM is negative; the integrator accumulates indefinitely — classic **windup**.

**This is the most direct evidence for why multivariable control is needed.**

### The cost of interaction
Same CO +10 test, single loop vs MV-SISO:

| Metric | CO loop alone | MV-SISO |
|---|---|---|
| Overshoot | 1.8 % | 19.9 % |
| Settling | 4.4 min | 9.4 min |
| IAE | 41.8 | 42.2 |
| **Offset** | present (MAP parked at 115) | **none** (MAP deviates 3.8, returns to 120) |

MV-SISO is slower with ten times the overshoot — **but the offset disappears.** The 1/λ ≈ 1.8 inflation of apparent gain is what shows up as overshoot.

### Anti-windup
Two schemes were used:

**Back-calculation** — feed the saturation error back into the integrator:
```
Kaw = 1/max(τI, 0.2)
integrator input = KI·e + Kaw·(u_sat − u_raw)
```

**Conditional integration (clamping)** — stop integrating when saturated and pushing further into the limit:
```
if ~(raw > upper && drive > 0) && ~(raw < lower && drive < 0)
    I = I + dt·drive;
end
```

When a decoupler is added, saturation moves **downstream of the decoupler**, so the existing anti-windup path no longer matches and must be redesigned.

---

## 7. Detuning

Multiply Kc and KI by the same factor, leaving τI unchanged — proportional and integral action weakened equally.

Two approaches:
- **Uniform factor α** on both loops, swept over 0.3–1.0.
- **Per-loop factors** (MAP only at 75 %, CO only at 75 %, both at 75 %, both at 50 %) — this **isolates which loop causes the oscillation**.

### Selecting α
Criteria: ① both outputs reach target and hold it for at least 5 min ② minimum combined normalized ITAE (each output normalized to its α = 1 value, averaged 50/50).

| α | Score (%) | Criterion ① |
|---|---|---|
| 1.0 | 100 | met |
| 0.9 | 92.85 | **not met** |
| **0.8** | **95.04** | **selected** |
| 0.7 | 104.80 | met |
| 0.5 | 151.68 | met |
| 0.3 | 313.52 | not met |

α = 0.9 scored better but was **rejected for failing the sustained-settling requirement**. The gate comes first, optimization second.

### α = 1.0 vs 0.8

| Metric | α = 1.0 | α = 0.8 | Change |
|---|---|---|---|
| Dominant poles | −0.143 ± 0.579i | −0.232 ± 0.465i | further left |
| **Damping ratio ζ** | **0.24** | **0.45** | +0.21 |
| MAP ITAE | 874.20 | 768.96 | **−12.04 %** |
| CO ITAE | 740.51 | 756.24 | +2.12 % |
| MAP settling (min) | 37.08 | 44.68 | +20.50 % |
| CO settling (min) | 32.50 | 30.84 | −5.11 % |

ζ = −Re(p)/|p|. Combined ITAE improves 4.96 %.

**The trade-off that matters**: α = 0.8 reduces accumulated error but **increases peak deviation** under disturbance (MAP +4.77 %, CO +16.43 %). A gentler controller responds more slowly at the onset. **Better ITAE does not mean better everything.**

### Was detuning necessary?
**For Cross, no** — α = 1 already sat at 66 % of the stability limit. It was applied for damping and ITAE, not for stability. **For Diagonal, yes** — it was a survival requirement (f ≤ 0.59). Same technique, different status.

---

## 8. Disturbance Rejection

Elastance drops 10 %. Without control MAP falls 2.18 and CO falls 5.11, **and neither recovers**.

| Metric | MAP (base → α 0.8) | CO (base → α 0.8) |
|---|---|---|
| Peak deviation | 1.614 → 1.691 | 1.351 → 1.573 |
| ITAE (raw) | 22.16 → 21.65 | 19.82 → 20.03 |
| ITAE (1-min moving average) | 555.22 → **525.42 (−5.37 %)** | 541.92 → **520.08 (−4.03 %)** |
| Post-disturbance mean | 109.96 → 109.93 | 160.03 → 159.99 |

Cross recovers in 8.1 / 5.2 min with offset −0.05 / +0.01. Diagonal under the same disturbance either oscillates (f = 1) or needs 13.7 / 101.6 min (f = 0.43).

### Redefining settling time
With σ ≈ 0.33–0.36, a standard "within ±2 %" test **never terminates cleanly** — noise keeps crossing the band. Two fixes:

1. Widen the band to **`max(2 % of step, 3σ)`**.
2. Judge on a **1- or 2-minute moving average**.

**This filter is for analysis only and is not part of the controller.** The changed definition and its justification are stated explicitly in the report.

If asked: *"The standard settling-time definition broke down under measurement noise, so I defined a tolerance band incorporating 3σ and documented that criterion."*

---

## 9. Decoupling

### Static decoupler
Reordering inputs to (DPM, SNP) for Cross pairing:
```
      ⎡  1        −Kₚ₁₂/Kₚ₁₁ ⎤   ⎡  1        1.9251 ⎤
D =   ⎢                      ⎥ = ⎢                  ⎥
      ⎣ −Kₚ₂₁/Kₚ₂₂     1     ⎦   ⎣ −0.4150     1    ⎦
```
`Kₚ·D = diag(5.5403, 21.5124)`, residual coupling < 1e−10. **Steady-state interaction can be removed completely.**

But the effective gain changes by 1.8–2.2×, so **the controller must be retuned** (K changed, therefore Kc must change). Adding the decoupler without retuning pushes overshoot to 40 %.

### Dynamic decoupler — not implementable
```
D₁₂(s) = −G₁₂/G₁₁ = 1.9251 · (2.4277s+1)/(0.78975s+1) · e^(+0.7522s)
D₂₁(s) = −G₂₁/G₂₂ = −0.4150 · (0.68928s+1)/(5.1635s+1) · e^(−1.0845s)
```
`D₁₂` requires **`e^(+0.7522s)` — a time advance.** Effective delay = θ₁₁ − θ₁₂ = 1.0478 − 1.8 = **−0.7522 < 0**. It would need future values, so it is **non-causal**. `D₂₁` has positive delay and is realizable.

**Why this happens**: when the path being compensated (G₁₂, θ = 1.8) responds *more slowly* than the path used to compensate (G₁₁, θ = 1.05), the correction must be issued early. **Any attempt to cancel a longer delay using a shorter one hits this wall.** A causal approximation (clipping the negative delay to ~0) is possible but no longer cancels what it was meant to.

### The more important finding — decoupling degrades disturbance rejection

| Design | CO +10: OS / settle | MAP deviation when CO changes | CO deviation under disturbance |
|---|---|---|---|
| **A. No decoupler** | 19.9 % / 9.4 min | 3.77 | **−0.94** |
| B. Static, same tuning | 40.2 % / 14.8 min | 2.66 | −2.15 |
| C. Static + retuned | 15.1 % / 12.9 min | 2.80 | −2.25 |
| D. Diagonal + static + retuned | 10.2 % / 4.7 min | 2.98 | −1.53 |

Gained: 26–29 % less MAP disturbance during setpoint changes.
Lost: **129–139 % worse CO deviation under load disturbance.**

**Why**: when the disturbance hits, DPM naturally raises CO along with MAP — a *helpful* interaction. The decoupler erases that too.

→ **Interaction is not always harmful.** Decision: no decoupler (design A).

---

## 10. Solving Dead Time Structurally — Smith Predictor

### Motivation
The ITAE design passed every clinical criterion, but **CO settling was 9.4 min against a 10 min limit — only 0.6 min of margin.** The cause is the SNP→CO path with **θ/τ = 1.58**. Raising Kc to speed it up drops the MAP loop GM below 2.

→ **The limitation is structural, not a matter of tuning values.**

### Principle
Model the plant as `G(s)·e^(−θs)` and feed back `G(s)(1 − e^(−θs))` applied to the controller output. If the model is accurate, the characteristic equation becomes
```
1 + Gc·G = 0
```
**The delay leaves the loop.** Tuning then uses the delay-free plant: `τI = τ`, `Kc = τ/(K·τc)`, `τc = λτ`.

| λ | Kc (CO/MAP) | CO settle | MAP settle | GM | CO dist. deviation | Criteria violated |
|---|---|---|---|---|---|---|
| 2.0 | 0.0417 / 0.1657 | 12.5 min | 18.1 min | 3.66 | −1.12 | settling, disturbance |
| 1.5 | 0.0556 / 0.2209 | 10.3 min | 16.7 min | 3.18 | −0.99 | settling, disturbance |
| 1.0 | 0.0834 / 0.3314 | 8.5 min | 13.7 min | 2.71 | −0.82 | none |
| 0.75 | 0.1112 / 0.4418 | 8.0 min | 5.3 min | 2.48 | −0.74 | none |
| **0.5** | **0.1668 / 0.6628** | **7.2 min** | **5.1 min** | **2.27** | **−0.63** | **none** |

Smaller λ is faster and rejects disturbance better but erodes GM. **λ = 0.5 is the smallest value that still keeps GM > 2.**

### Against the ITAE design

| Metric | ITAE load PI | Smith (λ = 0.5) |
|---|---|---|
| **CO settling** | 9.4 min | **7.2 min** (margin 0.6 → 2.8 min) |
| MAP settling | 5.4 min | 5.1 min |
| CO overshoot | 19.9 % | 20.9 % |
| MAP overshoot | 9.1 % | 7.3 % |
| **CO deviation under disturbance** | −0.94 | **−0.63 (−33 %)** |
| MAP deviation when CO changes | 3.77 | 4.31 |
| GM (CO / MAP) | 2.61 / 2.13 | 2.27 / 2.56 |

Controller gains were raised **3.6× and 2.2×** while GM stayed above 2. CO overshoot is unchanged because it comes from **interaction**, not from dead time.

### Robustness — predictor delay mismatched by ±20 %

| Model θ | GM | PM | Ms | CO settle | MAP deviation |
|---|---|---|---|---|---|
| × 0.8 | 2.04 / 2.33 | 52 / 56° | 2.06 | 6.7 min | 4.88 |
| exact | 2.27 / 2.56 | 62 / 64° | 1.80 | 7.2 min | 4.31 |
| × 1.2 | 2.07 / 2.46 | 69 / 70° | 2.06 | 7.4 min | 3.88 |

`Ms = 1/min_ω|1 + L(jω)|` — the reciprocal of the shortest distance to −1 on the Nyquist plot; smaller is more robust.

None of the three collapsed, and all settled within the limit. The θ × 0.8 case (model delay underestimated) becomes more aggressive, pushing MAP deviation to 4.88 against a limit of 5. Note that even the "exact" case already contains structural error, since the patient block is not truly FOPDT.

**Weakness**: the predictor embeds a patient model, so it requires a per-patient model to deploy.

---

## 11. Clinical Criteria

Acceptance thresholds taken from the medical literature:

| Item | Threshold |
|---|---|
| Intraoperative hypotension | MAP < 65 mmHg, or 20 % below baseline (myocardial/renal injury risk) |
| Deliberate hypotension | MAP 50–65, or 20–30 % below baseline |
| Blood-pressure measurement accuracy | mean ±5 mmHg, SD 8 mmHg (ANSI/AAMI/ISO 81060-2) |
| Minimum closed-loop SNP controller performance | settling < 10 min, overshoot < 10 mmHg, steady-state ±5 mmHg |
| Maximum infusion | SNP ≤ 10, DPM ≤ 10 µg/kg/min |

| Criterion | ITAE load PI | Smith (λ = 0.5) | Result |
|---|---|---|---|
| Settling ≤ 10 min (CO/MAP) | 9.4 / 5.4 | **7.2 / 5.1** | both pass |
| MAP overshoot ≤ 10 mmHg | 0.27 | **0.22** | both pass |
| MAP steady-state error ≤ 5 | ≤ 0.05 | ≤ 0.05 | both pass |
| MAP minimum ≥ 65, within 20 % | 116.2 | 115.7 | both pass |
| Max infusion ≤ 10 | 0.81 / 2.23 | 1.77 / 2.82 | both pass |
| GM > 2 (CO/MAP) | 2.61 / 2.13 | 2.27 / 2.56 | both pass |
| MAP deviation ≤ 5 on CO change | 3.77 | 4.31 | both pass |
| Peak disturbance deviation (MAP/CO) | −1.21 / −0.94 | **−1.15 / −0.63** | Smith better |

Both designs pass everything; Smith carries more margin on settling and disturbance.

---

## 12. Assignment Questions

**Q1 — Was detuning necessary?**
> Not for Cross: at α = 1 the design sat at 66 % of the stability limit. α = 0.8 was applied to raise damping from 0.24 to 0.45 and cut combined ITAE by 4.96 %. For Diagonal it was mandatory — gains had to drop below 0.59× and settling still degraded to 28.6 min.

**Q2 — Is MV-SISO sufficient?**
> Under Cross pairing, yes. MAP 110 and CO 160 were tracked simultaneously with offset under 0.05. Diagonal was unstable. Adding a Smith predictor widens the settling margin to 5.1–7.2 min.

**Q3 — Should decoupling be used?**
> No. Steady-state decoupling works perfectly, but (a) the dynamic D₁₂ requires a time advance and is non-causal, and (b) even the static decoupler worsens CO disturbance deviation by 1.6–2.4×. The 21–29 % reduction in setpoint cross-coupling does not justify losing disturbance performance.

**Q4 — What further work is needed?**
> Stronger anti-windup for input saturation; robustness to patient-to-patient parameter variation (drug sensitivity varies widely); constraint-aware control such as **MPC**; dopamine's dose-dependent nonlinearity; and testing over a wider setpoint range.

---

## 13. Code Map

### Analysis scripts (`02.MATLAB_Code/`)

| Stage | Scripts | Purpose |
|---|---|---|
| 1. Raw data | `Export_Raw_Data`, `Verify_Raw_Data` | organize CSV/MAT, integrity check |
| 2. Identification | `FOPDT_identification` → `FOPDT_evaluation` → `FOPDT_validation` → `SOPDT_identification` | least-squares fit → goodness of fit → +5 validation → second-order comparison |
| 3. Design | `RGA_analysis` → `PI_tuning` → `SISO_Stability_analysis` → `Stability_analysis` → `Feasible_region` | RGA/NI → ITAE PI → single- and multi-loop poles → attainable region |
| 4. Closed loop | `Closedloop_performance`, `Closedloop_noise_evaluation`, `Closedloop_disturbance_performance`, `Closedloop_disturbance_filtered` | tracking and disturbance metrics, noise-adjusted criteria |
| 5. SISO comparison | `Run_SISO_Comparison` → `SISO_Comparison_Performance`, `Run_SISO_Feasible` | demonstrate single-loop limits |
| 6. Detuning | `Run_Detuning_Study` → `Detuning_Performance` → `Detuning_Stability`, `Run_Detuning_Disturbance` → `Detuning_Disturbance_Performance` | α sweep → scoring → pole tracking |
| 7. Final | `Create_Final_Models` → `Verify_Final_Models`, `Decoupling_Analysis` | build and re-verify final models, decoupling study |
| 8. Settings | `Export_Simulation_Settings` | record solver, noise, saturation, step settings |

`Run_*` scripts re-run Simulink and overwrite `01.Raw_Data`. To inspect existing results, run only the analysis scripts.

### Alternative script set (`11.Received_Code/`)

An independent set targeting the same plant under different conditions (targets MAP 119 / CO 135; validation amplitudes 0.7 and 2). Useful as a contrast in design philosophy.

| File | Purpose | Technique worth noting |
|---|---|---|
| `Stage1_ModelIdentification.m` | two step tests → four FOPDT models + RGA | nine-point initial-guess grid; θ confined to [0, 8] by sigmoid; K separated into linear least squares |
| `Stage1_IndependentValidation.m` | validate the frozen model at amplitude 0.7 | written as a function so the base workspace stays clean; block parameters compared with `isequaln` before and after to **prove the model was restored** |
| `Stage1_IndependentValidation_Input2.m` | same validation at amplitude 2 | second check added after reviewing the 0.7 results |
| `Stage1_OffsetValidation.m` | test a fixed +0.0409 offset on DPM→MAP | **the code states in its own header that this is not independent validation** |
| `Stage2_SISO_MVSISO.m` | two-loop PI simulation without Simulink | each FOPDT path integrated as a state with exact discretization `a = exp(−dt/τ)`; delay by interpolating the input history; conditional-integration anti-windup |
| `Stage2_Stability.m` | `allmargin` plus Padé orders 2/4/6 | exact-delay MIMO margins **and** approximated poles, cross-checked |
| `Stage2_PatientTest.m` | **builds the closed-loop Simulink model from code** | `add_block`/`add_line` assemble PI, saturation, back-calculation anti-windup, and an open/closed-loop switch |
| `Stage2_Detuning.m` | five tuning variants × with/without disturbance | per-loop weakening **isolates which loop is responsible** |
| `Stage2_Decoupling.m` | none / static / dynamic decoupling | negative delay clipped by `max(delay, 1e−6)` for causality; saturation relocated downstream of the decoupler |

### Working habits worth copying
1. **Declare the validation protocol before running it** — a `cfg` struct records model, parameters, their source, evaluation window, interpolation method, error definition, MATLAB version, and installed products. Nothing is left to memory.
2. **Never mutate the original** — parameters are overridden only through `Simulink.SimulationInput`, and restoration is asserted afterward.
3. **Preserve random state** — `priorRng = rng; onCleanup(@() rng(priorRng))` keeps a validation run from disturbing the workspace RNG stream.
4. **Checkpoint to disk** — `RUN_STATUS.txt` cycles through STARTED / PARTIAL n/2 / COMPLETED, so a crash still leaves a record of how far it got.
5. **Write down the limitations in the code** — an honest comment protects you later.

---

## 14. Review Questions

**Describe the project in one sentence.**
> Using a Simulink simulated-patient model, I identified a 2×2 process where two drug inputs move two physiological outputs, selected the loop pairing with RGA and closed-loop pole analysis, then designed and validated ITAE-based multivariable PI control.

**How was Cross pairing justified, and was RGA enough?**
> λ₁₁ = 0.444 vs λ₁₂ = 0.556 slightly favored Cross, but both are far from 1, so interaction was strong either way. NI was positive for both and could not decide. Closing both loops and extracting poles with a 3rd-order Padé gave Diagonal max Re = +0.177 (unstable) and Cross −0.143 (stable). **RGA screened; stability analysis decided.**

**All four single loops were stable — why does closing both destabilize one pairing?**
> Because the characteristic equation gains the **`−G₁₂G₂₁Gc₁Gc₂` interaction term**. Under Diagonal, SNP→CO has the largest gain (+12), so raising SNP to lower MAP pushes CO hard; the CO loop cuts DPM in response, which lowers MAP further. The loops drive each other into sustained oscillation.

**Why ITAE, and why the load correlation rather than setpoint?**
> ITAE weights error by time, penalizing lingering error and producing a well-damped, conservative controller — appropriate for a drug pump. And the real disturbance in surgery is bleeding or changing anesthetic depth, not setpoint changes, so the load correlation fits the problem.

**Direct synthesis had better single-loop margin — why abandon it?**
> Its single-loop GM was 3.14 versus 2.13, but with both loops closed its CO settling was 11.1 min against 9.4 min for ITAE load. When interaction inflates the apparent gain by 1.8×, the gentler integral action wins. **It is a concrete demonstration that single-loop margin does not predict multivariable performance.**

**Why no derivative term?**
> Measurement noise at σ ≈ 0.33–0.36 would be amplified into pump-command jitter, and with θ/τ = 1.3–1.6 the predictive value of derivative action is small.

**Was detuning required?**
> Not for Cross — at α = 1 it already sat at 66 % of the stability limit. It was applied to raise damping from 0.24 to 0.45 and cut combined ITAE by 4.96 %, accepting a larger peak deviation under disturbance as the trade-off.

**Why was decoupling rejected?**
> Static decoupling worked exactly (residual coupling < 1e−10), but the dynamic D₁₂ needs `e^(+0.75s)` — a time advance — because the compensated path is slower than the compensating one. More decisively, **even the static decoupler more than doubled CO deviation under disturbance**, since it also removes the helpful interaction where DPM raises CO during a disturbance.

**Why redefine settling time?**
> Measurement noise kept crossing the ±2 % band so the standard definition never terminated. I widened the tolerance to `max(2 % of step, 3σ)` and judged on a moving average, keeping that filter in the analysis only, never in the controller.

**How do you know the model is right?**
> Identification RMSE was 0.99–1.10× the measurement noise standard deviation, meaning the unexplained part is at the noise floor. I validated on a different step size not used for fitting and got R² ≥ 0.99, and moving to SOPDT improved RMSE by only ~0.0001, so FOPDT was the right order.

**Why do input constraints matter so much here?**
> Infusion rates cannot be negative. Lowering MAP with a single loop would require negative DPM, so the target is unreachable and the integrator winds up. I therefore checked feasibility with `Δu = K⁻¹Δy` before testing, and added back-calculation anti-windup after the saturation block.

**Why consider a Smith predictor?**
> The ITAE design passed every clinical criterion but left only 0.6 min of settling margin on CO. The cause was the SNP→CO dead time (θ/τ = 1.58), and raising Kc dropped MAP-loop GM below 2 — a structural limit, not a tuning one. Moving the delay outside the loop gave 7.2 min settling and 33 % less disturbance deviation.

**How does this connect to industrial process control?**
> The workflow is identical to any coupled multivariable process: model from data, validate on held-out data, quantify interaction to assign loops, then tune under real constraints and noise. It maps directly onto equipment control where temperature, flow, and pressure interact, or onto deciding which knob owns which output when a recipe changes.

**What are the limitations?**
> It is a linear model of one patient, while real drug sensitivity varies widely between patients. The zero lower bound prevented decreasing-step tests, and the setpoint range was only partially explored. Clinical applicability was never validated. The next steps are constraint-aware control (MPC) and per-patient adaptation.

---

## 15. Glossary

| Term | Meaning | Here |
|---|---|---|
| MV / CV | manipulated / controlled variable | SNP, DPM / MAP, CO |
| FOPDT | first-order plus dead time | chosen for all four paths |
| RGA | relative gain array, interaction measure | λ = 0.444 / 0.556 |
| NI | Niederlinski Index; negative ⇒ unstable (necessary) | both positive, inconclusive |
| MV-SISO | two SISO PI loops run simultaneously | tracked both targets |
| IAE / ISE / ITAE | error integrals | ITAE is time-weighted, penalizing long tails |
| GM / PM | gain / phase margin | criteria GM > 2, PM > 30° |
| Padé approximation | rational approximation of dead time | orders 1·2·3 (or 2·4·6) agreed |
| Windup | integrator accumulation during saturation | back-calculation, conditional integration |
| Damping ratio ζ | −Re(p)/\|p\| | 0.24 → 0.45 at α = 0.8 |
| Ms | 1/min\|1+L(jω)\|, robustness measure | 1.80 for Smith λ = 0.5 |
| Smith predictor | moves dead time outside the loop | CO settling 9.4 → 7.2 min |
| Time advance | e^(+θs), requires future values | why the dynamic decoupler fails |

---

## 16. Reproducibility

MATLAB / Simulink R2026a, ode45 variable step, RelTol 1e−3, AbsTol 1e−6.
Noise seeds fixed (MAP 100, CO 231), so every run shares the same noise and design differences are attributable to tuning alone.
The final tracking and disturbance models were re-run and confirmed to reproduce the stored time, MAP, and CO records.
The original `cpc_drug.mdl` is preserved unmodified; control models are saved as separate files.
