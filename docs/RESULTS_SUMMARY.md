# Results summary (for writing)

Two-asset HANK of Kaplan, Moll and Violante (KMV, 2018), Poland against the USA. Table names are files
in `output/article_tables/`; § = `DECISIONS.md`. Frozen on 2026-12-28, git tag `step2-frozen-2026-12-28`.

**Economies.** S0: KMV's published chain. S1: USA, our estimate on KMV's targets. **S2: Poland with
exactly the parameters of S1 (main).** S3: Poland recalibrated. Version A (main): households
choose hours. Version C: a union sets hours and wages are sticky.

## 1. Main numbers (version A, general equilibrium)

| | KMV (2018) | S0 | S1 USA | S2 Poland | S2 − S1 | 95% interval, main (b) |
|---|---|---|---|---|---|---|
| Quarterly MPC out of $500, % | 16 | 17.7 | 15.3 | 13.3 | **−1.96 pp** | [−4.24, +0.33] |
| Direct effect, % of the change in C | 19 | 24.4 | 26.8 | 30.9 | **+4.07 pp** | [+0.02, +8.13] |
| Elasticity of C | −2.93 | −2.73 | −2.58 | −2.48 | **−3.7%** | [−8.0%, +0.6%] |
| Indirect effects, % | 81 | 75.6 | 73.2 | 69.1 | −4.07 pp | – |

Tables: `headline.tex`, `decomposition.tex`, `uncertainty.tex`.

## 2. What may be written

1. **KMV's main claim holds with the Polish process:** indirect effects exceed 50% in every economy
   (52–80%; lowest, 52–53%, when all profits go to the illiquid account). *This was not a criterion fixed in advance.* (`verdict.tex`)
2. **MPC: "we do not distinguish Poland from the USA."** Interval (b) contains 0; so does (a),
   Poland only: [−4.01, +0.09]. (§37.19)
3. **Direct effect: "larger in Poland", always with the caveat:** *the interval excludes zero by only
   0.02 pp and includes it in both sensitivity versions* ([−0.12, +8.27] and [−0.08, +8.23]).
4. **By the thresholds fixed in advance** (direct < 5 pp, MPC < 2 pp, elasticity < 10%, all three) the
   verdict **"depends on the version and on the calibration"**. (`verdict.tex`, §37.12–37.14)

| comparison, GE | MPC, pp | direct, pp | elasticity | verdict |
|---|---|---|---|---|
| A, parameters of S1 (main) | −1.96 | +4.07 | −3.7% | similar, by 0.04 pp |
| A, parameters of S0 | −2.27 | +4.95 | +0.3% | different |
| C | −2.32 | +3.66 | −5.8% | different |

"Not distinguished" does not mean "equal": the intervals also reach past the 2 pp and 5 pp thresholds.

## 3. Where the difference comes from

- **The transitory shock z₁** gives −1.78 of −1.96 pp of the MPC and +3.48 of +4.07 pp of the direct effect.
  The persistent shock z₂ alone gives about zero. (`shocks.tex`)
- **Mechanism:** with Polish z₁ fewer households are within ±$1,000 of zero liquid wealth
  (40.2% against 46.7%).
- **Recalibration (S3)** leaves −0.51 pp of the MPC and +0.65 pp of the direct effect. Partly by
  construction: S3 has the same wealth targets as S1. (§37.18)
- **Method matters more than the country.** From KMV's published chain to Poland the MPC falls by
  8.86 pp; the country is 2.27 pp of it. Compare Poland with S1, never with KMV's published
  numbers. (`method.tex`)

## 4. Robustness of S2 − S1

| | MPC, pp | direct, pp | elasticity |
|---|---|---|---|
| main | −1.96 | +4.07 | −3.7% |
| 13 points for z₁ | −1.96 | +4.05 | −3.8% |
| 160 points for illiquid assets | −1.94 | +3.93 | −3.6% |
| S0 parameters / version C | −2.27 / −2.32 | +4.95 / +3.66 | +0.3% / −5.8% |
| Poland, solution (d): fast z₁ | **−5.07** | **+8.08** | −7.0% |
| Poland, solution (a): KMV's literal procedure | −1.21 | +1.36 | +1.4% |
| all profits to the illiquid account, ω = 1 | −0.01 | −0.28 | −3.7% |
| ω = 0.1 | −0.79 | +2.56 | −1.3% |

- **Grids do not matter.** S0 on 160 points: MPC −0.05 pp, direct effect −0.13 pp. (`grid_a.tex`)
- **The chosen solution for Poland does.** With (d) the MPC difference lies *outside* the 95% interval. (d) is Poland's
  best start out of sample, but β₁ is near its bound and its chain overstates the variance of one-year changes by 9.5%.
- **(a) mixes country and method:** the USA was not estimated that way. In partial equilibrium its difference is +0.27 pp.
- **ω = 1: no difference,** but liquid wealth is then 0.04 of annual GDP (S1: 0.27); nothing was recalibrated.
  The direct effect is 48% there, KMV report 22%; not explained.
- **Do not write "the same direction everywhere".** Write: "in all general-equilibrium comparisons except ω = 1".

Table: `robustness_s2.tex`, §37.21.

## 5. Caveats to state

- **The intervals do not cover the calibration, the choice of version, or the discretisation error.**
  They are local: they describe the neighbourhood of one estimate. The covariance between
  countries is set to zero, and for the USA GRID's year-to-year variability is applied to KMV's targets.
- **λ₁, β₁, σ₁ are nearly collinear** (correlations 0.96–0.99); one direction gives 78% of the variance
  of the MPC difference. (§37.17)
- **The same sign in most comparisons is not independent evidence:** they share the same two
  estimated processes.
- **S1 misses two of three hand-to-mouth targets** (−4.6, −2.7, −3.5 pp; tolerance ±3). These targets are
  values of KMV's *model*, never "data". (`calibration.tex`, `bands.tex`)
- **Six criteria were loosened after seeing results**, all before S2. (`loosened.tex`, §37.11)
- **Annual earnings variance in the model is 36–37% below the chain,** almost equally in both
  countries; it comes from KMV's scaling by 1.85. Version C does not have it. (`earnings_model.tex`)
- **The quarterly chains miss the kurtosis of one-year changes by about −16%** in both countries. (`chains.tex`)
- **Not computed:** hand-to-mouth targets as exact mass at zero (depends on the grid), Polish
  wealth (S4; data list in `docs/S4_DATA_NEEDED.md`). Sticky wages are version C.

## 6. Other tables

Processes: `params.tex`, `fit.tex`. Calibration: `calibration.tex`. Figure: `irf.pdf`.
Supplement: `robustness_s2.tex`, `bands.tex`, `chains.tex`, `earnings_check.tex`, `loosened.tex`.
