# Binary Distillation Simulator (MATLAB)

I built this to practice the preliminary design of a binary distillation column: McCabe-Thiele stepping plus the Fenske-Underwood-Gilliland shortcut, with Antoine-based VLE. The demo case is a benzene-toluene separation at 1 atm.

## What it does

Given a feed composition, distillate and bottoms specs, feed condition and reflux ratio, it computes the minimum stages (Fenske), the minimum reflux (Underwood), the stages at operating reflux (Gilliland), the McCabe-Thiele stage count with the feed stage, and draws the diagram.

## Demo case

Benzene-toluene at 1 atm, relative volatility 2.45. Feed 50 mol% benzene, saturated liquid. Distillate 95%, bottoms 5%. R = 1.5 x Rmin.

| Result | Value |
|---|---|
| Nmin (Fenske) | 6.57 |
| Rmin | 1.14 |
| R | 1.71 |
| N (Gilliland) | 12.81 |
| N (McCabe-Thiele) | 12, feed stage 6 |

Design: 13 theoretical stages including the reboiler, that is 12 trays plus a reboiler. McCabe-Thiele and Gilliland agree within one stage.

![McCabe-Thiele diagram](distillation.png)

## How to run

Base MATLAB only, no toolboxes. From this folder, run:

```
distillation_sim
```

It prints the results and saves the diagram as `mccabe_thiele_benzene_toluene.png`. Edit the demo case values at the top of `distillation_sim.m` to try other cases.

## IPA-water azeotrope extension

The same tool now also handles a strongly non-ideal system: IPA-water at 1 atm, with Wilson activity coefficients. This is the separation from my capstone, where I designed an IPA-water two-column pressure-swing distillation in Aspen Plus RadFrac. Run it with:

```
ipa_water_azeotrope
```

It prints the azeotrope, checks the curve against published VLE points, and runs two McCabe-Thiele cases. Fenske and Underwood need a constant relative volatility, so they do not apply here, and R is set directly (R = 3.0).

| Result | Value |
|---|---|
| Azeotrope | x = 0.6850 IPA, T = 80.40 degC |
| Literature azeotrope | x = 0.685 IPA (87.7 wt%), T = 80.4 degC |
| Case A: xD = 0.65, below the azeotrope | 5 stages incl. reboiler, feed stage 4 |
| Case B: xD = 0.90, above the azeotrope | stalls at x = 0.971 after 16 stages, feed stage never reached |

Case B is the point: above the azeotrope the equilibrium curve lies below y = x, so each stage enriches the liquid instead of stripping it, and the profile stalls. One column cannot cross the azeotrope, which is why the capstone used pressure-swing distillation.

![IPA-water y-x diagram](preview_ipa_water_yx.png)

![IPA-water T-x-y diagram](preview_ipa_water_txy.png)

The two figures above are Python previews of the same data (see `validate_ipa.py`); run `ipa_water_azeotrope.m` in MATLAB to produce `ipa_water_yx.png` and `ipa_water_txy.png`.

### Wilson parameters

The Wilson energy parameters were fitted to the azeotrope itself, the best-established point in the literature: at the azeotrope, gamma_IPA = P / Psat_IPA and gamma_water = P / Psat_water, which gives two equations for the two parameters. Fitted values: lambda12 - lambda11 = 4543.8 J/mol, lambda21 - lambda22 = 5004.9 J/mol (molar volumes 76.5 and 18.0 cm3/mol). Antoine constants (mmHg, degC): IPA A = 8.87829, B = 2010.33, C = 252.636; water A = 8.07131, B = 1730.63, C = 233.426.

Validation against the published 101.3 kPa VLE compilation: the azeotrope matches exactly (x = 0.6850 vs 0.685, T = 80.40 vs 80.4 degC). Away from the azeotrope the two-parameter Wilson model is approximate: at x = 0.095 it gives y = 0.476 vs 0.487 and T = 83.85 vs 82.3 degC; at x = 0.354, y = 0.553 vs 0.589 and T = 81.50 vs 80.8 degC. Two of the compiled high-IPA points (x = 0.803, y = 0.724 and x = 0.901, y = 0.798) are not used in the fit because they are thermodynamically inconsistent with the Antoine vapor pressures: at x = 0.901, gamma_IPA would have to be below 1, which cannot happen in a minimum-boiling (positive-deviation) system.

## Notes

The numbers were cross-checked with an independent Python implementation (see `validate_numerics.py`). I ran the script in MATLAB and the figure above is the MATLAB output. The methods here are the same preliminary-design methods I used when scoping my capstone, an IPA-water two-column pressure-swing distillation designed in Aspen Plus RadFrac. This tool does not reproduce those Aspen results.

## Next steps

- Extend the azeotrope demo to the pressure-swing case: recompute the VLE at a second pressure, show the azeotrope shifting, and scope the two-column sequence from the capstone.

## Files

- `distillation_sim.m`, main script
- `distillation_sim_file.m`, everything in one file, run it on its own
- `antoine_psat.m`, `vle_curve.m`, Antoine vapor pressure and equilibrium curve
- `fenske_min_stages.m`, `underwood_min_reflux.m`, `gilliland_stages.m`, FUG shortcut
- `mccabe_thiele.m`, stage stepping
- `plot_mccabe_thiele.m`, diagram
- `validate_numerics.py`, independent Python cross-check of the numbers
- `distillation.png`, the McCabe-Thiele diagram from my MATLAB run
- `ipa_water_azeotrope.m`, IPA-water azeotrope demo (main script for the extension)
- `wilson_gamma.m`, `ipa_water_vle.m`, Wilson activity coefficients and IPA-water VLE
- `ipa_mccabe_thiele.m`, stage stepping with a stage cap and pinch detection
- `plot_ipa_vle.m`, y-x and T-x-y diagrams for the IPA-water system
- `validate_ipa.py`, independent Python cross-check of the IPA-water numbers
- `preview_ipa_water_yx.png`, `preview_ipa_water_txy.png`, Python previews of the IPA-water diagrams
