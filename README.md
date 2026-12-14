# Binary Distillation Simulator (MATLAB)

I built this to practice preliminary distillation design: McCabe-Thiele stepping plus the Fenske-Underwood-Gilliland shortcut, with Antoine-based VLE. My demo case is benzene-toluene at 1 atm.

## What it does

Given a feed composition, distillate and bottoms specs, feed condition, and reflux ratio, it computes the minimum stages (Fenske), minimum reflux (Underwood), stages at operating reflux (Gilliland), and the McCabe-Thiele stage count with the feed stage. It also draws the diagram.

## Demo case

Benzene-toluene at 1 atm, relative volatility 2.45. Feed 50 mol% benzene, saturated liquid. Distillate 95%, bottoms 5%. R = 1.5 x Rmin.

| Result | Value |
|---|---|
| Nmin (Fenske) | 6.57 |
| Rmin | 1.14 |
| R | 1.71 |
| N (Gilliland) | 12.81 |
| N (McCabe-Thiele) | 12, feed stage 6 |

So my design is 13 theoretical stages including the reboiler, meaning 12 trays plus a reboiler. McCabe-Thiele and Gilliland agree within one stage, which is what I wanted to see.

![McCabe-Thiele diagram](distillation.png)

## How I run it

Base MATLAB only, no toolboxes. From this folder:

```
distillation_sim
```

It prints the results and saves the diagram. I edit the values at the top of `distillation_sim.m` to try other cases.

## IPA-water azeotrope extension

I later extended the tool to IPA-water at 1 atm, with Wilson activity coefficients, because that is the separation from my capstone. In my capstone I designed a two-column pressure-swing train in Aspen Plus to get past this azeotrope, and I wanted to see the limit with my own code.

```
ipa_water_azeotrope
```

Fenske and Underwood need constant relative volatility, so they do not apply here. I set R = 3.0 directly.

| Result | Value |
|---|---|
| Azeotrope | x = 0.6850 IPA, T = 80.40 C |
| Literature azeotrope | x = 0.685 IPA (87.7 wt%), T = 80.4 C |
| Case A: xD = 0.65, below the azeotrope | 5 stages incl. reboiler, feed stage 4 |
| Case B: xD = 0.90, above the azeotrope | stalls at x = 0.971 after 16 stages |

Case B is the point. Above the azeotrope the equilibrium curve is below y = x, so each stage enriches the liquid instead of stripping it, and the profile stalls. One column cannot cross the azeotrope, which is why my capstone used pressure-swing distillation.

![IPA-water y-x diagram](ipa_water_yx.png)

![IPA-water T-x-y diagram](ipa_water_txy.png)

These two figures are my MATLAB output from `ipa_water_azeotrope.m`.

### Wilson parameters

I fitted the Wilson parameters to the azeotrope itself, since it is the best-established point in the literature. At the azeotrope, gamma_IPA = P / Psat_IPA and gamma_water = P / Psat_water, which gives me two equations for the two parameters. My fitted values: lambda12 - lambda11 = 4543.8 J/mol and lambda21 - lambda22 = 5004.9 J/mol, with molar volumes 76.5 and 18.0 cm3/mol. Antoine constants (mmHg, C): IPA A = 8.87829, B = 2010.33, C = 252.636; water A = 8.07131, B = 1730.63, C = 233.426.

The azeotrope matches the literature exactly. Away from it, my two-parameter Wilson model is approximate. At x = 0.095 I get y = 0.476 vs 0.487 published, and at x = 0.354 I get y = 0.553 vs 0.589. I left two published high-IPA points out of the fit because they are not consistent with the Antoine vapor pressures. At x = 0.901, gamma_IPA would have to be below 1, which cannot happen in a minimum-boiling system.

## Notes

I cross-checked my numbers with Python scripts (`validate_numerics.py` and `validate_ipa.py`). The methods here are the same preliminary methods I used to scope my capstone. This tool does not reproduce my Aspen Plus results, and I do not claim it does.

## Next step I want to do

Extend the azeotrope demo to a second pressure, show the azeotrope shifting, and scope the two-column sequence from my capstone.

## Files

- `distillation_sim.m`: main script
- `distillation_sim_file.m`: everything in one file
- `antoine_psat.m`, `vle_curve.m`: Antoine vapor pressure and equilibrium curve
- `fenske_min_stages.m`, `underwood_min_reflux.m`, `gilliland_stages.m`: FUG shortcut
- `mccabe_thiele.m`: stage stepping
- `plot_mccabe_thiele.m`: diagram
- `ipa_water_azeotrope.m`: IPA-water demo
- `wilson_gamma.m`, `ipa_water_vle.m`: Wilson coefficients and IPA-water VLE
- `ipa_mccabe_thiele.m`: stage stepping with a stage cap and pinch detection
- `plot_ipa_vle.m`: y-x and T-x-y diagrams
- `validate_numerics.py`, `validate_ipa.py`: my Python cross-checks
- `distillation.png`, `ipa_water_yx.png`, `ipa_water_txy.png`: my MATLAB figures
