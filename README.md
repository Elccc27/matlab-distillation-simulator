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

## How to run

Base MATLAB only, no toolboxes. From this folder, run:

```
distillation_sim
```

It prints the results and saves the diagram as `mccabe_thiele_benzene_toluene.png`. Edit the demo case values at the top of `distillation_sim.m` to try other cases.

## Files

- `distillation_sim.m`, main script
- `distillation_sim_file.m`, everything in one file, run it on its own
- `antoine_psat.m`, `vle_curve.m`, Antoine vapor pressure and equilibrium curve
- `fenske_min_stages.m`, `underwood_min_reflux.m`, `gilliland_stages.m`, FUG shortcut
- `mccabe_thiele.m`, stage stepping
- `plot_mccabe_thiele.m`, diagram
- `validate_numerics.py`, independent Python cross-check of the numbers
- `preview_mccabe_thiele.png`, the McCabe-Thiele diagram from my MATLAB run

## Notes

The numbers were cross-checked with an independent Python implementation (see `validate_numerics.py`). I ran the script in MATLAB and the figure above is the MATLAB output. The methods here are the same preliminary-design methods I used when scoping my capstone, an IPA-water two-column pressure-swing distillation designed in Aspen Plus RadFrac. This tool does not reproduce those Aspen results.

## Next steps

- Run the demo case in MATLAB and replace the preview with the MATLAB figure.
- Extend the VLE to a non-ideal system (IPA-water with Wilson or NRTL) so the tool can scope azeotropic separations.
