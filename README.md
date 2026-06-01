# Nuclear Thermal Rocket Nozzle Performance Analysis

This project analyzes a simplified nuclear thermal rocket (NTR) propulsion model using MATLAB. The script evaluates how downstream Mach number and the duct friction parameter `fL/D` affect specific impulse ratio, nondimensional thrust ratio, and design-point propulsion sizing.

## Project Overview

The MATLAB script computes:

1. Specific impulse ratio as a function of downstream Mach number `M2`
2. Nondimensional thrust ratio as a function of downstream Mach number `M2`
3. Performance trends over a range of `fL/D` values
4. Design-point inlet area and mass flow rate for a required thrust level

The analysis uses compressible flow relations, isentropic nozzle equations, and simplified nuclear thermal rocket performance assumptions.

## Tools Used

- MATLAB
- Compressible flow relations
- Isentropic nozzle theory
- Parametric analysis
- Engineering visualization

## Main Assumptions

- Hydrogen propellant
- Constant specific heat ratio
- Vacuum nozzle operation
- One-dimensional compressible flow
- Small upstream Mach number approximation

## Files

```text
NTR_Sim.m      Main MATLAB analysis script
figures/       Generated performance plots
README.md      Project description