# Gravitational Wave Simulation Project

## Overview
This project implements computational models to simulate gravitational wave phenomena based on Einstein's general relativity theory. The simulation demonstrates the spatial deformations and ripple effects that propagate through spacetime when two massive bodies merge. The implementation is provided in both Python and MATLAB.

## Project Description
The codebase models the behavior of test particles positioned sufficiently far from a gravitational source such that the source's mass produces negligible direct influence. When unit mass test particles are arranged in a circular configuration (radius = 2) with gravitational waves propagating along the z-axis, the system exhibits two distinct polarization modes: cross polarization and plus polarization.

### Theoretical Foundation
This simulation is grounded in Einstein's general relativity theory and illustrates:
- Spacetime curvature induced by massive bodies
- Gravitational wave propagation through space
- The resulting deformation patterns observed by distant observers

## Implementation Details

### Core Functions
The codebase comprises four primary functions:
1. **Spherical Particle Generator** - Creates the initial configuration of test particles
2. **Cross Polarization Simulator** - Models cross-polarization wave behavior
3. **Plus Polarization Simulator** - Models plus-polarization wave behavior
4. **Primary Execution Method** - Orchestrates the overall simulation workflow

### MATLAB Implementation
**File:** `Gravitational_effect_animation.m`

- **Execution:** Run the main script directly; no parameters required
- **Function Calls:** Automatically invokes two supporting functions:
  - `binarySystemGIF` - Generates animation frames for binary system dynamics
  - `deformationGIF` - Generates animation frames for spacetime deformation

### Python Implementation
**File:** `gravitationalWave.py`

- **Execution:** Execute the complete script
- **User Input:** The program prompts for polarization mode selection:
  - Enter `+` for plus polarization
  - Enter `x` for cross polarization
- **Output:** Displays the corresponding gravitational wave propagation visualization

## Getting Started
1. Choose your preferred implementation (MATLAB or Python)
2. Execute the respective main file
3. Follow the on-screen prompts (Python only)
4. View the generated visualizations