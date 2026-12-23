# Cryogenic Cooling Channel with Convection and Radiation

Steady-state 2-D temperature field in a solid block containing a helium cooling channel. The model demonstrates conjugate heat transfer relevant to HTS magnet or cryogenic system cooling.

## Geometry
- Outer solid: 8 mm × 8 mm
- Internal channel: 4 mm × 4 mm (centered)
- Coolant temperature: 20 K
- Solid thermal conductivity: 15 W/m·K (steel-like)

## Boundary Conditions
- Top outer surface: radiative exchange with surroundings  
  q_rad = ε σ (T_sur^4 - T^4)  
  (ε = 0.2, T_sur = 300 K)
- Channel walls: convection  
  q_conv = h (T - T_fluid)  
  (h = 500 W/m²·K)
- Remaining outer surfaces: insulated

## Governing Equation
Steady heat conduction in the solid:  
div(k grad T) = 0

## Results
Peak solid temperature and rise above coolant are reported after convergence.

![Temperature field with radiation BC](cryo_cooling_channel.png)

## Key Observations
- Radiation provides a distributed heat load that is balanced by channel cooling.
- Lower emissivity or a colder surrounding temperature sharply reduces the heat leak.
- Symmetric Jacobi iteration plus explicit left-right averaging removes directional bias.

## How to Reproduce
MATLAB finite-difference script using Gauss-Seidel/Jacobi updates on an 81×81 grid. Channel walls use mixed (Robin) boundary conditions.
