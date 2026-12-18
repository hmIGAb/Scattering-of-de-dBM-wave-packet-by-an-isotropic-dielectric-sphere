# Scattering-of-de-dBM-wave-packet-by-an-isotropic-dielectric-sphere
# Electromagnetic Scattering by a Sphere

This repository contains MATLAB code for computing the electric and magnetic fields of electromagnetic waves scattered by a sphere, as well as the corresponding scattering, absorption, and extinction energy efficiencies.

## Main Files

| File | Description |
|---|---|
| `dBM_EnergyEfficiency.m` | Computes the differential and total scattering, absorption, and extinction energy efficiencies for a dBM wave packet using time-domain field integration. |
| `dBM_EnergyEfficiency_Parseval.m` | Computes the differential and total scattering, absorption, and extinction energy efficiencies for a dBM wave packet using Parseval's theorem. |
| `dBM_Esca.m` | Computes the electric and magnetic fields of the scattered signal for a given observation direction, specified by the angles \((\theta,\phi)\), for a dBM wave packet. |
| `Pulse_Efficiency` | Computes the differential and total scattering, absorption, and extinction energy efficiencies for a plane wave modulated by a Gaussian pulse. |
| `PW_Efficiency` | Computes the differential and total scattering, absorption, and extinction energy efficiencies for a monochromatic plane wave. |

## Supporting Functions

The following MATLAB functions are required by the main scripts.

| File | Description |
|---|---|
| `fun_dP_mn.m` | Computes the derivative of the associated Legendre polynomials. |
| `fun_parameters.m` | Constitutive parameters of the sphere. |
| `fun_Fsmn_Gsmn.m` | Computes the angle-dependent functions. |
| `fun_P_mn.m` | Computes the associated Legendre polynomials. |
| `fun_Zetan.m` | Computes the function \(\zeta_n(x) = \frac{1}{x}\frac{d}{dx}[xz_n(x)]\), where \(z_n(x)\) is a spherical Bessel function. |
| `fun_Zn.m` | Computes the spherical Bessel functions. |
| `TInAndScaCoeff.m` | Computes the scattering and internal-field coefficients for a homogeneous, isotropic, dielectric-magnetic sphere. |
| `TSingleISO.m` | Computes the scattering coefficients for a homogeneous, isotropic, dielectric-magnetic sphere. |

All supporting functions must be available in the MATLAB path when running the main scripts.



