# Neutrino MSW Propagation in HMXB Stellar Winds – Proof of Concept

**Repository**: Orbital-Phase-Resolved-Neutrino-Flavor-Oscillations  
**Author**: P. M. Deshmukh  
**Date**: March 2025  
**Purpose**: Demonstrate numerical integration of 2-flavor neutrino flavor evolution through a radiation-driven (CAK) stellar wind envelope, modulated by the MSW effect, with binary stability informed by the Param Expansion Response Function (ζ↑).

## Preliminary Results: MSW Modulation in HMXB Winds

We simulated neutrino propagation through a CAK-profile wind surrounding a donor star, incorporating an integrated ζ↑ stability term to scale mass-loss rate.

The survival probability is governed by the effective Hamiltonian:

$$
P_{ee}(L) = 1 - \sin^2(2\theta_{12}) \sin^2\left( \frac{\Delta m^2_{21} L}{4E} + \int V_{\text{MSW}}(\rho_e(x)) \, dx \right)
$$

where the MSW potential is

$$
V_{\text{MSW}} = \sqrt{2}\, G_F\, n_e(x) \quad \text{(in natural units, converted to eV)}
$$

### Key Observations

- **Unitarity Preservation**  
  The RK4 integrator maintains $\sum P_i = 1.000000$ to machine precision across all paths.

- **Flavor Conversion**  
  At small impact parameter ($b = 50\, R_{\rm donor}$), $P_{ee}$ drops to ≈ **0.416** → clear MSW resonance signature due to high matter density near the star.  
  As $b$ increases (neutrinos passing farther from the donor), $P_{ee}$ rapidly returns toward 1.0, consistent with weakening $V_{\text{MSW}}$.

  | Impact parameter ($R_{\rm donor}$) | $P_{ee}$   | $P_{e\mu}$ | Unitarity | Binary Status (ζ↑-based)     |
  |-------------------------------------|------------|------------|-----------|-------------------------------|
  | 50                                  | 0.415703   | 0.584297   | 1.000000  | Unstable (dynamic/CE likely)  |
  | 100                                 | 0.906219   | 0.093781   | 1.000000  | Unstable (dynamic/CE likely)  |
  | 150                                 | 0.994630   | 0.005370   | 1.000000  | Unstable (dynamic/CE likely)  |
  | 200                                 | 0.998233   | 0.001767   | 1.000000  | Unstable (dynamic/CE likely)  |
  | 250                                 | 0.997410   | 0.002590   | 1.000000  | Unstable (dynamic/CE likely)  |
  | 300                                 | 0.996702   | 0.003298   | 1.000000  | Unstable (dynamic/CE likely)  |

- **Binary Stability**  
  The unified ζ↑ exponent yields ζ↑ ≈ –0.833 (more negative than the paper example –0.364 due to conservative tuning of magnetic braking strength).  
  Using ζ_ad ≈ –0.331 (from SAO 106989 Data), the stability ratio is

$$
  M = \frac{\zeta_{\uparrow}}{\zeta_{\rm ad}} \approx 2.52 > 1
  $$

  → dynamical instability → high likelihood of runaway mass transfer or common-envelope evolution, consistent with short-period HMXB progenitors.

  <img width="1125" height="825" alt="image" src="https://github.com/user-attachments/assets/2399d9fb-a161-40d8-8a45-69b68c9a9ee8" />



### Stellar Density Mapping

The electron density profile $n_e(r)$ along the neutrino line-of-sight constitutes the primary "Matter Barrier" responsible for MSW flavor conversion. In this proof-of-concept, we model the wind using the standard Castor–Abbott–Klein (CAK) β-velocity law with additional physical constraints derived from the ζ↑ framework.

The radial density is computed as:

$$
\rho(r) = \frac{\dot{M}}{4\pi r^2 v(r)}, \quad n_e(r) = \frac{\rho(r)}{\mu_e m_p}
$$

where the velocity follows

$$
v(r) = v_\infty \left(1 - \frac{R_*}{r}\right)^\beta
$$

with $\beta = 0.8$, $v_\infty = 400\,\rm km\,s^{-1}$, and $\dot{M}$ scaled by the stability exponent ζ↑:

$$
\dot{M} = \dot{M}_0 \cdot \max\left(0.05,\, 1 + 0.3 \cdot \max(-1, \zeta_\uparrow / -0.3)\right)
$$

To prevent numerical singularities near the photosphere, we impose:

- Minimum velocity floor: $1 - R_*/r \ge 5\times 10^{-3}$
- Density cap: $n_e(r) \le 10^{10}\,\rm cm^{-3}$
- Hard cutoff: $n_e(r) = 10^6\,\rm cm^{-3}$ for $r < 1.2 R_*$

The line-of-sight density is evaluated using cylindrical impact parameter geometry:

$$
r(x) = \sqrt{x^2 + b^2}, \quad b = k \cdot R_{\rm donor}
$$

where $k \in [50, 300]$ spans distant (weak MSW) to core-proximate (strong MSW) trajectories.

This mapping shows excellent sensitivity: at $b = 50\,R_{\rm donor}$, the integrated column density produces resonant flavor conversion ($P_{ee} \approx 0.42$), while at $b \ge 150\,R_{\rm donor}$ the matter potential becomes negligible and vacuum oscillations dominate.


### Implementation Notes

- **Integrator**: 4th-order Runge–Kutta (RK4) with adaptive step control and unitarity monitoring
- **Wind profile**: CAK β-law with velocity floor and density cap to avoid singularities
- **MSW potential**: Correctly converted to eV scale ($V \approx 7.63 \times 10^{-14} n_e$)
- **ζ↑ module**: Fully decoupled from neutrino integrator — binary stability status is independent of neutrino path

### Conclusion

This proof-of-concept demonstrates that neutrinos passing close to the donor in an HMXB wind experience strong MSW flavor conversion ($P_{ee} \approx 0.42$ at $b = 50\, R_{\rm donor}$), while distant paths remain vacuum-like. Simultaneously, the ζ↑ criterion robustly identifies dynamical instability, offering a unified picture of both transient neutrino physics and long-term binary evolution.

Future extensions: 3-flavor treatment, orbital phase dependence, energy scans, and full PREM-like wind + disk density profiles.

---

**Citation suggestion** (if used in a paper/note):

> P.M. Deshmukh. (2025). Neutrino MSW Propagation in HMXB Stellar Winds – Proof of Concept. GitHub: [(https://github.com/LuceilIsRight/Orbital-Phase-Resolved-Neutrino-Flavor-Oscillations)].
