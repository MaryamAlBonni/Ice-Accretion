# ICE LAB | Learning guide
**Maryam AlBonni & Isa Althawadi — MECH452, American University of Bahrain**

## 1. What causes aircraft icing?
Three conditions drive droplet icing: supercooled liquid water, droplet impact, and enough heat removal to freeze the water. Supercooled droplets remain liquid below 0°C. Cumulus clouds can contain these droplets, but icing is not exclusive to cumulus. Ice changes the aerodynamic profile and can increase drag and reduce lift.

## 2. Geometry and objectives
NACA 0012 is a symmetric, zero-camber airfoil with 12% maximum thickness. Camber is curvature of the mean line between the upper and lower surfaces. At a 1 m chord, maximum thickness is about 120 mm and nose radius is 15.87 mm (r = 1.1019 × 0.12² × c). The stagnation point is at the nose at zero angle of attack. We estimate local rime thickness, study the influence of airspeed, temperature, LWC, MVD, chord and exposure time, and assess experimental agreement.

## 3. Assumptions
- Fixed geometry, zero angle of attack, steady surface energy and mass balances, constant environmental conditions.
- Rime only; glaze is background theory, not simulated. No incoming or outgoing runback in the dry model.
- Constant properties, pressure 101.325 kPa, relative humidity 100% with respect to liquid water.
- Radiation and heat conduction through the wing neglected.
- Baseline: c = 1 m, V = 30 m/s, T∞ = −20°C, LWC = 0.60 g/m³, MVD = 20 µm, exposure = 1000 s.
- Code uses ice density 920 kg/m³ (compact ice is often quoted as 917 kg/m³). Real porous rime can be less dense, which affects thickness.
- Spatial ice envelope is illustrative, not a CFD solution.

## 4. Rime versus glaze
| Mechanism | Rime (dry) | Glaze (wet, conceptual) |
|---|---|---|
| Incoming runback at symmetric nose | Zero | Zero |
| Outgoing liquid | Zero | Possible |
| Evaporation | Neglected | Considered |
| Sublimation | Considered | Neglected in simplified wet balance |
| Surface temperature | ≤ 0°C | Approximately 0°C |
| Freezing fraction | 1 | Between 0 and 1 |
| Ice sensible cooling | Included | Zero at 0°C |
| Radiation / wall conduction | Neglected | Neglected |

## 5. Calculation pathway
Geometry → Reynolds number → Nusselt number → convection coefficient → droplet inertia → collection efficiency → impinging mass flux → coupled mass and energy balance → surface temperature and freezing criterion → ice thickness.

Re_c = ρVc/μ; Re_D = ρVD/μ; Nu = 1.10 Re_D^0.472; h_c = Nu k/D. The code restricts chord Reynolds number to 1.20–4.52 million. Recovery temperature is T_rec = T∞ + Pr^(1/3)V²/(2cp). The heat–mass analogy gives Sc = ν/D_AB, Sh = Nu(Sc/Pr)^(1/3), h_m = Sh D_AB/D.

## 6. Mass conservation
All mass fluxes are per surface area (kg/m²·s). Impinging water m_imp = β LWC V. Incoming runback m_in is zero at the symmetric nose. In a general wet balance, incoming water is distributed among ice, outgoing liquid and evaporation. For dry rime, m_ice = m_imp − m_sub, where m_sub = h_m(ρ_v,s − ρ_v,∞). Negative sublimation signifies deposition. Thickness δ = m_ice t/ρ_ice.

## 7. Energy conservation
All heat fluxes are W/m². The adapted Messinger balance determines whether heat removal can sustain freezing.
| Term | Equation | Meaning |
|---|---|---|
| Gain: freezing | m_imp L_f | Latent heat released |
| Gain: kinetic | 0.5 m_imp V² | Droplet impact energy |
| Gain: aerodynamic | h_c(T_rec−T∞) | Recovery heating |
| Gain: ice sensible | m_imp cp_i(0−Ts) | Cooling newly formed ice |
| Loss: convection | h_c(Ts−T∞) | Heat exchange with airflow |
| Loss: water sensible | m_imp cp_w(0−T∞) | Warming supercooled water |
| Loss: sublimation | m_sub L_sub | Vapor mass exchange |
Evaporation and outgoing liquid energy belong to the wet model. Radiation, wall conduction and incoming runback are excluded here. Signed terms can reverse direction.
F(Ts) = gains − losses. At 0°C, positive F means insufficient cooling for complete freezing; zero is the boundary; negative permits a search for a subzero equilibrium. A root is required for a valid rime prediction.

## 8. Frequently asked questions
**Why latent heat?** Freezing releases approximately 334 kJ/kg, which must be removed for ice to form.
**Why Messinger?** It links the water mass budget with the surface energy budget instead of assuming all water always freezes.
**Why forced convection?** The relative air motion drives heat transfer. Local stagnation velocity is zero, but incoming freestream velocity and boundary-layer transport remain relevant.
**What is collection efficiency?** The ratio of local impinging water flux to LWC × freestream speed. Larger droplets generally have greater inertia, so they can more readily depart from streamlines.
**Does LWC decrease for bigger droplets?** Not inherently. LWC depends on droplet number and mass. At fixed number concentration it increases with diameter cubed; at fixed LWC, larger droplets imply fewer droplets.
**What is MVD?** Median volume diameter: half the liquid-water volume is in smaller droplets and half in larger droplets. The model uses a representative diameter, not a full size distribution.
**What are Re and Nu?** Re compares inertial and viscous effects; Nu compares convection to conduction across a characteristic length.
**What is the freezing fraction?** Fraction of collected liquid that freezes; it is distinct from collection efficiency and net ice growth after sublimation.
**Why sublimation?** Ice exchanges vapor with air even without a liquid film, changing both mass and energy.
**Why sensitivity analysis?** One-factor sweeps reveal the influence of an input while holding others constant. The NASA thermal sensitivity scales h_c and h_m together to quantify cooling shortfall; it does not tune the model.
**Critical convection coefficient?** With transfer cooling C = q_conv + q_sub − q_aero at Ts=0, the hypothetical multiplier is max(1,1+F(0)/C) if C>0. h_critical = multiplier × h_c. This is a diagnostic threshold under coupled scaling, not a replacement correlation.

## 9. Experimental validation
NASA case as recorded in the supplied MATLAB source: Anderson & Tsao (2005), NASA/CR-2005-213852, 21 March 2001 Run 4; c=0.533 m, V=66.8 m/s, T∞=−26.1°C, LWC=0.997 g/m³, MVD=40 µm, t=438 s. Measured thickness 26.1 mm; experimentally inferred freezing fraction 0.957. Conditional thickness assumes f=1 and no sublimation. Diagnostic freezing fraction f* = clamp(1−F(0)/q_freeze,0,1) is not a full glaze solution. The MATLAB model rejects complete freezing for this case, so agreement in conditional thickness does not establish full thermal-model validation. Experimental reference values are as supplied and should be checked against the original report.

## 10. Literature context
Messinger is a local thermodynamic balance; LEWICE, ONERA, FENSAP-ICE and CANICE represent broader icing-model families with different flow, droplet and ice-growth treatments. The present model is deliberately a simplified stagnation-point calculation rather than a full-airfoil solver.

### Project reading list
- [Source 5](https://www.mdpi.com/2504-446X/8/2/65)
- [Source 8](https://www.cambridge.org/core/journals/aeronautical-journal/article/abs/prediction-of-ice-accretion-and-aerodynamic-performance-analysis-of-naca-2412-aerofoil/33629C02052967A7CC05DD1D0F8E6B0B)
- [Source 9](https://ntrs.nasa.gov/api/citations/20040042486/downloads/20040042486.pdf)
- [NASA validation report](https://ntrs.nasa.gov/citations/20050215212)
- [Original project MATLAB source](ICE_Lab_Expanded.m)

These are the project-supplied reading links; their contents have not been independently reviewed for this guide.
