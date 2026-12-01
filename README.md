# Ice Accretion on Aircraft Wings (MATLAB model)

MECH 453 Heat Transfer, bonus project: the MATLAB model (Deliverable 1).

## Files

| File | Purpose |
|---|---|
| `IceAccretionApp.m` | **Interactive app.** Run `IceAccretionApp` in the Command Window. |
| `simulateIcing.m` | Main driver. Grows the ice layer by layer, re-solving flow, droplets and heat transfer on the iced shape each time. |
| `icePanel.m`, `panelInfluence.m`, `icePanelVelocity.m` | Hess–Smith panel method for the airflow (potential flow) around the clean or iced section. |
| `iceDroplets.m` | Tracks cloud droplets through the airflow and returns the local collection efficiency β(s). |
| `iceThermo.m` | Convective heat transfer coefficient h(s), plus the Messinger energy and mass balance with runback water. |
| `iceGeometry.m`, `surfaceResample.m` | Builds NACA 4-digit or cylinder geometry and re-panels the surface. |
| `airProps.m` | Air properties (ρ, μ, k, Pr) as a function of temperature and pressure. |
| `icePresets.m` | Five ready-made cases (rime, mixed/horn, glaze, light aircraft, validation cylinder). |
| `validateIceModel.m` | Script that checks each part of the model against classical results. |
| `runIceParametric.m` | Script for the poster's parametric study (temperature, LWC, airspeed, MVD, a regime map, and growth over time). |

Requires MATLAB R2020b or newer. No toolboxes are needed. Put all files in one folder and make it the current folder.

## Using the app

1. Pick a **Case**, or edit the inputs on the tabs:
   - **Flight & cloud**: V, T∞, LWC, MVD, pressure, exposure time and angle of attack. The app shows the droplet inertia parameter, kinetic heating and water flux as you type.
   - **Geometry**: NACA code, chord, number of panels, or a cylinder instead.
   - **Model**: number of time layers, droplets, transition Reynolds number, ice-density model and smoothing.
2. Press **Run ice accretion**. Each ice layer is drawn on the wing as it is computed.
3. Look at the result tabs:
   - **Ice shape**: every layer is shown, with the ice shaded.
   - **Droplet trajectories**
   - **Collection efficiency β(s)**
   - **Heat transfer**: h(s) and the edge velocity.
   - **Freezing & temperature**: freezing fraction n(s), surface temperature and recovery temperature.
   - **Ice growth**: mass against time and the local growth rate.
   - **Summary**
   - **Parametric sweep**: choose any input and a list of values to get overlaid shapes and a metric-vs-parameter plot.
4. Use the **Layer** slider or **Play** to step through the growth.
5. Export results (.mat, or the final shape as .csv in mm), or save any plot as PNG at 300 dpi. Results also go to the workspace as `iceResults` and `iceSweep`.

## Model, applied once per time layer

**1. Airflow (Hess–Smith panel method).** The surface is split into N straight panels. Each panel carries a constant source strength, and all panels share one vortex strength. The flow must be tangent to the surface at every panel midpoint, and the Kutta condition is applied at the trailing edge. This gives the edge velocity Ue(s), the pressure coefficient Cp and the stagnation point. The same solution also gives the air velocity at any point in the field, which the droplets need.

**2. Droplets (Lagrangian tracking).** Each droplet obeys, in non-dimensional form,

    dv/dt = f(Re)/Stk · (u_air − v),   Stk = ρw d² V / (18 μ c),   f = 1 + 0.15 Re^0.687

with Schiller–Naumann drag and no gravity. A drag-exact exponential integrator is used, and impacts are found by segment–panel intersection. Droplets are released 3 chords upstream. A first scan brackets the band of droplets that hit the wing, and then 70 droplets are placed across that band. The local collection efficiency is

    β(s) = dy0/ds

where y0 is the droplet's release offset upstream and s is where it hits along the surface.

**3. Convective heat transfer**, measured from the stagnation point along each side:

    laminar (Smith–Spalding):   h = 0.296 k Ue^1.435 / √(ν ∫0^s Ue^1.87 ds)
    turbulent (flat plate):     Nu_s = 0.0296 Re_s^0.8 Pr^(1/3),  used once Re_s > Re_tr

The recovery temperature is T_rec = T∞ + (V² − (1 − r)Ue²)/(2cp), with recovery factor r = Pr^½ for laminar flow and Pr^⅓ for turbulent flow.

**4. Messinger balance on each surface control volume** (per unit area). The calculation marches outward from the stagnation point, and unfrozen water runs back into the next control volume downstream.

    mass:    m_imp + m_in = m_ice + m_evap + m_out,     m_imp = β · LWC · V
    energy:  n·m_tot·Lf + m_imp·V²/2 = h(Ts − T_rec) + m_evap·L + m_imp·cw(Ts − T∞) + ...

- **Glaze:** the surface sits at Ts = 0 °C and the balance is solved for the freezing fraction n, with 0 < n < 1.
- **Rime:** all water freezes (n = 1) and the balance is solved for Ts < 0 °C.
- **No freezing:** if n would be ≤ 0, the water stays liquid and runs back.
- **Evaporation and sublimation** use the Chilton–Colburn analogy, with the cloud saturated over water.
- **Ice density:** Macklin's correlation ρ = 110 R^0.76 is used for rime, with R = −MVD·V/(2Ts). Glaze is 917 kg/m³.

**5. Geometry update.** The ice thickness on each panel is dh = m_ice·Δt/ρ_ice and is added along the surface normal. The surface is then smoothed, any self-intersections are removed, and it is re-panelled with nodes clustered at the leading edge.

## Verification (output of `validateIceModel.m`)

- **Panel method:**
  - On a cylinder the surface speed matches the exact 2V sin θ to within 1e-14.
  - For NACA 0012 the lift slope is 6.90 /rad, against 6.86 /rad from thin-aerofoil theory with a thickness correction.
- **Collection efficiency (cylinder):**
  - With Stokes drag (Langmuir & Blodgett reference): E = 0 below the theoretical threshold K = 1/8, and E = 0.386 vs 0.380 at K = 1. Panel refinement converges to the reference (0.068 vs 0.067 at K = 0.3).
  - With realistic droplet drag, the model is within 0.03 to 0.05 of Langmuir & Blodgett.
- **Heat transfer (cylinder):** the stagnation Nusselt number is within 0.5 % of Frössling's 1.14 Re^0.5 Pr^0.4. The mean error over θ < 45° is 0.9 %. Beyond about 60° the potential-flow edge velocity overestimates h, as expected for an inviscid flow model.
- **Conservation:**
  - Impinging water = ice + evaporated + shed, to about 1e-16.
  - The integral of β matches the droplet flux through the capture band to better than 0.2 %.
- **Rime on a cylinder:** model ice mass 33.5 g/m against E·LWC·V·D·t = 34.0 g/m.
- **Numerics:** the result changes less than 1 % with the droplet count. Going from 1 to 8 time layers lowers the ice mass by 6 % because the growing ice changes how many droplets it catches.

## Parametric study (output of `runIceParametric.m`)

The base case is NACA 0012, V = 103 m/s, LWC = 0.55 g/m³, MVD = 20 µm, 7 min, α = 4°.

- **Temperature, from −30 to −3 °C:**
  - The stagnation freezing fraction falls from 1 (rime, streamlined "spearhead" shape) to about 0 (glaze).
  - Horns form between −15 and −10 °C.
  - At −3 °C only 42 % of the water freezes and the ice is thin.
- **LWC:** ice mass rises roughly linearly with LWC, while the freezing fraction drops (0.84 at 0.2 g/m³, 0.17 at 1.2 g/m³), so the ice turns glaze-like.
- **Airspeed:** higher speed catches more water (E rises from 0.24 to 0.36) but adds kinetic heating, pushing the ice toward glaze.
- **MVD:** E rises from 0.13 to 0.59 and the impingement limits spread aft (lower-surface limit moves from −25 to −151 mm). Ice mass roughly quadruples.
- **Regime map:** shows the rime/glaze boundary in the T∞–LWC plane.
- **Growth over 15 min:** the ice grows almost linearly in mass while the upper horn keeps growing forward.

## Assumptions and limitations

- Flow is 2-D, incompressible and inviscid (potential flow), so separation and Mach effects are ignored.
- Droplets are a single size (MVD); there is no droplet spectrum, splashing or gravity.
- Heat transfer comes from integral boundary-layer correlations. Transition is set by a fixed Re_s, and ice roughness is not modelled.
- Messinger is a quasi-steady balance within each layer. Conduction into the ice and the wing is neglected.
- Runback flows as a continuous film (no rivulets), and there is no ice shedding.
- The geometry update is smoothed, so very sharp glaze horns are rounded off.
