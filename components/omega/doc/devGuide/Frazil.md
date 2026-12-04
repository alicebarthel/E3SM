(omega-dev-frazil)=

# Frazil

This page describes frazil design and implementation details in Omega,
including both the `FixedProperty` and `Teos10` pathways.

## Purpose and coupling points

Frazil computes frazil-related tendencies that modify:

- pseudo-thickness tendency
- temperature tracer tendency
- salinity tracer tendency

The tendency hook-up is implemented through `FrazilOnCell` in the tracer
tendency phase, where frazil contributions are added to the accumulated
`PseudoThicknessTend` and `TracerTend` arrays.

It also accumulates the column-integrated frazil terms over an ocean (outer) timestep to store the fluxes to be passed through the coupler.

## Data flow and call sequence

1. `Tendencies::computeTracerTendenciesOnly` checks
   `Tendencies.FrazilTendencyEnable`.
2. If enabled, `FrazilOnCell::operator()` retrieves the default `Frazil`
   object and zeros frazil tendency/accumulator arrays.
3. `FrazilOnCell` extracts `Temperature` and `Salinity` tracer subviews,
   then calls `Frazil::computeFrazil(CT, SA, PressureMid, PseudoThickness)`.
4. `Frazil::computeFrazil` dispatches to `computeFrazilFixedPropertyImpl` or
   `computeFrazilTeosImpl` based on `FrazilType`.
5. Returned frazil tendencies are added into `PseudoThicknessTend` and
   `TracerTend` for all active cell layers.

## Configuration coupling

Frazil behavior is configured with:

- `Omega.Tendencies.FrazilTendencyEnable`
  - global switch for applying frazil tendency terms
- `Omega.Frazil.FrazilType`
  - implementation choice (`FixedProperty` or `Teos10`)
- `Omega.Frazil.LayerMassFracMax`
  - per-layer mass/thickness limiter used by frazil formation/melt pathways
- `Omega.Frazil.Phi`
  - teos pathway liquid-fraction parameter for new frazil partitioning
- `Omega.Frazil.DepthLimit`
  - optional depth cutoff for frazil activity; negative means no cutoff
- `Omega.Frazil.ConservationCheck`
  - optional post-compute column conservation diagnostic/logging

## Physics/algorithm summary

### Common behavior

- Freezing-point checks are based on conservative temperature and absolute
  salinity with pressure-dependent freezing temperature.
- Vertical accumulation order is bottom-to-top within each active column.
- Frazil tendencies are not time-step scaled inside `Frazil`; they are
  accumulated as tendency contributions.

### Fixed-property pathway (`FrazilType: FixedProperty`)

- Uses simplified energetics: the energy of the super-cooled water sets the
amount of solid ice formed (used constant latent heat of fusion of fresh ice).
Salt is added based on a constant bulk salinity `IceRefSal` (default) or a
manual toggle (for now) using the local salinity and the frazil porosity. The salt contribution is included in the salinity tendency term, but is not accounted for in the pseudo-thickness tendency.
The fraction of existing frazil to be melted is set by the amount of pure ice that can be melted by the warm layer, and used to determine the energy, mass and salt added to the tendencies. There is also fractional thickness limit to the possible melt.
- Computes local layer tendencies (`HTend`, `TTend`, `STend`) and updates
  accumulated frazil stores.
- Converts accumulators to coupler units at the end of the column loop.

### Teos pathway (`FrazilType: Teos10`)

- Uses device-callable TEOS-10 EOS routines for frazil formation and melt state
  transitions. The GSW submodule remains the reference for tests.
- Formation uses `Phi` and `LayerMassFracMax` to partition and limit newly formed
  frazil contributions.
- Melt computes fraction melted subject to available thermodynamic energy and
  mass-limit constraints.
- Both formation and melt solve the seawater-ice equilibrium with the GSW
  potential-enthalpy polynomials (`gsw_frazil_properties_potential_poly`, via
  `Teos10Eos::calcFrazilPropertiesPotentialPoly`). Melt mixes the stored frazil
  ice, using its potential enthalpy, into the layer
  (`Teos10Eos::calcMeltingIceIntoSeawaterPotentialPoly`). This is the same
  equilibrium as `gsw_melting_ice_into_seawater`, but it conserves potential
  enthalpy (Conservative Temperature) rather than in-situ enthalpy, consistent
  with formation and with the model heat budget, at a fraction of the cost.
- Runs the column calculation in the configured Kokkos execution space without
  copying its input and output fields to the host. The optional conservation
  diagnostic still copies fields to the host for reporting.

### Teos melt formulation: simplification relative to exact GSW

Frazil melt (`FrazilMelt`) uses the potential-enthalpy polynomial form of the
GSW melting calculation rather than the exact form. This section records what
that skips and why it is acceptable.

**Exact GSW form (`gsw_melting_ice_into_seawater`), previously used.**

1. Convert the stored ice potential enthalpy `AccEIce / AccMIce` to the ice
   potential temperature (`gsw_pt_from_pot_enthalpy_ice_poly`), then to the
   in-situ ice temperature at the layer pressure (`gsw_t_from_pt0_ice`). This
   is the adiabatic compression of ice from the surface to pressure `p`.
2. Reject the state if seawater CT is below the exact freezing CT, or if the
   in-situ ice temperature is above the in-situ freezing temperature of fresh
   water minus 1e-6 K.
3. Form the bulk in-situ enthalpy of the mixture from the exact TEOS-10 Gibbs
   functions of seawater and ice at `p`: `(1 - w) h(SA, CT, p) + w h_Ih(t_Ih, p)`.
4. Solve the seawater-ice equilibrium at `p` conserving bulk salt and in-situ
   enthalpy (`gsw_frazil_properties`). This uses Newton iterations on the exact
   freezing temperature, seawater enthalpy and ice enthalpy, each of which is
   itself iterative.

**Polynomial form (`Teos10Eos::calcMeltingIceIntoSeawaterPotentialPoly`), used
now.**

1. Use the stored ice potential enthalpy directly; no ice temperature is needed.
2. Reject the state if seawater CT is below the polynomial freezing CT
   (`gsw_ct_freezing_poly`), or if the ice potential enthalpy is above that of
   ice at the fresh-water freezing point (`gsw_pot_enthalpy_ice_freezing_poly`).
3. Form the bulk potential enthalpy `(1 - w) Cp0 CT + w h0_Ih`.
4. Solve the same equilibrium conserving bulk salt and potential enthalpy
   (`gsw_frazil_properties_potential_poly`, as in formation).

**What is kept.** The physical process is unchanged: a mass fraction of ice is
mixed into seawater at pressure `p` and melts until it is gone or the seawater
reaches its freezing point. Mass and salt are conserved. The pressure
dependence of the freezing point, and the salinity dependence of the freezing
point and of the ice enthalpy at freezing, are kept through the polynomial fits.

**What is skipped.**

- **Pressure work in the energy balance.** At constant pressure with no heat
  exchange, in-situ enthalpy is the exactly conserved quantity. Potential
  enthalpy (Conservative Temperature) is conserved only approximately. For
  melting, the difference is mainly the pressure work term
  `(v_sw - v_Ih) p`, where `v_sw - v_Ih` is about -1.2e-4 m^3/kg. Relative to
  the latent heat of fusion (about 3.3e5 J/kg), this changes the amount of ice
  melted by about 3.6e-6 per dbar of pressure: about 4e-5 at 10 dbar, 4e-4 at
  100 dbar and 4e-3 at 1000 dbar.
- **Explicit ice thermodynamics at depth.** The ice is no longer described by
  its in-situ temperature and the exact ice Gibbs function at `p`. The
  adiabatic warming of ice under compression (about 2e-4 K per dbar) is not
  computed; potential enthalpy does not change under adiabatic compression, so
  no conversion is needed in this formulation.
- **Exact equilibrium functions.** The exact freezing temperature, seawater
  enthalpy and ice enthalpy are replaced by GSW fits. The freezing CT fit error
  is within [-5e-4, 6e-4] K, and the ice potential enthalpy at freezing is
  within [-2.5, 1] J/kg, for SA 0-120 g/kg and p 0-10,000 dbar.
- **The 1e-6 K buffer on the ice temperature check.** The warm-ice check
  compares potential enthalpies directly, without the buffer that GSW adds to
  guarantee some ice is present.

**Why this is acceptable.**

- **Consistency with the rest of the model.** Formation already uses the
  potential-enthalpy polynomial form, Omega carries heat as Conservative
  Temperature, and frazil ice energy is accumulated as potential enthalpy. Melt
  now uses the same freezing polynomial as the melt gate in
  `computeFrazilTeosImpl`, so formation, the gate and melt agree on where the
  freezing point is. The exact form mixed the two conventions: it converted a
  potential-enthalpy ice state, through a polynomial, into an in-situ state.
- **Conservation is not affected.** The equilibrium solve only sets how much
  of the stored ice melts. The tendencies are always the melted fraction of the
  stored mass, salt and potential-enthalpy accumulators
  (`TTend = fraction * (AccELiq + AccEIce) / Cp0Sw`), so the Omega mass, salt
  and heat budgets close the same way in both forms.
- **The differences only matter when melt stops at the freezing point with ice
  left over.** If the ice melts completely, or melt is capped by
  `LayerMassFracMax`, both forms give the same tendencies.
- **Measured differences are small.** `FRAZIL_TEST` (`testFrazilMeltNearFreezing`)
  compares the two forms at 100 dbar, SA 35 g/kg, with ice at about 1% of the
  layer mass:

  | CT above polynomial freezing CT | Final ice fraction, polynomial | Final ice fraction, exact | Difference |
  |---|---|---|---|
  | 1e-4 K | 0.0098994 | 0.0098994 | 7.2e-8 |
  | 1e-3 K | 0.0098888 | 0.0098889 | 6.9e-8 |
  | 0.5 K | 0.0040504 | 0.0040489 | 1.6e-6 |

  The 0.5 K case corresponds to a relative difference of about 2.7e-4 in the
  amount melted, consistent with the pressure-work estimate above. The test
  fails if the final ice fractions differ by more than 1e-3.
- **Cost.** On one CPU core, the GSW reference routines take about 13 µs for
  the exact melt and about 0.2 µs for the polynomial equilibrium.

**Caveat at depth.** The pressure-work error grows linearly with pressure. With
the default `DepthLimit: -1.0` (no limit), frazil can form and melt at depth,
for example in ice-shelf cavities. At 1000 dbar the amount melted per step
differs from the exact form by about 0.4%. Setting `DepthLimit` keeps frazil in
the near-surface range where the difference is negligible. The exact routines
(`Teos10Eos::calcMeltingIceIntoSeawater` and its dependencies) remain in `Eos.h`
and are tested in `EOS_TEST`, so the exact form can be restored if needed.

## Existing ctest coverage

The existing frazil test driver is in
`components/omega/test/ocn/FrazilTest.cpp` and covers:

- teos frazil formation in cold and warm single-layer states
- fixed-property frazil formation in cold and warm single-layer states
- mixed warm/cold column behavior with sign checks for branch switching
- depth-limit behavior ensuring excluded deep layers have zero frazil tendency


## Related pages

- User-facing options: [User Frazil Guide](../userGuide/Frazil.md)
- Tendency container/hook-up: [Tendencies](Tendencies.md)
