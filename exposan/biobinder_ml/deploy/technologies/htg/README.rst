HTG hydrogen and methane
========================

Scope and status
----------------

This package replaces the former throughput/product-allocation HTG module with
native BioSTEAM equipment networks. It preserves the common feed, single
capacity conversion, feed-price logic and financial cash-flow framework.
No HTL conversion, biocrude production or HTL product yield is included.

Numerical closure is implemented and checked. Experimental validation is
incomplete. Results are scenario diagnostics, not validated technology rankings.
At 400 C/30 MPa the selected CPA-SRK parameters overpredict pure-water density
by approximately 34.4% versus IAPWS-95. The corresponding discrepancy at
650 C/26 MPa is approximately -0.3%; this does not establish mixture accuracy.
The independent fruit/vegetable screen also does not reproduce the measured
gas data with proportional biochemical availability. These failures remain
visible in the reports and comparison_ready stays False.

Organization and interface mapping
----------------------------------

* Retain: technologies._common.Feedstock/Economics, canonical biochemical/fiber
  composition, existing gate-price calculation, _thermal_system.ThermalResult
  comparison interface, native finance cash flows and capital policy.
* Replace: old htg.py fixed allocations and bundled conversion cost.
  The prior entry point, flowsheet, conversion/separation units and specified
  reforming/methanation balance are isolated as ``legacy/htg.py``,
  ``legacy/htg_system.py``, ``legacy/htg_units.py`` and
  ``legacy/htg_chemistry.py``. They require explicit legacy imports; the shared
  thermal factory no longer selects those HTG routes.
* Shared dependencies remain active: ``_common``, ``_thermal_basis``,
  ``_thermal_chemistry``, ``_thermal_system.ThermalResult``, market/cost metadata
  helpers and ``_finance``. The current package does not import archived code.
  Package-level pyrolysis compatibility aliases load only when requested.
* Add: chemicals.py, process_settings.py, conversion.py, thermodynamics.py,
  equilibrium.py, units.py, equipment.py, system.py, tea.py, lca.py,
  validation.py, reporting.py and the command-line __main__.py.
* Public imports remain HTGConfig and create_htg_system in technologies.
  create_system receives operating wet metric tonnes/day, not dry capacity.
* Obsolete drying, gas-allocation and retention controls are accepted only as
  recorded legacy_ignored metadata. They do not constrain the gas slate.
  Legacy gasification_conversion explicitly specifies availability, not yields.
  Nonempty ultimate_daf and bundled cost_overrides are rejected.

Execution
---------

Use the simulation environment with BioSTEAM, ThermoSTEAM, QSDsan and the pinned
additional dependency in requirements.txt (thermopack==2.2.3). No ideal-gas or
empirical-product fallback is used if the backend or minimizer is unavailable.

From an ignored htg/tmp working directory::

    python -X utf8 -u -B ../__main__.py --route both --perturbations

The examples read the existing comparison recipe: 50% food, 25% sludge,
25% manure by wet mass. The 110 dry US short ton/day hourly conversion is::

    dry_kg_h = 110 * 907.18474 / 24

Divide by the mixture dry fraction to obtain wet kg/h. Uptime affects annual
hours only. The comparison schedule is 330/365, so TEA uses 330 days/year and
LCA uses the same 7,920 h/year. Annual dry feed is 36,300 US short tons. The
``--uptime-ratio`` option changes annual time without resizing nameplate flow;
``--capacity-uptime-ratio`` remains a command-line alias. Results are in tmp/baselines
and tmp/perturbations: HTML tables, complete JSON inventories, equipment and
stream records, and native BioSTEAM SVG process diagrams.

The perturbations increase either lipid or protein content by 10% relative.
Other organics decrease proportionally; water, ash, total solids, dry capacity,
gate price, product-price rules and finance stay fixed. Resolved fibers follow
the carbohydrate rebalance. Component availability fractions stay at their
reference/scenario values; converted masses, elemental inventory, equilibrium,
equipment, utilities, costs and cash flows are recalculated.

Process and thermodynamics
--------------------------

Feed biochemicals retain their common molecular formulas and Hf/Cp estimates.
Inside HTGReactor, component availability selects the reacting material;
unconverted components remain explicit. CHONS atoms come directly from the
reacting chemical masses. Ash remains a separately conserved inert mineral.

Candidate fluid species are H2O, CO2, CH4, H2, CO, N2, NH3 and H2S.
N2/NH3 provide a reducing nitrogen balance and H2S represents reduced sulfur.
Electrolytes, bicarbonate, individual salts, larger hydrocarbons and graphite
are excluded. Existing biochemical formulas contain no sulfur, so real waste
sulfur loading and catalyst poisoning cannot be validated from that feed alone.

The thermodynamic interface uses ThermoPack CPA-SRK mixture fugacity
coefficients, residual enthalpies, volumes and TP phase splits. Water, CO2 and
NH3 have association parameters; the other species use the nonassociating
cubic contribution. SINGLEPH flash results are classified using the backend
phase method; negative placeholder phase fractions are never interpreted as
liquid fractions. Standard chemical potentials use database gas formation
enthalpies/entropies and integrated heat capacities. Biochemical formation
and sensible energies remain in the first-law balance.

The gas solver minimizes Gibbs energy subject to atoms and optional measured
species constraints. It uses feasible linear-program seeds and multiple SLSQP
starts, an analytic chemical-potential gradient, closure and stationarity
checks. A consistency check compares residual enthalpy with the temperature
derivative of fugacity. Passing this identity is not independent EOS validation.

Hydrogen availability fits an effective first-order rate to the Masuda glucose
design point (99% at 650 C and L/u=25.33 s). This is not the published order-1.3
rate law. Other component reactivities are illustrative; off-reference
temperatures require explicit conversion inputs. Methane uses an illustrative
near-complete conversion relationship versus catalyst WHSV, not measured
mixed-waste kinetics. Moghaddam's measured CGE/CH4/H2 are not imposed on the blend.

Hydrogen: 20% solids feed, 650 C/26 MPa, independently specified residence time,
salt/solids management, recuperation, cooling, separation, PSA and compression.
PSA recovery/purity are performance specifications, not breakthrough predictions.

Methane: 20% solids feed, 400 C/30 MPa, 480 C salt separation, catalyst WHSV=2
kg DAF/(kg catalyst h), active/spare beds, replacement and sulfur poisoning
allowance. The downstream product sulfur guard is not upstream catalyst
protection. The default purification configuration uses the published membrane
alternative: cellulose-acetate bulk CO2 separation, polysulfone light-gas
polishing, and a separately costed, conditional nitrogen-rejection PSA scenario.
The methane-adsorbing PSA desorbs at 1 bar and the product is explicitly
recompressed. Its 90% recovery and multicomponent performance need validation.
The optional methane_co2_removal='water' uses five crossflow CPA contacts and
once-through solvent; it is not an optimized countercurrent/recycle design.

Membrane areas follow differential crossflow component fluxes with finite
permeate pressure and published pure-gas permeabilities. Pressure-drop,
mixed-gas plasticization, concentration polarization and membrane recycle
optimization are not predicted. Membrane methane recoveries are calculated;
the old 98% absorption benchmark is not forced onto the whole train.

Recovered heat is calculated from the two streams' enthalpy profiles with an
internal minimum-approach check. Electricity includes CPA isothermal compression
work and electric motor efficiency. Offgas useful heat is bounded by actual
heating demand; the remaining combustion heat is rejected explicitly. There is
no simultaneous full heat credit and free electricity credit.

Costing, finance and LCA
-----------------------

All money is normalized to 2020 USD, CEPCI=596.2. Equipment rows identify native
or custom ownership, actual sizing, reference size/index/exponent and pressure,
material and installation factors. Decorators consume purchased costs and one
installation factor. The shared TEA applies its existing direct/indirect capital
policy once; it does not apply an extra equipment BM factor.

PNNL A200 quotes are normalized 2017 purchased/installed values. H240 exchanger
area, P240 plunger-pump work proxy, H241 duty and H251 cooling flow are scaled
independently. P240's quoted mass-flow basis is converted to reference shaft
power using 1000 kg/m3 density and 70% pump efficiency, explicitly a proxy.
The PNNL CHG reactor quote is a benchmark; reactor vessel costs use independent
native pressure/volume sizing. No PNNL HTL reactor or whole-plant cost is used.

Pressure vessels use native wall/weight/purchase/material algorithms. Large
vessels are divided into parallel units within the native upper cost limits;
methane active/spare beds remain paired. Small-vessel purchases use the minimum
native weight/length cost rating, with actual process size reported separately.
Native compressors likewise use minimum power cost ratings rather than
unsupported low-power extrapolation. Cold vessels use stainless steel 316;
hydrogen hot salt/reactor vessels use an Inconel-600 material/density surrogate.
These are economic proxies, not high-temperature code-qualified mechanical
designs; temperature-specific allowable stresses and vendor quotes remain open.

Membrane initial modules cost 108 USD/m2 and replacement elements 54 USD/m2
every three years. 1993 is an explicitly assumed quote-year proxy and BM=1.8
is an installation scenario. TSA uses the published 12 h cycle, 0.12 kg water/kg
loading, 800 kg/m3 bulk density and 11 MJ/kg-water regeneration energy.
TSA replacement is a five-year scenario; PSA replacement is an annual scenario.
Their recurring material quantities are included in the inventory and cost.
QSDsan's generic PSA package cost is transferred separately to each PSA service;
it is not evidence that either adsorption process is dynamically validated.

Labor uses Gassner Table 4: four operators/shift, 4.56 FTE per position,
60000 USD/year in 2006, capacity exponent 0.7 versus 20 MWth, and the common
labor burden. Other common feed, utility, disposal and financial prices remain
in the shared framework. Hydrogen sales use the DOE/NREL H2A 2011-status
plant-gate benchmark of 2.20 USD/kg H2 in 2007 dollars, adjusted by the common
PCEPI to 2.657949 USD/kg H2 in 2020 dollars. Revenue uses actual H2 component
mass; the native whole-stream price includes its mass purity. This is a fixed
literature sales proxy, not a solved selling price or verified offtake contract.
No hydrogen production or capture tax credit is included.

Methane uses PNNL-36528 Section 3.1.3/Table 16: commodity 4.01 USD/MMBtu
(2017), net D3 RIN 1.48 USD/RIN and LCFS 85.8 USD/t CO2e (2018), all adjusted
to constant 2020 USD by PCEPI. The separate D5 case uses Section 3.1.4's
0.33 USD/RIN and 50% CI reduction; the D3 case assumes 60% reduction.
The PNNL petroleum comparison benchmark is 94.7 g CO2e/MJ. These historical
policy assumptions do not establish current CNG pathway approval or regulatory
CI for the mixed feed. The default D3+LCFS case is conditional; uncredited and
D5+LCFS alternatives are reported alongside it. Eligible energy/retained share
are explicit configuration fractions. D3 and D5 are alternatives, never added.

The deployment's _incentives.py rng_rin_support and clean_fuel_support functions
calculate credits from exported CH4 LHV only. Internally burned gas and trace
hydrogen earn no RNG credits. PNNL credit prices already contain the 20%
trading discount, which is not repeated. RIN/LCFS receipts enter taxable sales
separately from commodity stream.price and after-tax incentive arrays. The
historical rates are constant-price scenarios over the common project life,
not current market forecasts. Gate income is counted once through the existing
negative feedstock price. No external pipeline interconnection contract is
estimated; cleanup and delivery compression remain in the equipment network.

The QSDsan adapter inventories feed, water, electricity, net imported heat,
cooling, disposal, catalyst, adsorbent, guard media and membrane area.
Every nonzero activity requires an explicit characterization factor.
No complete GWP is claimed without those factors. Avoided-disposal credits
require a separate explicit factor and are not tipping-fee income.

Source audit
------------

* Gassner et al. (2011), Sections 4-6, Tables 3/4:
  https://doi.org/10.1039/C0EE00629G
  Main hydrothermal methane design and catalyst/labor basis.
* Gassner and Marechal (2009), Table 3, Sections 3.1.7/3.3.2:
  https://doi.org/10.1016/j.biombioe.2009.08.004
  Separation alternative, membrane transport/cost and TSA data only.
  Its gasification/drying/reactor train is not imported.
* Moghaddam et al. (2021), Equations 1-5, Tables 3-5:
  https://doi.org/10.1039/D0SE01635G
  Experimental constraints and separate model screen. Oxygen by difference,
  density=1 kg/L and proportional availability are reconstruction assumptions;
  the full experimental constraints are infeasible on that reconstructed
  species/basis model. This does not imply inconsistency in the experiments.
* Masuda et al. (2023), Sections 2.4/2.5/2.7, Tables 3/11-13:
  https://doi.org/10.1039/D3RA05367A
  Glucose design point, hydrogen purification and reviewed costing methods.
  The general Turton correlations in Table 3 do not identify an unambiguous
  price year, so they are not silently assigned one and used for capital.
* PNNL-36528, Section 2.4, Tables 8/9, Appendix B A200:
  https://www.osti.gov/servlets/purl/2439694
  HTL-aqueous CHG equipment only. Published CHG costs exclude product-gas
  purification/compression; the new system includes those operations separately.
* ThermoPack 2.2.3:
  https://thermotools.github.io/thermopack/vcurrent/cpa_methods.html
  Compatible nonideal property interface, with the validation limits above.
* IAPWS-95:
  https://iapws.org/technical-guidance/release/IAPWS-95
  Independent pure-water density screen.
* Biohydrogen implementation pinned at:
  https://github.com/wenjung2/hydrogen/tree/57ae9f63d5dfe1cb7b07fa1cbc8e8da5cffc9d1c
  Audited biorefinery/_units.py, chemicals, system and settings. The custom
  GibbsGasifier uses approximate standard free energies, an ideal-mixing
  objective and an empirical-product failure fallback. These algorithms and
  drying are not reused. The code organization/separation patterns informed
  the package, while native BioSTEAM/QSDsan equipment interfaces are reused.

Relevant main texts were reviewed. Masuda and Moghaddam supporting information
could not be retrieved, and no unavailable supplemental parameter is described
as verified. The source-to-assumption and equipment tables retain these limits.

Hydrogen tax-credit comparisons
-------------------------------

``incentives.HydrogenCreditConfig`` defines financial/policy assumptions
separately from ``HTGConfig``. ``tea.analyze_hydrogen_credit_scenarios`` compares
no credit, 45V, 45Z and 45Q without stacking these credits or changing the H2
commodity price. It uses a BioSTEAM TEA subclass and the native tax/incentives
hook, following the hydrogen repository's separation of product sales and
incentives. Credits first reduce tax liability; unused credits enter native
incentives at the explicitly assumed realization fraction. Full realization
is a scenario assumption, not automatic statutory refundability.

The default comparison assumes a 2026 commissioning calendar, unchanged
relative construction/startup/debt terms, constant 2020 dollars, 45V CI=0
kg CO2e/kg H2, manure 45Z CI=-100 kg CO2e/MMBtu and other feedstock CI=0.
These are conditional sensitivities, not GREET-derived emissions results.
45V expires after ten years, 45Z after 2029 and 45Q after twelve years.
First-year eligible production follows the common startup sales factor.
The 45Z quantity is pure H2 on the 116090 Btu-LHV/gallon-equivalent basis,
allocated separately to primary feedstocks. The illustrative default uses
the wet feed recipe mass shares, with dry-mass allocation available explicitly.
No negative non-manure CI is allowed. Applying this allocation to direct
mixed-waste HTG requires an approved pathway/PER before a real claim.

``ccs.create_capture_system`` provides the optional 45Q-only capture train.
It imports BioSTEAM AmineAbsorption and CO2Compression, preserving their
native cost decorators, and uses a native flash for flue-gas conditioning.
A small adapter gives the amine unit an explicit spent-solvent outlet while
delegating capture, makeup, duty and costing to the native implementation.
The 95% capture case treats the boiler stack and contracts for hub storage,
using the NETL Midwest tariff as a scale-transfer proxy. Capture capital,
heat/power/cooling, makeup and disposal are included for the whole plant life,
even after the 45Q credit ends. Other three cases retain the original plant.

Sources:
https://github.com/wenjung2/hydrogen/blob/57ae9f63d5dfe1cb7b07fa1cbc8e8da5cffc9d1c/biorefinery/_tea.py
https://www.irs.gov/irb/2026-29_irb
https://www.irs.gov/pub/irs-drop/n-26-53.pdf
https://www.energy.gov/documents/45zcf-greet-rev-september-2026-amended-user-manual
https://uscode.house.gov/us/usc/t26/s45Q/
