PNNL pyrolysis scenarios
=======================

This package provides raw bio-oil and hydrotreated-fuel scenarios while retaining
the deployment technology framework's Feedstock, wet metric tonnes per operating
day, HTL financial assumptions, capital factors, and BioSTEAM cash-flow engine.
All implementation and generated reviews are contained in this directory.

The existing ``technologies.fast_pyrolysis`` entry point and comparison-driver
routing are unchanged. Select this package explicitly to use the new model.

Usage
-----

In the deployment import environment::

    from technologies.pyrolysis import create_scenarios, create_system, PyrolysisConfig

    cases = create_scenarios(100, feedstock='food')
    raw = cases['bio_oil']
    upgraded = cases['hydrotreated']
    review = upgraded.design['validation']
    financials, tea = upgraded.tea(return_tea=True)

    # Preserve a particular common-system financial and feed-price basis.
    from technologies import Economics
    economics = Economics.from_htl(existing_htl_tea, target_cepci=596.2,
                                   feedstock_price_usd_t=existing_feed_price)
    cases = create_scenarios(100, feedstock='food', economics=economics)

The normal full import is also available as
``exposan.biobinder_ml.deploy.technologies.pyrolysis``. Use the same package
namespace for Feedstock and Economics objects and for this factory.

From the biobinder_ml directory, using a Python environment with BioSTEAM,
ThermoSTEAM and QSDsan::

    python -B deploy/technologies/pyrolysis --capacity-tpd 100 --feedstock food
    python -B deploy/technologies/pyrolysis --reference-review --output deploy/technologies/pyrolysis/results/reference_review.json
    python -B deploy/technologies/pyrolysis --review-matrix --output deploy/technologies/pyrolysis/results/feed_capacity_review.json

The direct CLI discovers adjacent BioSTEAM/ThermoSTEAM/QSDsan source checkouts
when present. It keeps its runtime caches under this package. It does not
install dependencies or modify other modules.

Organization
------------

* ``__init__.py``: public scenario factories and result/config classes.
* ``appendix_f.py``: F-2/F-3/F-4/F-5/F-6/F-8 molecular identities and data.
* ``chemicals.py``: molecular properties, explicit estimates and property audit.
* ``reactions.py``: native atom-balanced stabilization and mild-HDO reactions.
* ``native.py``: native sizing/thermal algorithms with Appendix B capital ownership.
* ``conversion.py``: nonnegative, element-constrained yield calibration.
* ``units.py``: process areas, recovery, hydrogen and utility facilities.
* ``equipment.py``: individual Appendix B cost decorators and cost audits.
* ``process_settings.py``: process conditions, Table 14 prices, Table 15 labor.
* ``system.py``: stream connections, native PWC, inventories and snapshots.
* ``tea.py``: numerical validation gate and the shared financial framework.
* ``lca.py``: QSDsan stream and other inventory impact items.
* ``validation.py``: system reviews and report-reference comparisons.
* ``__main__.py``: paired runs, reference review and feed/capacity review.

Process model
-------------

The source is PNNL-23053, November 2013:
https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf

The common feed definition is read without changing it. Its resolved biochemical
composition, including any fiber partition, is used exactly. The shared feed
normalization can yield a moisture/solids basis different from a raw record's
nominal moisture; ``effective_wet_composition`` and actual stream masses expose
the basis used. Default feed prices evaluate the existing price assignment and
PCEPI factors. An explicitly supplied Economics object retains its feed price.

Pyrolysis is a calibrated yield model at 500 C. Table 5 oil, char, gas and
reaction-water targets are converted to a DAF basis with inert ash separately
conserved. A constrained quadratic fit reconciles feed CHONS, oil composition,
gas composition and broad char-composition bounds. It replaces fixed element
allocation, but does not represent off-design kinetics. Temperature changes are
rejected. Measured ``ultimate_daf``, ``yield_targets_daf`` and a calibration URL
can replace reference inputs. Calibrating yields alone does not validate the
unmeasured product properties or off-design operation.

Table 6 supplies 14.5 kg sand/kg dry feed and 3 kg fluidizing gas/kg dry feed;
Appendix C reverses these labels. The sand loop is represented by its circulating
load and heat supply; the gas loop by circulation demand and fan work. They do
not introduce extra fresh-feed mass. Quench recovery is 99.6%; the cold filter
loses 2% of dry feed as organic oil, with entrained water. Char, filter retentate
and uncollected oil go to combustion. Char is not simultaneously sold.

Raw bio-oil contains the 14 F-2 molecular representatives plus water. Their
normalized mass fractions are calibration targets, reconciled with exact feed
CHONS conservation. No bulk PyrolysisOil or downstream oil/fuel surrogate is
created. Tables F-3 and F-4 supply custom property constants and char targets.
Char HHV follows the report's Schobert relationship applied to the resulting
whole-char composition and ash. Feed-specific deviations remain visible.

The molecular property audit distinguishes database properties, F-3 values,
and estimates. Missing oligomer heat capacity/transport properties use named
molecular analogues; missing liquid volumes use critical-property correlations.
C19H28 in F-5 uses a retene physical-property analogue and an estimated formation
enthalpy. Liquid activity coefficients are ideal because oligomer interaction
data are unavailable. These are modeling limitations, not measured properties.

The upgrading unit contains native pump/compressor, flash, HX and fixed-bed
auxiliaries. Native ParallelReaction objects form all eight F-5 intermediates
across stabilization and mild HDO. Appendix C reactant conversions are used;
equal sugar/lignin branch extents are explicit assumptions. Table 8 provides
140/180/410 C nominal reactor temperatures and 0.5/0.5/0.22 h^-1 LHSV. Catalyst
volumes use actual molecular liquid volumes. Intermediate yields and hydrogen
uptake are calculated; they are not imposed as 96%/83% bulk-oil fractions.

The final HDO molecular slate targets F-6. A nonnegative CHONS-constrained fit
reconciles its composition, Table 8 carbon retention and Appendix C overall
oil/gas/water/hydrogen targets. Those reported targets are internally inconsistent
when all expressed per dry pyrolysis oil; residuals remain in the review. Native
VLE and explicit water decanting/degassing produce feed to the T290 light-ends
column. Complete noncondensable removal before T290 is a specified degassing
assumption, not a predictive gas-solubility model.

Native ShortcutColumn calculations separate actual molecular components.
T290 uses C5/C6 keys, 95%/99.5% recovery, 65 psia and a partial condenser.
Gasoline/diesel and diesel/heavy boundaries use 140 C and 325 C normal-boiling
cuts. These are inferred from Appendix A S311/S325/S337 routing and F-6/F-8
identities, not explicitly printed normal-boiling cut specifications. Appendix B
448/731 F equipment design temperatures are not used as normal-boiling cuts.

As in SAF BiocrudeSplitter, component normal boiling points are sorted to select
the adjacent keys. Non-keys follow a sharp normal-boiling cut. Key recoveries
are 99%; the reflux multiplier is 1.5. The local DesignBoilingColumn retains
native FUG design and enthalpy-based reboiler/condenser calculations, while
avoiding non-key recovery extrapolation across the very wide molecular boiling
range. Table 8/10 tray efficiencies are 0.75. Stage counts, dimensions and
utilities are calculated. Cut temperatures, non-key routing and key recoveries
remain explicit process assumptions requiring calibration.

The hydrocracker converts the actual heavy-cut elements into the Appendix C
nonane/methylcyclohexane/octane slate (35.8/44.4/19.8 wt%). Carbon conservation
sets liquid yield, heteroatoms form water/NH3/H2S, and hydrogen consumption is
calculated. It is not forced to 0.009 kg/kg dry pyrolysis oil.
``include_hydrocracking=False`` bypasses the heavy-cut/hydrocracking area.

Native molecular enthalpy and phase-change calculations determine exchanger
loads, recuperation, cooling and utility imports. Native pumps/compressors size
motors; pressure-vessel algorithms size catalyst beds/flashes; columns calculate
stages, reflux, reboiler and condenser loads. A local column subclass applies an
exact enthalpy balance including circulation-pump work when sizing the native
reboiler. Native auxiliary capital is suppressed to avoid charging it alongside
the corresponding Appendix B decorators. Detailed native designs and utility
loads are recorded under ``native_equipment`` and ``molecular_review``.

F-2/F-6 stage-specific identities take precedence over conflicting F-8 mappings:
isoeugenol/guaiacol and dibenzofuran/diphenylethane remain distinct. The F-6 row
labeled Pentane with formula C18H38 is implemented as octadecane. Sulfur compounds
use dibenzothiophene, preserving sulfur. F-4's omitted 0.23 wt% is treated as
sulfur by difference. F-3 cellobiose Psat is inconsistent with its printed normal
boiling point; both values are retained and the discrepancy is audited. The
installed methylphenanthrene reduced-pressure boiling value is replaced by the
normal boiling point solved from its native Psat. Other critical-property and
transport extrapolation choices are explicit in the audit.

Raw oil is priced on its simulated whole-product HHV through the common
ProductMarket energy proxy. Finished-fuel streams also use common conditional
energy proxies unless explicit markets are supplied. No certification or buyer
acceptance is inferred from a boiling-range cut or HHV.

The hydrogen plant reforms process gas and the Table 14 natural-gas mixture,
using 80% methane conversion, 98% CO shift and 85% PSA recovery. Steam/carbon is
2.4. The hydrotreater recycle PSA separately recovers 90% of its hydrogen,
following Appendix A S243/S247; the unrecovered hydrogen enters the offgas.
An effective 64% of upgrading offgas enters reforming; the rest is burner fuel.
This is an explicit split scenario and is reviewed against Table 12 natural-gas
demand. It does not reproduce the detailed Appendix A split or its gas slate. The 982 C reformer burner supplies the 850 C reformer and
750 C hydrocracker. The 609 C char/sand heater supplies lower-temperature
demands. Reaction-water vaporization is assigned to boiler-temperature duty,
separately from the high-temperature reforming reaction. Any uncovered heat is
an explicit import at the common heat tariff.

Costs and utilities
-------------------

Appendix B supplies 61 included cost lines. Each line retains its report
reference capacity, exponent, original quote year, bare/installed basis and
normalized 2011 purchase/installed cost. Native ``cost`` decorators scale the
individual items inside their owning process unit. Installed packages use BM=1;
bare quotations use the reported normalized installed/purchase ratio. Quoted
parallel trains and spares are included in the report anchor. The source's
normalized 2011 equipment basis is escalated once using CEPCI 596.2/585.7 to
2020 USD. No second installation factor is applied to installed packages.

All report equipment lines sum to 386,562,550 installed 2011 USD. Excluding the
3,215,268 USD onsite aerobic WWT line leaves 383,347,282 USD, exactly matching
this package's registered report costs at their respective anchors. Native PWC
equipment and the native DrumDryer correlation are additional conversion-boundary
items. The report places dryer/grinder capital and operation in its feedstock
logistics price. This model adds the dryer explicitly while retaining common
feed prices. Milling and contaminant removal remain outside this boundary.

Ammonia/hydrazine storage, their pumps and the flare are included in the SMR
package. Hydrocracker auxiliary tags are included in its package. They are
listed as included scope rather than charged again. Appendix B gives C101 a
zero MW anchor; its nonzero equipment cost is scaled by dry throughput instead.
The E180/E181 equipment-specification descriptions are reversed relative to the
cost table; the cost-table tags and the specification duty/area pairs are
retained and identified in the calculation comments.

Table 14 consumable/chemical/disposal prices use their stated 2007 or 2011
source year and QSDsan PCEPI to obtain 2020 dollars. Water cents, US gallons,
standard cubic feet at 60 F, pounds and short tons are converted explicitly.
The Table 14 hydrogen-catalyst charge is retained literally as 3.6 USD per
1000 scf H2 (2007), not silently changed to another unit. This material expense
requires checking before economic interpretation.

Table 15's 4,055,000 USD/year salary total and 83-position reference roster are
retained. PCEPI converts the 2011 total to 2020 dollars. Staffing scales with dry
throughput to the 0.25 power as an explicit scenario; both product scenarios use
the same staffing basis at the same feed/capacity. Shared labor burden,
maintenance, insurance, tax, depreciation, debt, startup and capital policies
remain those of the common framework. The report's own project financing is not
substituted for those common assumptions.

Thermal duties include reaction enthalpy, native water evaporation/condensation,
explicit organic vaporization, sensible loads, motor dissipation and heat losses.
Internal recuperation uses native counter-current heat exchange with a 20 K
minimum approach. Individual equipment scales with the calculated molecular
flow, volume, power or thermal duty, according to its Appendix B basis.
Exhaust heat-exchanger areas use actual native exhaust enthalpy and the report
duty/area pairs at fixed U/approach. These remain lumped engineering estimates.
The electricity and external-heat tariffs come from Economics. Onsite cooling
water, chemicals and power are separately inventoried, so a second cooling
service tariff is not added. The air-cooling share is 80%; tower makeup uses
Table 13's 29/4902 circulation ratio. Packed catalyst density (500 kg/m3),
cooling/boiler dosing (2/1 mg/kg water), storage time (72 h), circulation pressure
drops and recuperator approach temperatures are engineering assumptions, not report data.
Compressor pressure ratios use the Appendix A operating streams, rather than
equating partial pressure with total suction pressure or using equipment design
labels.

The steam-driver loop uses Appendix A S733/S763/S764: 127,950 lb/h circulating
steam at 750 F/670 psia, a 1% extraction, and expansion to 17 psia with 98%
vapor quality. IAPWS-95 water properties determine its boiler duty, shaft work
and condenser load. Driver conversion efficiency is 75%, transferred explicitly
from the report's alternate-reformer Table D-3. Its makeup goes through PWC.
The model assigns steam-driver/condenser capital to the SMR package's associated
OSBL scope; the base-case Appendix B has no separate quotation. Grid demand is
the simulated mechanical load less this recovered shaft work, including the
char-combustor air compressor. Boiler heat and condenser load remain in the
energy balance; recovered power is not a free utility credit.

Native BioSTEAM ProcessWaterCenter balances steam/cooling demands, recovered
condensate and fresh makeup. A small subclass retains the native network and
cost algorithms and accounts for recycle cooling and pump dissipation. QSDsan
mixers implement the biobinder offsite wastewater/solid-disposal boundary.
Table 14 volume-based wastewater fees and short-ton solid fees are applied.
Negative feed prices generate one gate-fee revenue entry and no second tipping
fee is added.

LCA
---

``result.to_qsdsan(factors)`` attaches QSDsan StreamImpactItem objects for the
actual feedstock, natural gas, sulfiding agent and disposal streams, with other
ImpactItem objects for utilities and component-level consumables. Every nonzero
inventory activity requires an explicit factor, including explicit zeros.

Factors are kg CO2-eq per kg, kWh or MJ identified by the inventory key. Natural
gas factors cover upstream supply. Direct fossil CO2 is separate from biogenic
CO2; do not include combustion again in the natural-gas factor. Feedstock burdens
and avoided-disposal credits must be specified explicitly. No product-use credit
is inferred. Synthetic factors in the reference review check accounting only.

Validation and interpretation
-----------------------------

``results/reference_review.json`` records observed versus reported yields,
properties and utilities, as well as the exact Appendix B subtotal and a QSDsan
inventory reconciliation. ``results/feed_capacity_review.json`` records the
five shared feeds at 1, 100 and 2000 wet metric tonnes/day in both scenarios.
``results/review.json`` contains the complete paired 100 t/day food baseline.

Numerical acceptance requires unit/system mass and CHONS closure, ash closure,
no negative flows, an energy balance including losses and shaft work, native
auxiliary mass/energy closure, exact capital reconciliation, finite inventories,
F-3 constant transcription checks and PWC demand closure. The 110 dry short-ton/day food pair passes these checks. The archived
30-case matrix predates the normal-boiling cut model and is not current
validation of those updated cuts. API checks also cover common
finance/feed pricing, HHV revenue, HDO-only bypass, strict JSON, QSDsan accounting,
repeated simulation, and restoration of global settings.

The molecular wood reference reproduces F-2/F-6 dry profiles, primary pyrolysis
yields, char HHV, upgraded-oil HHV/oxygen and oil carbon retention within declared
tolerances. It does not reproduce all report fuel yields, density or utilities.
This prevents interpreting relative IRRs as a validated process comparison.
``comparison_ready`` remains false. Numerical closure verifies the implementation;
it does not supply independent waste-feed or thermophysical validation.

Archived wood-reference results
-------------------------------

The complete targets, tolerances and residuals are in ``reference_review.json``.

.. list-table:: Molecular design-point review
   :header-rows: 1

   * - Metric
     - Model
     - PNNL
   * - whole oil HHV (MJ/kg wet oil)
     - 17.344
     - 16.9
   * - char HHV (MJ/kg whole char)
     - 28.957
     - 28.81
   * - upgraded oil HHV (MJ/kg dry oil)
     - 44.315
     - 44.3
   * - upgraded oil density (g/mL)
     - 0.8027
     - 0.848
   * - gasoline yield (gal/dry short ton)
     - 52.644
     - 39.9
   * - diesel yield (gal/dry short ton)
     - 31.103
     - 43.7
   * - hydrocracker hydrogen (kg H2/kg dry pyrolysis oil)
     - 0.0035501
     - 0.009
   * - natural gas (MMscf/day natural gas)
     - 1.9971
     - 3.7
   * - electricity (kWh/gal blendstocks)
     - 2.0778
     - 1.27
   * - water (gal makeup/gal blendstocks)
     - 1.376
     - 1.49
   * - imported heat (MW)
     - 4.2684
     - 0


110 dry short-ton/day food-waste workbook
-----------------------------------------

``results/food_110_dry_short_tpd.xlsx`` compares hydrotreating off and on at
110 dry US short tons per operating day (99,790.3214 kg/day). The common food
feed has 27.7654% effective solids, giving 359.405308 wet metric tonnes/day.
The on case includes the hydrocracking train. ``markets='saf'`` selects the SAF
module gasoline/diesel volumetric-price proxies, adjusted from 2022 dollars
to 2020 using QSDsan PCEPI and converted to mass prices with actual product
densities at 40 C. This saved paired workbook uses the Henry Hub HHV proxy
for its off case. The current bio-oil default is specified below.

The workbook includes native TEA outputs, common direct/indirect capital costs,
operating-cost detail, cash flows, 245 unique process/auxiliary stream objects,
and all nonzero component flows. The TIC label follows the reference TEA-sheet
convention of total indirect cost; installed equipment cost and TCI are separate.
Native system material/sales/utility diagnostics are distinguished from the
common-framework cost overrides used by the TEA. Gate income is counted once.

Generate the simulation data, then build the workbook::

    python -B deploy/technologies/pyrolysis/food_report.py --dry-short-tons-day 110
    node deploy/technologies/pyrolysis/build_workbook.mjs

The builder uses the artifact-tool runtime. Workbook formatting, native source
links and native Excel checks accompany the saved study deliverable. Numeric
results are snapshots; the shared discount-rate cell recalculates Excel NPV.
The source reference workbook is read only and its financial assumptions and
scenario results are not imported.

Residual-heating-oil bio-oil price
---------------------------------

``process_settings.product_price_dct['bio_oil']`` contains the 2020 U.S.
residual fuel oil sales-for-resale price (1.143 USD/US gal), the No. 6 HHV
(0.150 MMBtu/US gal), and the 15% energy-value discount. Active source URLs
and reference values are recorded beside the dictionary and in the price audit.
The resulting price is 6.139011488 USD/GJ HHV. The market values the actual
condensed and filtered product, including water; no dewatering is implied.
Explicit market overrides remain available, and ``markets='saf'`` is unchanged.

``results/food_110_bio_oil_residual_2020.xlsx`` contains the hydrotreating-OFF
rerun with this price. Its TEA layout uses black column headers, Aptos Narrow
11-point text, accounting formats, and grouped capital and operating rows.
All unique process and auxiliary streams, compositions, equipment and cash
flows are included. The only editable return driver is the Excel NPV discount
rate; changing process or product-price assumptions requires a simulation rerun.

Generate only the off case and write a separate workbook::

    python -B deploy/technologies/pyrolysis/food_report.py --scenario bio_oil --dry-short-tons-day 110 --output deploy/technologies/pyrolysis/results/food_110_bio_oil_residual_2020.json
    node deploy/technologies/pyrolysis/build_workbook.mjs --bio-oil-only --source=deploy/technologies/pyrolysis/results/food_110_bio_oil_residual_2020.json --output=deploy/technologies/pyrolysis/results/food_110_bio_oil_residual_2020.xlsx
