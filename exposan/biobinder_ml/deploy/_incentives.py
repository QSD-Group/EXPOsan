# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''

"""Opt-in U.S. waste-conversion incentive scenarios for BioSTEAM/QSDsan.

All money is USD in the TEA's declared dollar year. Liquid volumes are physical
US gallons; gaseous 45Z quantities require that program's gallon-equivalent
definition. RIN equivalents, gasoline-gallon equivalents and 45Z equivalents
are different quantities. Energy helpers use MJ LHV. Fuel-standard CI is
g CO2e/MJ; 45Z uses kg CO2e/mmBtu and 45V uses kg CO2e/kg H2. Approved pathway
CI is a separate input from a system-level LCA result.

Use ``cls=with_incentives(BiobinderTEA)`` when calling ``create_tea``;
then set ``tea.incentive_schedule = lambda: {2027: annual_support, ...}``.
The callable is evaluated on every TEA calculation, including solve_price,
so it can read current simulated flows. Values are realized AFTER-TAX cash
receipts; do not also add them to stream prices or taxable sales. Gross taxable
RIN/REC/carbon sales belong in native sales, not an untaxed incentive array.
``tax_credit_schedule`` separately applies nonrefundable credits against native
tax liability; unabsorbed credits are not automatically carried or refunded.
Grants requiring basis/depreciation changes need a project-specific TEA subclass.
No financial helper changes LCA characterization factors or inventories.
"""

from dataclasses import dataclass
from math import floor, isfinite

__all__ = (
    'annual_quantity', 'production_support', 'rin_support', 'rng_rin_support',
    'clean_fuel_support', 'section45z_support', 'section45z_gaseous_support',
    'section45v_support', 'section45q_support',
    'capital_grant', 'investment_credit', 'verified_carbon_support',
    'Support', 'support_schedule', 'with_incentives',
    'set_financing', 'lca_carbon_intensity',
)


def _nonnegative(value, name):
    value = float(value)
    if not isfinite(value) or value < 0:
        raise ValueError(f'{name} must be finite and nonnegative')
    return value


def _fraction(value, name):
    value = _nonnegative(value, name)
    if value > 1:
        raise ValueError(f'{name} must be between zero and one')
    return value


def annual_quantity(stream, tea, *, basis='kg', eligible_fraction=1.,
                    lhv_MJ_per_kg=None):
    """Annual output from current kg/h or m3/h stream flow and TEA hours.

    ``basis`` is 'kg', 'US_gal', or 'MJ_LHV'. LHV must be supplied explicitly
    for energy output; do not substitute a stream's HHV. Eligibility and
    destination allocation are represented by eligible_fraction.
    """
    hours = _nonnegative(tea.operating_hours, 'operating_hours')
    fraction = _fraction(eligible_fraction, 'eligible_fraction')
    if basis == 'US_gal':
        hourly = _nonnegative(stream.F_vol, 'F_vol') / 0.003785411784
    elif basis in ('kg', 'MJ_LHV'):
        hourly = _nonnegative(stream.F_mass, 'F_mass')
        if basis == 'MJ_LHV':
            if lhv_MJ_per_kg is None:
                raise ValueError('MJ_LHV requires lhv_MJ_per_kg')
            hourly *= _nonnegative(lhv_MJ_per_kg, 'lhv_MJ_per_kg')
    else:
        raise ValueError("basis must be 'kg', 'US_gal', or 'MJ_LHV'")
    return hourly * hours * fraction


# USDA advanced biofuel production payments:
# https://www.rd.usda.gov/programs-services/energy-programs/advanced-biofuel-payment-program
# Examples of state product credits (check product, recipient and award caps):
# https://www.revenue.state.mn.us/sustainable-aviation-fuel-credit
# https://tax.illinois.gov/forms/sales/aviation/st-70-instructions.html
# https://opportunityiowa.gov/business/financial-assistance/sustainable-aviation-fuel-production-tax-credit-program
# https://legislature.maine.gov/statutes/36/title36sec5219-XX.html
def production_support(quantity, rate, *, eligible=False, retained_share=1.,
                       realization=1., cap=None):
    """Annual receipts; quantity and $/quantity rate must use matching units.

    Cap applies to gross program award before ownership/transfer discounts.
    For taxable revenue, account for taxes before passing receipts to TEA.
    """
    gross = _nonnegative(quantity, 'quantity') * _nonnegative(rate, 'rate')
    if cap is not None:
        gross = min(gross, _nonnegative(cap, 'cap'))
    share = _fraction(retained_share, 'retained_share')
    realized = _fraction(realization, 'realization')
    return gross * share * realized if eligible else 0.


# EPA approved feedstock/process/fuel pathways:
# https://www.epa.gov/renewable-fuel-standard-program/approved-pathways-renewable-fuel
def rin_support(gallons, price_per_RIN, equivalence_value, **kwargs):
    """Approved eligible gallons times RIN equivalence times $/RIN.

    Liquid-fuel gallons only; use rng_rin_support for eligible CNG/LNG energy.
    No D-code or pathway approval is inferred. kwargs match production_support.
    This is a gross taxable credit sale, not a federal income-tax credit.
    """
    return production_support(
        gallons, _nonnegative(price_per_RIN, 'price_per_RIN')
        * _nonnegative(equivalence_value, 'equivalence_value'), **kwargs)


# RFS renewable CNG/LNG equivalence is 77,000 Btu LHV per RIN:
# https://www.ecfr.gov/current/title-40/section-80.1415
# https://www.govinfo.gov/content/pkg/CFR-2025-title40-vol19/pdf/CFR-2025-title40-vol19-chapI.pdf
def rng_rin_support(energy_MJ_LHV, price_per_RIN, *, eligible_fraction=1.,
                    **kwargs):
    """Gross RIN sales from annual qualifying RNG energy, not gas gallons.

    Metered eligible fuel must meet the approved pathway and transportation-use
    rules. Allocate D3/D5 batches separately; this helper assigns no D-code.
    HHV meters need the prescribed, documented conversion before this call.
    Ownership, sale timing and tax treatment remain explicit caller inputs.
    """
    # International Table Btu: 1 Btu = 0.00105505585262 MJ.
    # https://www.nist.gov/pml/special-publication-811/nist-guide-si-appendix-b-conversion-factors
    eligible_MJ = (_nonnegative(energy_MJ_LHV, 'energy_MJ_LHV')
                   * _fraction(eligible_fraction, 'eligible_fraction'))
    rins = eligible_MJ / (77000. * 0.00105505585262)
    return production_support(rins, price_per_RIN, **kwargs)


# Destination-specific clean fuel programs; use each program's actual rules:
# https://ww2.arb.ca.gov/our-work/programs/low-carbon-fuel-standard/about
# https://www.oregon.gov/deq/ghgp/cfp/pages/cfp-overview.aspx
# https://ecology.wa.gov/air-climate/reducing-greenhouse-gas-emissions/clean-fuel-standard
# https://www.env.nm.gov/clean-transportation-fuel-program/
def clean_fuel_support(energy_MJ, benchmark_ci, pathway_ci,
                       price_per_tonne, *, energy_economy_ratio=1., **kwargs):
    """Illustrative positive CI-difference revenue, not a compliance engine.

    energy_MJ is actual eligible fuel energy and energy_economy_ratio is the
    approved application-specific EER. The illustrative credited mass is
    energy_MJ * (benchmark_ci * EER - pathway_ci) / 1e6. Caller must check
    jurisdiction-specific equations, pathway, destination and reporting rules.
    Excess CI earns zero here;
    compliance deficits are not modeled by this function.
    """
    if not all(isfinite(float(i)) for i in (benchmark_ci, pathway_ci)):
        raise ValueError('CI values must be finite')
    eer = _nonnegative(energy_economy_ratio, 'energy_economy_ratio')
    if eer == 0:
        raise ValueError('energy_economy_ratio must be positive')
    rate = max(0., float(benchmark_ci) * eer - float(pathway_ci)) / 1e6
    rate *= _nonnegative(price_per_tonne, 'price_per_tonne')
    return production_support(energy_MJ, rate, **kwargs)


# IRS 45Z overview and emissions guidance:
# https://www.irs.gov/credits-deductions/clean-fuel-production-credit
# https://www.irs.gov/pub/irs-drop/n-26-53.pdf
# Proposed implementation regulations (distinguish proposal from enacted law):
# https://www.federalregister.gov/documents/2026/02/04/2026-02246/section-45z-clean-fuel-production-credit
def section45z_support(gallons, emissions_rate, applicable_amount, *,
                       baseline, negative_rate_allowed=False, **kwargs):
    """Illustrative 45Z calculation with nearest-0.1 factor rounding (half-up).

    For liquids, gallons means physical US gallons. For gaseous fuel use the
    approved 45Z equivalent quantity, preferably section45z_gaseous_support.
    emissions_rate and baseline must share kg CO2e/mmBtu statutory units
    (not g/MJ). Caller supplies the applicable indexed amount,
    certification and negative-rate permission. Calendar windows belong in
    Support; no current-law dates/rates are hard-coded.
    """
    baseline = _nonnegative(baseline, 'baseline')
    if baseline == 0 or not isfinite(float(emissions_rate)):
        raise ValueError('positive baseline and finite emissions_rate required')
    if emissions_rate < 0 and not negative_rate_allowed:
        raise ValueError('negative emissions rate requires explicit permission')
    # https://www.irs.gov/instructions/i7218
    factor = floor(max(0., (baseline - emissions_rate) / baseline) * 10 + .5) / 10
    return production_support(
        gallons, _nonnegative(applicable_amount, 'applicable_amount') * factor,
        **kwargs)


# Non-liquid 45Z equivalent quantity is distinct from an RFS RIN equivalent:
# https://www.irs.gov/irb/2025-06_IRB
# https://www.federalregister.gov/documents/2026/02/04/2026-02246/section-45z-clean-fuel-production-credit
def section45z_gaseous_support(pounds, emissions_rate, applicable_amount, *,
                              lhv_Btu_per_pound, btu_per_gallon_equivalent,
                              baseline, **kwargs):
    """45Z gross credit from pounds and a declared approved LHV conversion.

    Initial guidance/proposed rules use 116,090 Btu LHV per non-liquid gallon
    equivalent. Require the caller to supply the rule applicable to the claim
    year and fuel. Round the per-pound equivalent to five decimals before
    multiplying by pounds, as in the guidance example. This is not rounding
    total annual energy. No RIN conversion, approval or realization is inferred.
    """
    divisor = _nonnegative(btu_per_gallon_equivalent,
                           'btu_per_gallon_equivalent')
    if divisor == 0:
        raise ValueError('btu_per_gallon_equivalent must be positive')
    lhv = _nonnegative(lhv_Btu_per_pound, 'lhv_Btu_per_pound')
    if lhv == 0:
        raise ValueError('lhv_Btu_per_pound must be positive')
    per_pound = floor(lhv / divisor * 1e5 + .5) / 1e5
    equivalents = _nonnegative(pounds, 'pounds') * per_pound
    return section45z_support(equivalents, emissions_rate, applicable_amount,
                              baseline=baseline, **kwargs)


# Capital assistance / principal-forgiveness screening sources:
# https://www.epa.gov/cwsrf/cwsrf-eligibilities-factsheets
# https://www.epa.gov/cwsrf/cwsrf-emerging-contaminants-frequent-questions-and-answers
# https://www.rd.usda.gov/programs-services/energy-programs/rural-energy-america-program-renewable-energy-systems-energy-efficiency-improvement-guaranteed-loans
def capital_grant(eligible_capital, award_fraction, *, eligible=False, cap=None):
    """One-time gross award; does not reduce FCI, debt, or tax basis.

    Apply once in the actual receipt year. Account separately for grant
    taxation, basis adjustments, eligible asset allocation and debt sizing.
    A loan guarantee is not a capital grant.
    """
    return production_support(eligible_capital,
                              _fraction(award_fraction, 'award_fraction'),
                              eligible=eligible, cap=cap)


# https://uscode.house.gov/us/usc/t26/s45V/
def section45v_support(hydrogen_kg, emissions_rate, credit_rates, **kwargs):
    """Gross 45V credit from pure H2 kg and well-to-gate kg CO2e/kg H2.

    credit_rates are the four published tier rates in descending-CI order,
    in the TEA dollar year and including the elected wage multiplier.
    Eligibility and verification remain
    explicit production_support inputs. Calendar duration is not inferred.
    """
    if not isfinite(float(emissions_rate)):
        raise ValueError('finite 45V emissions_rate required')
    rates=tuple(_nonnegative(x, 'credit rate') for x in credit_rates)
    if len(rates)!=4 or tuple(sorted(rates))!=rates:
        raise ValueError('four ascending published 45V tier rates required')
    rate=(rates[3] if emissions_rate < .45 else rates[2] if emissions_rate < 1.5
          else rates[1] if emissions_rate < 2.5 else rates[0] if emissions_rate <= 4 else 0.)
    return production_support(hydrogen_kg,rate,**kwargs)


# https://uscode.house.gov/us/usc/t26/s45Q/
def section45q_support(stored_tonnes_CO2, rate_per_tonne, *,
                       captured_tonnes_CO2=None, minimum_capture=12500., **kwargs):
    """Gross industrial 45Q credit on verified stored pure carbon-oxide tonnes.

    The caller supplies the applicable facility threshold, rate, storage/MRV
    qualification and claim ownership. Captured gas mass is not stored CO2.
    """
    stored = _nonnegative(stored_tonnes_CO2, 'stored_tonnes_CO2')
    captured = stored if captured_tonnes_CO2 is None else _nonnegative(
        captured_tonnes_CO2, 'captured_tonnes_CO2')
    if stored > captured + 1e-8:
        raise ValueError('stored CO2 exceeds captured CO2')
    quantity = stored if captured >= _nonnegative(minimum_capture, 'minimum_capture') else 0.
    return production_support(quantity, rate_per_tonne, **kwargs)


# Investment credits are tax benefits, not reductions in installed equipment cost:
# https://www.irs.gov/instructions/i3468
def investment_credit(eligible_basis, credit_fraction, **kwargs):
    """Gross investment credit before liability, transfer and basis adjustments.

    Supply the asset-qualified basis and applicable rate. Use a tax-credit
    schedule for absorbed nonrefundable credits or the after-tax cash schedule
    for legally realized transfer/elective-pay proceeds, never both. Implement
    section 50(c), recapture and depreciation in the owning TEA asset ledger.
    """
    return production_support(eligible_basis,
                              _fraction(credit_fraction, 'credit_fraction'),
                              **kwargs)


# Verified removal units require their own protocol, issuance and ownership:
# https://puro.earth/cdr-infrastructure/methodologies/
# https://verra.org/methodologies/vm0044-biochar-utilization-in-soil-and-non-soil-applications-v1-2/
def verified_carbon_support(issued_tonnes_CO2e, price_per_tonne, **kwargs):
    """Gross sales of issued net carbon credits, not modeled avoided GWP.

    Input must already reflect the protocol's baseline, lifecycle emissions,
    durability, leakage and buffer/uncertainty deductions. Raw char mass,
    biogenic-carbon inventory and negative QSDsan GWP are not credit units.
    Verification/registry costs belong in VOC/FOC; sales are ordinarily taxable.
    """
    return production_support(issued_tonnes_CO2e, price_per_tonne, **kwargs)


@dataclass(frozen=True)
class Support:
    """Ownership ledger entry with inclusive calendar-year receipt window.

    annual_cash is an after-tax USD amount or callable(year) -> amount.
    Distinct IDs identify distinct claims, including recipient/destination;
    duplicate IDs are rejected. Caller verifies stacking across facilities.
    lifetime_cap limits realized cash, not a statutory gross-award cap.
    Model statutory caps before transfer discounts in production_support.
    """
    claim_id: str
    recipient: str
    start_year: int
    end_year: int
    annual_cash: object
    eligible: bool = False
    lifetime_cap: float = None


def support_schedule(supports):
    """Combine enabled ledger claims as {calendar_year: after_tax_USD}.

    Recompute inside a TEA schedule callable for flow-dependent scenarios.
    Expiry is applied to actual calendar years, never years since startup.
    """
    schedule, seen = {}, set()
    for claim in supports:
        if not claim.claim_id or not claim.recipient or claim.claim_id in seen:
            raise ValueError('claims require unique IDs and explicit recipients')
        seen.add(claim.claim_id)
        if (not isinstance(claim.start_year, int)
                or not isinstance(claim.end_year, int)
                or claim.end_year < claim.start_year):
            raise ValueError('claim years must be ordered integers')
        remaining = (float('inf') if claim.lifetime_cap is None else
                     _nonnegative(claim.lifetime_cap, 'lifetime_cap'))
        if not claim.eligible:
            continue
        for year in range(claim.start_year, claim.end_year + 1):
            cash = (claim.annual_cash(year) if callable(claim.annual_cash)
                    else claim.annual_cash)
            cash = min(_nonnegative(cash, 'annual_cash'), remaining)
            schedule[year] = schedule.get(year, 0.) + cash
            remaining -= cash
    return schedule


# BioSTEAM TEA implementation, including the native tax/incentive hook:
# https://github.com/BioSTEAMDevelopmentGroup/biosteam/blob/master/biosteam/_tea.py
def with_incentives(base_tea):
    """Return TEA subclass integrating realized receipts into native cash flow.

    Works with the local BioSTEAM five-argument tax/incentive hook and derived
    QSDsan TEAs. Use as create_tea(..., cls=with_incentives(BiobinderTEA)).
    Set incentive_schedule AFTER construction to a mapping or zero-argument
    callable returning a mapping. Default is no support. Native NPV/IRR and
    solve_price use the same receipts. Existing base-class incentives persist.
    The first array year is duration[0] - len(construction_schedule).
    No startup proration is inferred; supply actual first-year eligible output.
    tax_credit_schedule follows the same mapping/callable/calendar convention,
    but reduces tax only up to the native positive liability in that year.
    It implements no general-business-credit limit, carryback, carryforward,
    state/federal tax interaction or recapture. Supply independently eligible
    usable credits within the appropriate jurisdiction's liability pool;
    aggregate native tax cannot establish separate federal/state eligibility.
    Transfer/elective-pay cash belongs in incentive_schedule
    after realization adjustments and must not also reduce tax here.
    Alternatively, monetized_tax_credit_schedule applies each gross eligible
    credit against remaining tax and puts only its unused portion into native
    incentives at unused_credit_realization. This is an explicit monetization
    assumption, not automatic statutory refundability. Never duplicate the same
    claim in incentive_schedule. Eligibility, ownership and calendar windows
    remain the caller's responsibility.
    """
    class IncentivizedTEA(base_tea):
        incentive_schedule = None
        tax_credit_schedule = None
        monetized_tax_credit_schedule = None
        unused_credit_realization = 1.

        def _fill_tax_and_incentives(self, incentives, taxable_cashflow,
                                     nontaxable_cashflow, tax, depreciation):
            super()._fill_tax_and_incentives(
                incentives, taxable_cashflow, nontaxable_cashflow, tax,
                depreciation)
            credits = self.tax_credit_schedule
            if callable(credits):
                credits = credits()
            first_year = self.duration[0] - len(self.construction_schedule)
            monetized = self.monetized_tax_credit_schedule
            if callable(monetized):
                monetized = monetized()
            if monetized is not None:
                if credits is not None:
                    raise ValueError('Use one tax-credit ledger to avoid duplicate claims')
                realization = _fraction(self.unused_credit_realization,
                                        'unused_credit_realization')
                for year, credit in monetized.items():
                    if type(year) is not int:
                        raise ValueError('credit keys must be integer calendar years')
                    credit = _nonnegative(credit, 'monetized tax credit')
                    index = year - first_year
                    if 0 <= index < len(tax):
                        absorbed = min(credit, max(0., float(tax[index])))
                        tax[index] -= absorbed
                        incentives[index] += (credit - absorbed) * realization
            if credits is not None:
                for year, credit in credits.items():
                    if type(year) is not int:
                        raise ValueError('credit keys must be integer calendar years')
                    credit = _nonnegative(credit, 'scheduled tax credit')
                    index = year - first_year
                    if 0 <= index < len(tax):
                        tax[index] -= min(credit, max(0., float(tax[index])))
            schedule = self.incentive_schedule
            if callable(schedule):
                schedule = schedule()
            if schedule is None:
                return
            for year, cash in schedule.items():
                if type(year) is not int:
                    raise ValueError('schedule keys must be integer calendar years')
                cash = _nonnegative(cash, 'scheduled cash')
                index = year - first_year
                if 0 <= index < len(incentives):
                    incentives[index] += cash

    IncentivizedTEA.__name__ = f'Incentivized{base_tea.__name__}'
    return IncentivizedTEA


# Financing programs (loans/guarantees are distinct from capital grants):
# https://www.rd.usda.gov/programs-services/energy-programs/biorefinery-renewable-chemical-and-biobased-product-manufacturing-assistance-program
# https://www.epa.gov/cwsrf/about-cwsrf
# https://www.epa.gov/water-infrastructure/water-infrastructure-wifia-program
def set_financing(tea, *, interest, years, fraction):
    """Set concessional debt terms in-place; return previous terms for reset.

    A guarantee changes debt availability/terms, never product revenue.
    fraction is BioSTEAM's project finance fraction, not the lender's federal
    guarantee percentage. Combine multiple tranches outside this helper.
    """
    interest = _nonnegative(interest, 'interest')
    fraction = _fraction(fraction, 'fraction')
    if not isinstance(years, int) or years <= 0:
        raise ValueError('years must be a positive integer')
    previous = dict(interest=tea.finance_interest, years=tea.finance_years,
                    fraction=tea.finance_fraction)
    tea.finance_interest = interest
    tea.finance_years = years
    tea.finance_fraction = fraction
    return previous


# QSDsan LCA implementation: annual totals and product allocation:
# https://github.com/QSD-Group/QSDsan/blob/main/qsdsan/_lca.py
def lca_carbon_intensity(lca, annual_energy_MJ, *, indicator='GWP',
                         allocated_streams=None):
    """Diagnostic g CO2e/MJ using a QSDsan kg-CO2e indicator.

    Without allocated_streams this uses total system annual impacts. Supply
    product streams for QSDsan's energy allocation. Neither result establishes
    a regulatory pathway CI. Indicator units must be kg CO2e; verify them.
    Financial support does not change this physical environmental result.
    """
    energy = _nonnegative(annual_energy_MJ, 'annual_energy_MJ')
    if energy == 0:
        raise ValueError('annual_energy_MJ must be positive')
    if allocated_streams is None:
        impacts = lca.get_total_impacts(annual=True)
    else:
        impacts = lca.get_allocated_impacts(
            streams=allocated_streams, allocate_by='energy', annual=True)
    impact = float(impacts[indicator])
    if not isfinite(impact):
        raise ValueError('LCA impact must be finite')
    return impact * 1000 / energy


#region Carbon accounting and BioSTEAM cash-flow notes
# Review date: 2026-11-23. Scope: U.S. federal and all 50 states. Program
# identification is not eligibility, open funding, an award or assured revenue.
# Utility/local contracts remain project-specific; an unresolved entry is not
# zero support or proof of absence. Numerical helpers stay disabled by default.
#
# BioSTEAM notation and implementation:
# S: taxable product/service, RIN, LCFS, REC and voluntary-carbon-credit sales.
# C (VOC/FOC): verification, registration, transaction and operating costs.
# T: income-tax liability. tax_credit_schedule reduces positive current native
# liability only; independently limit claims to the eligible jurisdiction/pool.
# It does not calculate carryovers, refundability or general-business-credit caps.
# I: realized after-tax incentive/transfer/elective-pay cash. Never enter the
# same credit in both tax_credit_schedule and incentive_schedule or S.
# D: depreciation. Grants/ITCs can change basis and recapture. Apply those
# effects to the owning asset/tax ledger rather than assuming an I payment
# leaves all depreciation unchanged. No ITC changes physical equipment cost.
# FCI/TDC and WC: fixed capital, depreciable capital and working capital. A
# sales/use-tax exemption reduces actual eligible purchase/basis; property-tax
# relief reduces the property-tax FOC component. Do not also add the saving to I.
# Loan/LP/LI: debt funding, payments and interest. A guarantee percentage is not
# finance_fraction; guarantees and concessional debt are not grants or sales.
# Year-specific taxable grants need a pre-tax adapter preserving loss treatment
# and native NPV/IRR/solve_price, or externally computed after-tax incremental
# cash. The existing I hook does not compute taxes on gross taxable grants.
# Native cash-flow table amounts are MM$; helper/schedule inputs are USD.
# Align rates/caps and model money to one price year, convert once, and retain
# actual receipt years, expiry, indexing, eligibility, ownership and realization.
# https://github.com/BioSTEAMDevelopmentGroup/biosteam/blob/master/biosteam/_tea.py
#
# Fuel-standard CI: use the destination's approved pathway/model version,
# benchmark year and vehicle/fuel EER. Inventory feedstock source/counterfactual,
# transport, moisture/biogenic/fossil fractions, power/heat/H2, methane leaks,
# venting/flaring, yields, gas cleanup/compression/liquefaction, distribution,
# dispensing and use-stage emissions. Apply prescribed coproduct allocation,
# GWP factors and permitted avoided emissions. Generic avoided-landfill GWP
# does not establish pathway CI. CA/OR/WA/NM methods are not interchangeable.
# 45Z: IRS annual table/authorized 45ZCF-GREET or provisional rate; statutory
# units are kg CO2e/mmBtu, not g/MJ. Apply the permitted manure counterfactual.
# 45V: well-to-production-gate kg CO2e/kg H2, 45VH2-GREET/authorized PER;
# required electricity attributes, upstream CH4 and third-party verification.
# 45Q: qualified captured carbon oxide and storage MRV, or approved utilization
# ISO 14040/14044 LCA. Ordinary carbon retained in char is not captured CO2.
# https://www.irs.gov/pub/irs-drop/n-26-53.pdf
# https://www.irs.gov/instructions/i7210
# https://www.irs.gov/instructions/i8933
# https://ww2.arb.ca.gov/resources/documents/lcfs-life-cycle-analysis-models-and-documentation
#
# Carbon removals/abatement: methodology-specific baseline, additionality,
# cradle-to-final-fate emissions, durability, leakage, buffer/uncertainty,
# third-party verification, issuance and attribute ownership. Measure dry char,
# organic C, H/Corg, contaminants, upstream/process energy and CH4/N2O,
# transport, application and later fate. Raw carbon and negative system GWP are
# not issued tCO2e. Use the protocol's GWP version, time horizon and allocation.
# Puro Biochar Edition 2025 v2 and Verra VM0044 v1.2 are separate methods.
# VM0044 v1.2 excludes HTC and torrefaction. Hydrochar needs a methodology that
# accepts the actual material/process; soil use alone is insufficient. Compost
# methane-avoidance credits are distinct from verified soil-carbon storage.
# https://puro.earth/methodologies/biochar/
# https://verra.org/wp-content/uploads/2025/06/VM44_v1.2_clean-1.pdf
#
# REC/AEC/T-REC: meter qualifying electricity/useful heat and satisfy the state
# resource/emissions rules. Fuel or char sales alone do not issue certificates.
# Grants/conservation payments use award/practice-specific GHG methods and
# funded asset/land-manager boundaries; estimates do not issue carbon credits.
# AD-CHP is not AD-RNG: qualifying upgrading, destination and registration are
# required for RNG fuel credits. Mixed food/sludge/manure gas is not all D3;
# apply EPA feedstock/converted-fraction allocation and separate D-code batches.
# HTG gases need accepted pathways; industrial gas/heat is not transportation
# fuel. H2 may require a PER. HTC has no general hydrochar-production credit.
# Raw pyrolysis oil needs qualifying finishing/fuel quality, including the
# associated costs and emissions. Char burned as fuel is not durable removal.
# Compost/char customer grants and procurement create contracted sales demand;
# do not book customer assistance again as a producer award. Tipping fees in
# negative feedstock prices are not another avoided-disposal revenue stream.
# RIN/LCFS can be distinct lawful attributes; document each program/contract.
# Do not issue two removals for the same tonne; check 45Z/45V/45Q/ITC stacking.
# https://www.epa.gov/renewable-fuel-standard-program/approved-pathways-renewable-fuel
# https://uscode.house.gov/us/usc/t26/s45Z/
#endregion

#region Referenced federal and state incentive inventory
# Primary-source screening as of 2026-11-23. Read the accounting notes above.
# Each mechanism requires applicant/location/asset/program approval and actual
# funding/ownership. Dates and limitations below are not modeled cash awards.
# Federal and nationally accessible voluntary mechanisms:
#
# FEDERAL RFS_RIN: Renewable Fuel Standard D3/D5 and approved fuel pathways
# Processes: AD_RNG; HTG_methane_conditional; pyrolysis_transport_fuel_conditional
# Recipient: registered producer/RIN owner under accepted pathway; contractual retained
# share
# Cash flow: taxable_credit_sales
# Scope/eligibility: Registered renewable biomass/feedstock/process/final-fuel pathway
# and transport use/dispensing chain. D3 cellulosic versus D5 advanced is not automatic
# for a food/sludge/manure blend. Raw char, compost, hydrochar, industrial boiler fuel
# and hydrogen do not automatically earn these RNG RINs.
# Inventory: Meter eligible gas energy on LHV basis; gas quality and yield,
# batch/feedstock traceability, adjusted cellulosic content and converted fractions for
# co-digestion, pipeline injection/withdrawal, end-use records and
# ownership/QAP/attestation as applicable.
# Impact method/accounting: EPA-approved pathway lifecycle analysis and registration/40
# CFR80 subpartE; use approved feedstock-specific allocation, not total blended methane
# assumed D3.
# Status: active_program_pathway_specific
# https://www.govinfo.gov/content/pkg/CFR-2025-title40-vol19/xhtml/CFR-2025-title40-vol19-part80.html
# https://www.epa.gov/agstar/renewable-natural-gas-agricultural-based-adbiogas-systems
# https://www.epa.gov/renewable-fuel-standard-program/approved-pathways-renewable-fuel
#
# FEDERAL 45Z: Clean fuel production tax credit
# Processes: AD_RNG; HTG_transport_fuel_conditional;
# pyrolysis_upgraded_transport_fuel_conditional
# Recipient: registered domestic clean-fuel producer making a qualifying sale
# Cash flow: federal_tax_credit_or_6417_6418_proceeds
# Scope/eligibility: 2025-2029 eligible transportation-fuel sales; fuel CI <=50
# kgCO2e/mmBtu; feedstock sourcing, PWA/indexing, facility/ownership and
# prohibited-foreign-entity conditions. No credit merely for making crude pyrolysis oil,
# hydrochar, compost, char or an intermediate. Use approved table pathway or provisional
# emissions rate.
# Inventory: Feedstock source/origin; collection/transport, utilities/H2, fuel
# yields/energy, coproduct treatment, methane leakage and permitted waste counterfactual.
# For manure, substantiate animal type, animal counts and historical manure-management
# shares for each farm; absent substantiation means no farm-specific avoided-emission
# adjustment.
# Impact method/accounting: Current annual IRS emissions-rate table and permitted
# 45ZCF-GREET version/PER; fuel lifecycle boundary and program GWP factors. Notice2026-53
# requires distinct manure rates; non-manure fuel produced after2025 cannot use negative
# CI. Use only authorized manure negative rates; dairy/swine/other-manure availability
# differs by table/model version.
# Stacking: 45Z facility excludes credits allowed for45V, hydrogen48(a)(15), or45Q for
# the same taxable year. Separate RIN/LCFS attributes require ownership and program
# review; do not sell the same environmental attribute twice.
# Status: statute_and_notices_current_proposed_regulation_details_distinguished
# https://uscode.house.gov/us/usc/t26/s45Z/
# https://www.irs.gov/irb/2026-41_irb
# https://www.irs.gov/irb/2025-06_IRB
# https://www.govinfo.gov/content/pkg/FR-2026-02-04/pdf/2026-02246.pdf
# https://www.irs.gov/pub/irs-drop/n-25-10.pdf
#
# FEDERAL 45V: Clean hydrogen production credit / hydrogen ITC election
# Processes: HTG_hydrogen_conditional
# Recipient: qualified H2 facility owner/producer
# Cash flow: federal_tax_credit_or_6417_6418_proceeds
# Scope/eligibility: Verified qualified hydrogen <=4 kgCO2e/kg H2; ten-year production
# period; construction must begin before2028 under OBBBA. Fuel origin alone does not
# establish CI. PWA affects rate; qualified electricity attributes have
# additionality/time/location rules.48(a)(15) is an alternative election, not
# additive45V.
# Inventory: Feedstock sourcing, biogenic/fossil split, upstream CH4 leakage, gas cleanup
# and conversion/steam/heat/electricity, H2 purification/compression to modeled gate,
# coproducts, CCS if included and clean-electricity EAC evidence. Third-party
# verification; PER where process is not modeled.
# Impact method/accounting: 45VH2-GREET well-to-gate kgCO2e/kg H2 and applicable approved
# PER; do not substitute45ZCF-GREET, CA-GREET or generic system-GWP result.
# Stacking: No45V for facility with45Q credit for carbon-capture equipment included in
# it; no simultaneous45V and hydrogen48 election.45Z coordination applies by facility/tax
# year.
# Status: active_statutory_window_and_project_verification
# https://www.irs.gov/instructions/i7210
# https://uscode.house.gov/us/usc/t26/s45V/
# https://www.govinfo.gov/content/pkg/FR-2025-01-10/html/2024-31513.htm
#
# FEDERAL 45Q: Qualified carbon oxide capture, storage or utilization
# Processes: AD_upgrading_CO2_CCS_conditional; HTG_CCS_conditional;
# pyrolysis_CCS_conditional; HTC_CCS_conditional
# Recipient: capture-equipment owner or valid statutory transferee/electing claimant
# Cash flow: federal_tax_credit_or_6417_6418_proceeds
# Scope/eligibility: Qualifying captured CO2/CO, facility thresholds and
# equipment/construction timing, monitored secure storage or qualifying utilization;
# generally12-year credit period. Carbon remaining naturally in biochar/hydrochar/compost
# is not automatically captured qualified carbon oxide. Ordinary avoided GWP is not a45Q
# quantity.
# Inventory: Meter pure qualified carbon oxide tonnes, source and capture equipment,
# impurities, compression/transport, injection/storage MRV/leakage and contractual
# responsibility. Utilization requires net qualified amount approved by LCA.
# Impact method/accounting: Storage: applicable EPA GHGRP secure-storage MRV/approved
# standards. Utilization: ISO14040/14044 LCA with independent report and DOE technical
# review/IRS approval, program-specified GWP factors and counterfactual. Avoid using
# generic system negative GWP as stored tonnes.
# Stacking: 45V/45Z coordination and ownership elections; reflect recapture risk. OBBBA
# changed credit parity for equipment/facilities placed afterJuly4,2025; do not reuse an
# unqualified historical $60/$85 table.
# Status: active_project_and_MRV_specific
# https://www.irs.gov/instructions/i8933
# https://www.irs.gov/irb/2026-36_irb
# https://www.govinfo.gov/content/pkg/CFR-2025-title26-vol1/xhtml/CFR-2025-title26-vol1-part1-subjectgroup-id136.html
#
# FEDERAL 48_LEGACY_BIOGAS: Legacy energy investment credit for qualified biogas/CHP
# assets
# Processes: AD_RNG_conditional; AD_CHP_conditional
# Recipient: owner of eligible energy property
# Cash flow: investment_tax_credit_with_basis_adjustment
# Scope/eligibility: Legacy qualifying construction must begin before2025. Qualified
# biogas property includes eligible organic-to-gas system and gas cleaning/conditioning;
# methane-content requirement >=52% measured at qualifying output. Do not assign whole
# refinery cost or every HTG unit to biogas property. Asset-scope/PWA/bonus and recapture
# rules require verification.
# Inventory: Eligible asset cost and placed-in-service/construction evidence; property
# boundaries, gas composition and operating design. This is asset eligibility rather than
# a fuel CI credit.
# Impact method/accounting: IRC48 and Regulations1.48-9(e)(11); Form3468. Apply IRC50
# tax-basis/depreciation reductions as required, not just an after-tax cash receipt.
# Status: legacy_construction_window_not_blanket_new_2027_project_credit
# https://www.irs.gov/instructions/i3468
# https://www.govinfo.gov/content/pkg/CFR-2025-title26-vol1/xhtml/CFR-2025-title26-vol1-sec1-48-9.html
#
# FEDERAL 45Y_48E: Technology-neutral clean electricity PTC or ITC
# Processes: AD_CHP_conditional; HTG_power_conditional; pyrolysis_power_conditional;
# HTC_fuel_power_conditional
# Recipient: qualified electricity generation facility owner
# Cash flow: production_or_investment_tax_credit
# Scope/eligibility: Generation placed in service after2024 and qualifying emissions rate
# <=0; combustion/gasification technologies require designated lifecycle treatment.
# Biomass or waste origin does not automatically mean zero. Choose45Y or48E for same
# qualifying property/output; fuel/char sales alone do not qualify.
# Inventory: Physical feedstock and fuel actually used, upstream
# production/transport/leakage, combustion/process gases, generated electricity meter,
# coproducts, and any allowed counterfactual; no generic book-and-claim substitution for
# physical fuel.
# Impact method/accounting: 45Y/48E designated LCA model/table or PER; greenhouse-gas
# scope through electricity production. Generic negative waste-treatment LCA does not
# establish eligibility.
# Status: conditional_eligibility_not_automatic_biomass_credit
# https://www.irs.gov/irb/2025-12_IRB
# https://www.irs.gov/instructions/i3468
# https://home.treasury.gov/news/press-releases/jy2774
#
# FEDERAL 30C_LEGACY: Alternative-fuel refueling property credit
# Processes: AD_RNG_refueling_conditional; HTG_hydrogen_refueling_conditional
# Recipient: eligible refueling equipment owner
# Cash flow: investment_tax_credit_with_basis_adjustment
# Scope/eligibility: Ancillary dispenser/storage asset only, qualifying census tract and
# other requirements. UnderOBBBA, property must be placed in service
# on/beforeJune30,2026; unavailable for new2027 refueling assets absent later law. Not
# whole production plant incentive.
# Status: closed_new_placed_in_service_window_as_of_review
# https://www.irs.gov/pub/irs-access/p5884_accessible.pdf
# https://www.irs.gov/instructions/i8911
#
# FEDERAL USDA_9005: Advanced Biofuel Payment Program
# Processes: AD_RNG_conditional; HTG_fuel_conditional; pyrolysis_fuel_conditional;
# HTC_solid_fuel_conditional
# Recipient: eligible US advanced-biofuel producer
# Cash flow: taxable_operating_payment
# Scope/eligibility: Final liquid/gas/solid fuel from eligible renewable biomass other
# than corn-kernel starch and arm's-length production/sales. Soil biochar, compost and
# hydrochar sold solely as amendments are not automatically advanced biofuel. Enrollment,
# reported quantity and available appropriations; no guaranteed fixed$/unit.
# Status: program_exists_funding_and_enrollment_required
# https://www.rd.usda.gov/programs-services/energy-programs/advanced-biofuel-payment-program
#
# FEDERAL REAP: Rural Energy for America Program renewable energy/efficiency grants and
# loan guarantees
# Processes: AD_RNG; AD_CHP; HTG_conditional; pyrolysis_energy_conditional;
# HTC_energy_conditional
# Recipient: qualifying agricultural producer/rural small business
# Cash flow: capital_grant_and_or_financing_separate
# Scope/eligibility: Eligible renewable-energy/efficiency equipment and
# geography/borrower status; audit/feasibility, cost share and active solicitation rules.
# Competitive grant and lender-guaranteed financing are different instruments; no
# automatic award or fixed universal grant fraction.
# Status: program_exists_current_award_availability_not_assumed
# https://www.rd.usda.gov/programs-services/energy-programs/rural-energy-america-program-renewable-energy-systems-energy-efficiency-improvement-guaranteed-loans
# https://www.rd.usda.gov/media/file/download/reap-renewable-energy-systems-and-energy-efficiency-improvement-grants-fact-sheet.pdf
#
# FEDERAL USDA_9003: Biorefinery, Renewable Chemical, and Biobased Product Manufacturing
# Assistance
# Processes: AD_RNG_conditional; HTG_conditional; HTC_conditional; pyrolysis_conditional
# Recipient: qualifying project borrower through approved lender
# Cash flow: financing_loan_guarantee
# Scope/eligibility: Eligible commercial-scale new/emerging
# biorefinery/renewable-chemical/biobased-product project; lender approval and two-phase
# application. Guarantee ceiling is not grant revenue or project finance fraction.
# CurrentOctober2026 cycle phase1 deadline shown asOct1,2026 has passed.
# Status: competitive_lender_program_no_automatic_loan_or_guarantee
# https://www.rd.usda.gov/programs-services/energy-programs/biorefinery-renewable-chemical-and-biobased-product-manufacturing-program
#
# FEDERAL CWSRF_WIFIA: Water infrastructure financing and approved principal forgiveness
# Processes: wastewater_AD; wastewater_RNG; co_digestion; sludge_HTC_conditional;
# sludge_pyrolysis_conditional
# Recipient: eligible water-quality project borrower
# Cash flow: financing_with_separate_awarded_forgiveness
# Scope/eligibility: Water-quality/public wastewater asset scope and state intended-use
# plan or WIFIA selection. Co-digestion and wastewater energy conservation can qualify;
# do not fund entire unrelated private fuel refinery by assumption. Treat principal
# forgiveness as awarded grant-like funding with tax/basis review, not ordinary debt or
# recurring sales.
# Status: asset_and_borrower_specific
# https://www.epa.gov/cwsrf/clean-water-state-revolving-fund-cwsrf-energy-conservation
# https://www.epa.gov/cwsrf/cwsrf-eligibilities-factsheets
# https://www.epa.gov/wifia
#
# FEDERAL SWIFR: Solid Waste Infrastructure for Recycling
# Processes: composting; AD; organics_recycling
# Recipient: eligible political subdivision/tribe or state allocation; private operator
# only through valid contract
# Cash flow: capital_or_project_grant
# Scope/eligibility: Eligible post-consumer materials infrastructure, including
# composting/AD; applicant and solicitation limitations. EPA political-subdivision page
# currently says applications not being accepted. Contractor product sales may be program
# income; no default private-refinery grant.
# Status: current_political_subdivision_applications_closed
# https://www.epa.gov/circulareconomy/solid-waste-infrastructure-recycling-grants-political-subdivisions
# https://www.epa.gov/circulareconomy/forms/questions-and-answers-swifr-grants-tribes-and-intertribal-consortia
#
# FEDERAL USDA_CFWR: Composting and Food Waste Reduction cooperative agreements
# Processes: composting
# Recipient: eligible local governments/schools/tribal/community applicants under
# solicitation; not automatic producer entitlement
# Cash flow: awarded_project_grant
# Scope/eligibility: Community composting/food-waste-diversion project scope; contract,
# expenses and program-income rules. Current open funding not established; cited existing
# awards extend into2026.
# Status: program_and_award_specific_not_assumed_open
# https://usda.azureedge.us/farming-and-ranching/agricultural-education-and-outreach/urban-agriculture-and-innovative-production/composting-and-food-waste-reduction-cfwr-cooperative-agreements
# https://www.nrcs.usda.gov/news/usda-invests-approximately-115-million-in-composting-and-food-waste-reduction-projects-in-23
#
# FEDERAL NRCS_336: EQIP/CSP soil-carbon amendment conservation support
# Processes: pyrolysis_biochar_use_conditional; compost_use;
# hydrochar_other_amendment_only_if_approved
# Recipient: eligible farmer/landowner conservation participant
# Cash flow: customer_side_cost_share_or_contract_payment
# Scope/eligibility: Code336 soil-carbon amendment (former interim808) supports
# qualifying amendment applications under state conservation standards/payment schedules.
# Recipient is user, not automatically compost/biochar plant. Producer may receive
# product-sales demand only; don't book farmer award and full product-sale premium twice.
# Inventory: Soil tests, application area/rate, amendment lab quality,
# nutrients/contaminants, organic C and approved practice plan. Hydrochar does not
# automatically meet biochar standard; obtain stateNRCS material approval.
# Impact method/accounting: Conservation-practice criteria/payment schedule, not a
# transferable$/tCO2 removal credit or genericGWP multiplier.
# Status: conservation_contract_and_state_schedule_specific
# https://www.nrcs.usda.gov/resources/guides-and-instructions/soil-carbon-amendment-ac-336-conservation-practice-standard
# https://www.nrcs.usda.gov/sites/default/files/2026-04/soil-carbon-amendment-ac-336-faq.pdf
#
# FEDERAL VOLUNTARY_BIOCHAR: Verified biochar carbon removal credits
# Processes: pyrolysis_biochar; HTC_not_eligible_VM0044_v1_2;
# other_method_specific_qualification_required
# Recipient: contracted owner of issued removal units
# Cash flow: taxable_verified_credit_sales
# Scope/eligibility: Registered additional project, eligible biomass/material, durable
# non-combustion end use, independent verification and issuance. Hydrochar mass or carbon
# content alone is insufficient. Char burned as fuel cannot also be credited as durable
# stored carbon. VerraVM0044v1.2 explicitly excludes torrefaction and hydrothermal
# carbonization (technological scope item1, PDFpage9). Puro eligibility is a separate
# material/process/durability review, not a basis to override the Verra exclusion.
# Inventory: Dry char mass, organicC, H/Corg and durability measurements, feedstock
# sustainable source/counterfactual, drying/process fuels/electricity, fugitive CH4,
# transport/application, leakage, losses, project emissions and final storage
# traceability. Buffer/fees/contract share apply.
# Impact method/accounting: Applicable Puro Biochar Edition2025 or registered VerraVM0044
# version; verified net tCO2 removal after method-specific durability and lifecycle
# deductions, not charC*44/12 or negative plantGWP alone. Puro2025 requires H/Corg<0.70;
# any reactor type still must meet all material/end-use requirements.
# Stacking: Exclusive ownership, no duplicate registry issuance or duplicated SOC credit;
# Verra warns against combining same soil SOC pool with VM0042.
# Status: voluntary_registry_and_buyer_specific_no_statutory_rate
# https://puro.earth/cdr-infrastructure/methodologies/
# https://7518557.fs1.hubspotusercontent-na1.net/hubfs/7518557/Puro%20Biochar%20Methodology%20-%20Edition%202025%20%28version%202%29%20-%20For%20Publication.pdf
# https://verra.org/methodologies/vm0044-biochar-utilization-in-soil-and-non-soil-applications-v1-2/
# https://verra.org/methodologies-main/biochar-methodology-faqs/
# https://verra.org/wp-content/uploads/2025/06/VM44_v1.2_clean-1.pdf
# https://puro.earth/methodologies/biochar/
#
# FEDERAL VOLUNTARY_COMPOST: Climate Action Reserve Organic Waste Composting
# methane-avoidance credits
# Processes: composting
# Recipient: unambiguous owner of verified/issued CRTs
# Cash flow: taxable_verified_credit_sales
# Scope/eligibility: Eligible food/food-soiled-paper diversion to qualifying aerobic
# composting that would otherwise be landfilled, legal/additionality/start-date and
# protocol rules. Not all compost, sludge or yard waste qualifies. Currentv1.1 is under
# revision; use registered-version rules.
# Inventory: Waste type/quantity/origin/prior destination, landfill methane
# counterfactual/capture, compost CH4/N2O and operating emissions, regulatory diversion
# obligations, monitored activity and third-party verification.
# Impact method/accounting: Protocol methane-avoidance accounting in net tCO2e; not
# durable biochar removal, general fertilizer displacement or generic compostGWP
# timescreditprice.
# Status: voluntary_protocol_specific
# https://climateactionreserve.org/how/protocols/waste/organic-waste-composting/
# https://climateactionreserve.org/how/protocols/waste/organic-waste-composting/organic-waste-composting-faqs/
#
# FEDERAL VOLUNTARY_AD: Livestock / Organic Waste Digestion methane-abatement credits
# Processes: AD; AD_RNG
# Recipient: registered project/contracted environmental-attribute owner
# Cash flow: taxable_verified_credit_sales
# Scope/eligibility: Eligible additional methane capture/destruction or organic-waste
# diversion under CAR livestock/OWD protocol. Fuel RINs do not themselves establish
# carbon-offset additionality or ownership; check prohibited overlap.
# Inventory: Baseline manure/waste management, feedstock tonnes/VS, gas flow/CH4 content,
# destruction efficiency, leaks/digestate emissions and applicable monitoring.
# Co-digested non-manure waste requires appropriate OWD scope.
# Impact method/accounting: Protocol-specific avoided CH4 and projectGWP accounting,
# independent issuance; displacing grid electricity is not credited by CAR livestock
# protocol.
# Status: voluntary_protocol_specific
# https://climateactionreserve.org/how/protocols/waste/us-livestock/livestock-project-protocol-faqs/
# https://climateactionreserve.org/wp-content/uploads/2023/10/Organic_Waste_Digestion_Project_Protocol_Version2.1.pdf
#
# FEDERAL 48C: Allocated qualifying advanced energy project credit
# Processes:
# HTG_hydrogen_equipment_manufacturing_or_industrial_decarbonization_conditional;
# pyrolysis_or_HTC_industrial_retrofit_conditional
# Recipient: taxpayer with certified allocation and eligible investment
# Cash flow: allocated_investment_tax_credit_with_basis_adjustment
# Scope/eligibility: Competitive allocated manufacturing/recycling/industrial
# decarbonization property; eligible industrial retrofit may need >=20%GHG reduction. Not
# a standing generic biochar/compost production credit. Allocation/placed-in-service and
# project certification required.
# Status: allocation_required_current_new_allocation_availability_not_established
# https://www.irs.gov/credits-deductions/businesses/advanced-energy-project-credit
# https://www.irs.gov/credits-deductions/frequently-asked-questions-about-the-qualifying-advanced-energy-project-48c-credit
#
# FEDERAL NRCS_366: EQIP on-farm Anaerobic Digester conservation practice366
# Processes: onfarm_AD; onfarm_AD_RNG_conditional
# Recipient: eligible agricultural conservation participant
# Cash flow: awarded_conservation_capital_cost_share
# Scope/eligibility: Practice366 provides a national standard for biological treatment of
# agricultural wastes; actual design must follow state Field Office Technical Guide.
# State EQIP practice eligibility, funded scenarios, application ranking, contract and
# payment limits control. It is not a universal plant-level subsidy or a guaranteed
# payment to an independent RNG developer.
# Inventory: Farm waste management/conservation plan, manure/waste loading, digester and
# biogas collection/use or destruction design, safety and monitoring, eligible equipment
# and contracted practice components. Off-farm fuel upgrading beyond conservation scope
# is not automatically included.
# Impact method/accounting: Conservation-practice requirements rather than regulatory
# fuel CI or transferable carbon units. NorthDakota FY2026 eligible-practice list
# explicitly includes366; IowaFY2026 scenarios require state engineer involvement. Rates
# differ by state/scenario and are not generalized.
# Status: conservation_contract_and_state_schedule_specific
# https://www.nrcs.usda.gov/resources/guides-and-instructions/anaerobic-digester-no-366-conservation-practice-standard
# https://www.nrcs.usda.gov/sites/default/files/2026-02/ND%20Fiscal%20Year%202026%20EQIP%20Amended%20Practice%20List.pdf
# https://www.nrcs.usda.gov/sites/default/files/2026-04/FY26%20FA%20Program%20Scenario%20Booklet_April%2028%202026.pdf
#
# FEDERAL 45_LEGACY_ELECTRICITY: Legacy renewable electricity production tax credit
# Processes: AD_power_conditional; biomass_power_conditional;
# qualified_solid_waste_power_conditional
# Recipient: owner of qualified electricity facility producing eligible electricity
# Cash flow: federal_production_tax_credit
# Scope/eligibility: Legacy IRC45 qualifying construction generally must begin
# beforeJan1,2025; feedstock, facility and sales requirements vary by statutory category.
# Existing qualifying facilities can retain their prescribed credit period; a new2027
# digester or fuel plant is not automatically eligible. Pure RNG/fuel/char/compost sales
# do not constitute credited electricity.
# Impact method/accounting: Legacy category-specific eligibility rather than assigning
# generic lifecycle CI to all biomass. New technology-neutral45Y/48E uses a different
# zero-or-negative emissions qualification.
# Status: legacy_construction_window
# https://www.irs.gov/irb/2024-32_IRB
# https://www.govinfo.gov/content/pkg/USCODE-2024-title26/pdf/USCODE-2024-title26-subtitleA-chap1-subchapA-partIV-subpartD.pdf
#
# FEDERAL DEPRECIATION_MACRS_BONUS: MACRS, applicable special depreciation and expensing
# elections
# Processes: AD; AD_RNG; HTC; HTG; pyrolysis; composting
# Recipient: taxpayer owning eligible depreciable property
# Cash flow: depreciation_D_and_tax_shield_not_separate_cash
# Scope/eligibility: Asset class, acquisition and placed-in-service dates, tax basis,
# business use, election/recapture and tax-law conditions control. OBBBA restored100%
# additional first-year depreciation for eligible property acquired afterJan19,2025;
# specialized qualified-production-property rules differ. Do not give every
# land/building/working-capital dollar a universal equipment deduction.
# Impact method/accounting: Change BioSTEAM depreciation arrayD under the
# supported/custom tax depreciation schedule; tax saving depends on taxable income and
# loss carryforwards. Depreciation is a noncash expense added back in CF, not tax-free
# incentive revenue. Apply tax-credit/grant basis adjustments before deduction; state
# conformity may differ.
# Status: asset_and_tax_year_specific
# https://www.irs.gov/publications/p946
# https://www.irs.gov/newsroom/treasury-irs-issue-guidance-on-the-additional-first-year-depreciation-deduction-amended-as-part-of-the-one-big-beautiful-bill
#
# FEDERAL EXPIRED_FUEL_CREDITS: Expired alternative-fuel and main
# biodiesel/renewable-diesel credits; product-specific exception
# Processes: AD_RNG_legacy_only; pyrolysis_fuel_not_automatically_eligible
# Recipient: statutorily eligible historical fuel producer/blender/seller/user
# Cash flow: legacy_excise_tax_credit_or_refund_only_when_valid
# Scope/eligibility: IRC6426/6427 alternative-fuel and alternative-fuel-mixture credits
# and biodiesel/renewable-diesel mixture credits expired for post2024
# sales/uses/removals. Do not carry a historic RNG50-cent/GGE allowance into future
# years. Do not describe every40A credit as expired: small agri-biodiesel
# producer40A(b)(4) has a distinct extension throughDec31,2026 and stringent
# product/producer requirements; this is not a general RNG, hydrochar or pyrolysis-oil
# incentive.
# Status: legacy_expiration_with_limited_distinct_agri_biodiesel_exception
# https://www.irs.gov/instructions/i4136
# https://www.irs.gov/businesses/small-businesses-self-employed/excise-fuel-incentive-credits-for-businesses
#
# STATE AK | Alaska
#
# AK-1: AEA Renewable Energy Fund
# Processes: ad_rng; htc; htg_methane; htg_hydrogen; fast_pyrolysis
# Cash flow: capital_grant_or_cost_reimbursement; receipt year and tax/basis adjustments
# are project-specific
# Scope/eligibility: Qualified renewable heat/power feasibility, design and construction
# benefiting Alaska; biomass energy eligibility is project-specific, not all stand-alone
# fuel/char manufacture.
# Status: Round 19 application deadline 11 September 2026 has passed; future funding not
# assumed.
# https://www.akenergyauthority.org/REF
#
# STATE AL | Alabama
#
# AL-1: Alabama Recycling Fund grants
# Processes: composting
# Cash flow: capital_grant_or_cost_reimbursement; receipt year and tax/basis adjustments
# are project-specific
# Scope/eligibility: Competitive public/local recycling infrastructure support;
# composting project and applicant must be expressly accepted. No automatic
# private-refinery entitlement.
# Status: 2026 awards announced to cities, counties, authorities and other groups; no
# open commercial award inferred.
# https://adem.alabama.gov/waste/recycling-program
# https://adem.alabama.gov/sites/default/files/2026-08/ADEM2026RecyclingGrants.pdf
#
# STATE AR | Arkansas
#
# AR-1: DEQ recycling grant/fund programs (Rule 11)
# Processes: composting
# Cash flow: capital_grant_or_cost_reimbursement; receipt year and tax/basis adjustments
# are project-specific
# Scope/eligibility: Eligible recycling/composting diversion equipment and programs under
# the individual fund's applicant rules; not blanket thermal waste-to-energy support.
# Status: Program or statutory mechanism identified; current award, approval and
# eligibility must be confirmed before cash is modeled.
# https://adeq.state.ar.us/poa/recycling/financial/
# https://adeq.state.ar.us/regs/files/rule-11-clean.pdf
#
# STATE AZ | Arizona
#
# AZ-1: REST renewable electricity/REC mechanism: rulemaking transition
# Processes: ad_rng; htc; htg_methane; htg_hydrogen; fast_pyrolysis
# Cash flow: taxable_S_sales_REC_receipts_only_if_owned_and_sold; no credit for
# unconverted fuel/char output
# Scope/eligibility: Legacy biomass/biogas electricity provisions cannot establish a
# current entitlement without checking codified rules and utility contracts.
# Status: March repeal vote faced Attorney General disapproval; November 4 modified
# decision directed final rulemaking filing. Effective transition/current codification
# not established in this review; no automatic REST cash.
# https://azcc.gov/utilities/industry-types/electric/renewable-energy-standard-and-tariff
# https://azcc.gov/news/home/2026/06/01/acc-to-explore-options-after-disapproval-of-renewable-energy-standard-and-tariff-rulemaking-package
# https://azcc.gov/news/home/2026/11/09/november-4--2026-open-meeting-highlights
#
# STATE CA | California
#
# CA-1: LCFS transportation-fuel pathway credits
# Processes: ad_rng; htg_methane; htg_hydrogen; fast_pyrolysis
# Cash flow: taxable_S_sales_credit_revenue; retained ownership and actual California
# fuel use required
# Scope/eligibility: Registered fuel pathway and applicable transportation destination;
# thermochemical liquids/gases require their own approved pathway, finishing and fuel
# quality. Hydrochar, biochar and compost are not transportation fuel credits.
# CI/inventory/method: Use the CARB-required current CA-GREET model and pathway-specific
# Tier 1/2 calculator, not generic QSDsan GWP. Inventory collection/transport, baseline
# manure handling where permitted, methane leakage, digestion/upgrading, process fuel and
# electricity, compression/liquefaction, pipeline/book-and-claim chain and end use. Track
# quarterly MJ, approved CI, fuel-specific benchmark/EER, verification, ownership and
# nonduplicate attributes. CARB currently lists CA-GREET4.0 and legacy transition
# guidance; retain exact model version.
# Status: Program or statutory mechanism identified; current award, approval and
# eligibility must be confirmed before cash is modeled.
# https://ww2.arb.ca.gov/resources/documents/lcfs-life-cycle-analysis-models-and-documentation
# https://ww2.arb.ca.gov/our-work/programs/low-carbon-fuel-standard/lcfs-guidance-documents-user-guides-and-faqs
# https://ww2.arb.ca.gov/our-work/programs/low-carbon-fuel-standard/lcfs-registration-and-reporting
#
# CA-2: CPUC biomethane procurement, interconnection and pilot mechanisms
# Processes: ad_rng; htg_methane
# Cash flow: contracted_S_sales_premium_or_actual_capital_interconnection_reimbursement;
# not a universal production credit
# Scope/eligibility: Only approved utility procurement/interconnection/pilot contracts.
# Thermochemical syngas/bio-SNG research procurement does not qualify every HTG project.
# Status: Program or statutory mechanism identified; current award, approval and
# eligibility must be confirmed before cash is modeled.
# https://www.cpuc.ca.gov/industries-and-topics/natural-gas/renewable-gas
#
# CA-3: CalRecycle Organics and Co-Digestion grants
# Processes: ad_rng; composting
# Cash flow: capital_grant_or_cost_reimbursement; receipt year and tax/basis adjustments
# are project-specific
# Scope/eligibility: Competitive awarded California organics processing capacity;
# approved applicant, feedstocks, facility scope, match and eligible costs.
# CI/inventory/method: Apply current grant's CARB/CalRecycle GHG quantification method
# and approved project baseline; track diverted eligible tonnes, transport, process
# energy and methane controls. A projected grant-benefit estimate is not an LCFS pathway
# CI.
# Status: Program or statutory mechanism identified; current award, approval and
# eligibility must be confirmed before cash is modeled.
# https://calrecycle.ca.gov/funding/organics/
# https://calrecycle.ca.gov/Funding/
#
# CA-4: CDFA Dairy Digester Research and Development Program
# Processes: ad_rng
# Cash flow: capital_grant_or_cost_reimbursement; receipt year and tax/basis adjustments
# are project-specific
# Scope/eligibility: California dairy manure digester installation; recipient, grant
# cycle and methane-reduction commitments are specific.
# CI/inventory/method: Use CDFA's current DDRDP GHG benefits calculator and reporting;
# document herd/manure management baseline, captured/destroyed methane and project
# operations; do not reuse generic avoided-landfill credits.
# Status: Program or statutory mechanism identified; current award, approval and
# eligibility must be confirmed before cash is modeled.
# https://www.cdfa.ca.gov/oefi/ddrdp/index.html
#
# CA-5: Healthy Soils and SB1383 recovered-organic-product procurement
# Processes: composting
# Cash flow: customer_or_jurisdiction_support; producer receives only contracted_S_sales,
# not the buyer grant again
# Scope/eligibility: Healthy Soils incentives go to eligible growers/ranchers
# implementing practices. SB1383 procurement covers defined compliant compost and other
# specified products, not unqualified hydrochar/biochar/digestate.
# CI/inventory/method: Practice-specific CDFA method; record material quality,
# application mass/rate, area, baseline soil/management and required persistence. Do not
# turn a procurement target into a carbon credit.
# Status: Program or statutory mechanism identified; current award, approval and
# eligibility must be confirmed before cash is modeled.
# https://www.cdfa.ca.gov/oefi/healthysoils/incentivesprogram.html
# https://calrecycle.ca.gov/organics/slcp/faq/recycledproducts/
#
# CA-6: CEC RPS-certified electricity / REC sales
# Processes: ad_rng; htc; htg_methane; htg_hydrogen; fast_pyrolysis
# Cash flow: taxable_S_sales_of_owned_and_sold_certificates
# Scope/eligibility: CEC certification of qualified electricity, approved biomass/biogas
# feedstock, delivery and tracking; not generic fuel/char production.
# Interconnected/utility contracts govern ownership and payment.
# CI/inventory/method: Use current CEC RPS eligibility and fuel/delivery evidence; RPS
# certificate quantities are qualified MWh, not generic avoided CO2e.
# Status: Official eligibility guide identifies biomass and biogas subject to
# restrictions; current certification and contract required.
# https://efiling.energy.ca.gov/GetDocument.aspx?tn=213903
#
# STATE CO | Colorado
#
# CO-1: Colorado Circular Communities (C3) grant tiers
# Processes: ad_rng; fast_pyrolysis; composting
# Cash flow: capital_grant_or_cost_reimbursement; receipt year and tax/basis adjustments
# are project-specific
# Scope/eligibility: Current C3 program explicitly includes composting, AD and biochar;
# public/private applicants, eligible costs and invitation/award conditions depend on
# tier. HTC/HTG are not automatically biochar or organics-recycling eligible.
# Status: Program listed; capacity-building is invitation-only. Do not rely on old
# RREO/FRWD rates as current C3 awards.
# https://www.coloradocircularcommunities.org/funding-opportunities-impact-grants
# https://www.coloradocircularcommunities.org/funding-opportunities-capacity-building-grants
#
# CO-2: Clean Heat recovered methane procurement/credits
# Processes: ad_rng
# Cash flow: contracted_S_sales_of_approved_recovered_methane_attributes
# Scope/eligibility: Utility clean-heat plan approval, approved recovered-methane
# protocol, delivery and claim ownership; no unconditional state credit price.
# CI/inventory/method: Use the approved recovered-methane protocol and utility plan
# boundary, including eligible baseline methane, project leakage and delivered
# gas/attributes. A generic fuel CI or avoided-disposal LCA does not establish the
# credit.
# Status: Program or statutory mechanism identified; current award, approval and
# eligibility must be confirmed before cash is modeled.
# https://content.leg.colorado.gov/sites/default/files/images/olls/crs2024-title-40.pdf
#
# CO-3: Renewable Energy Standard electricity / REC mechanism
# Processes: ad_rng; htc; htg_methane; htg_hydrogen; fast_pyrolysis
# Cash flow: taxable_S_sales_of_owned_and_sold_RECs
# Scope/eligibility: Qualified renewable electricity. Biomass and waste-pyrolysis syngas
# require the statutory GHG-neutral determination and utility/PUC qualification; do not
# infer fuel-only eligibility.
# CI/inventory/method: C.R.S.40-2-124 defines GHG neutrality using
# conversion-to-electricity emissions against a five-year fuel-source counterfactual.
# Apply the commission's approved interpretation and inventory, not a generic LCA
# negative total or a transport-fuel CI.
# Status: Statutory mechanism identified; approved current certification and
# counterfactual required.
# https://content.leg.colorado.gov/sites/default/files/images/olls/crs2024-title-40.pdf
#
# STATE CT | Connecticut
#
# CT-1: Class I RPS/REC and approved NRES contracts
# Processes: ad_rng; htc; htg_methane; htg_hydrogen; fast_pyrolysis
# Cash flow: taxable_S_sales_REC_receipts_only_if_owned_and_sold; no credit for
# unconverted fuel/char output
# Scope/eligibility: AD/biogas electricity and qualifying sustainable biomass require
# PURA certification and applicable emissions/feedstock/geographic rules; NRES support is
# contract-specific. No REC merely for RNG or char sale.
# CI/inventory/method: Meter certified MWh and document fuel sustainability/source and
# required emissions performance. RPS eligibility is not a gCO2e/MJ carbon-credit
# calculation.
# Status: Program or statutory mechanism identified; current award, approval and
# eligibility must be confirmed before cash is modeled.
# https://portal.ct.gov/pura/rps/renewable-portfolio-standards-overview
# https://portal.ct.gov/pura/electric/office-of-technical-and-regulatory-analysis/clean-energy-programs/non-residential-renewable-energy-solutions-program
#
# STATE DE | Delaware
#
# DE-1: Renewable Portfolio Standards electricity RECs
# Processes: ad_rng; htc; htg_methane; htg_hydrogen; fast_pyrolysis
# Cash flow: taxable_S_sales_REC_receipts_only_if_owned_and_sold; no credit for
# unconverted fuel/char output
# Scope/eligibility: PSC-certified resources; statute expressly includes electricity from
# AD gas and sustainably cultivated/harvested biomass with waste-to-energy exclusions.
# Generator, not generic fuel producer, earns certificates.
# Status: Program or statutory mechanism identified; current award, approval and
# eligibility must be confirmed before cash is modeled.
# https://delcode.delaware.gov/title26/c001/sc03a/index.html
# https://dnrec.delaware.gov/climate-coastal-energy/energy-office/renewables/portfolio-standards/
#
# DE-2: Universal Recycling Grant and Low-Interest Loan Program (suspended)
# Processes: composting
# Cash flow: no_cash_until_new_funding_and_award
# Scope/eligibility: Historical program must not be assumed funded.
# Status: Official report says remaining funds spent, no FY2025 appropriation, program
# suspended until a new funding source. Current reopening unverified.
# https://documents.dnrec.delaware.gov/dwhs/Recycling/RPAC/Twenty-Third-Annual-Report.pdf
#
# STATE FL | Florida
#
# FL-1: Small County Consolidated Solid Waste Grants
# Processes: composting
# Cash flow: capital_grant_or_cost_reimbursement; receipt year and tax/basis adjustments
# are project-specific
# Scope/eligibility: County recipient with population under 110,000; eligible
# solid-waste/recycling/education project must receive approval. Not automatic cash to a
# commercial conversion plant; historical innovative compost pilots are not current
# awards.
# Status: Statutory/program mechanism identified; specific compost scope and current
# award must be confirmed.
# https://floridadep.gov/waste/waste-reduction/content/recycling-grants-and-loans
# https://www.flsenate.gov/Laws/Statutes/2026/403.7095
#
# STATE GA | Georgia
#
# GA-1: Recycling and Waste Diversion Grant
# Processes: composting
# Cash flow: capital_grant_or_cost_reimbursement; receipt year and tax/basis adjustments
# are project-specific
# Scope/eligibility: Competitive eligible diversion/recovered-material project and
# applicant; specific compost/organics scope must be approved, and no thermal-fuel
# entitlement is inferred from the general grant.
# Status: FY2027 application window ended 30 September 2026; award-specific funds only.
# https://epd.georgia.gov/about-us/land-protection-branch/recovered-materials-and-abatement/recovered-materials/recycling-and
#
# STATE HI | Hawaii
#
# HI-1: RPS and utility renewable-energy procurement
# Processes: ad_rng; htc; htg_methane; htg_hydrogen; fast_pyrolysis
# Cash flow: contracted_S_sales_of_electricity_and_retained_attributes
# Scope/eligibility: HRS269-91 recognizes biogas, qualifying biomass/biofuels and
# renewable-source hydrogen. Utility procurement and ownership agreements determine
# receipts; do not invent separate unbundled REC payments.
# Status: Program or statutory mechanism identified; current award, approval and
# eligibility must be confirmed before cash is modeled.
# https://puc.hawaii.gov/energy/hawaiis-renewable-energy-and-energy-efficiency-policies/
#
# STATE IA | Iowa
#
# IA-1: DNR Solid Waste Alternatives Program (SWAP)
# Processes: composting
# Cash flow: separate_forgivable_award_from_repayable_debt;
# forgiveness_is_not_loan_principal_income
# Scope/eligibility: Competitive landfill reduction/reuse/recycling/composting projects
# with match and actual agreement terms; includes forgivable, zero-interest and
# interest-bearing loans.
# Status: Program or statutory mechanism identified; current award, approval and
# eligibility must be confirmed before cash is modeled.
# https://www.iowadnr.gov/environmental-protection/land-quality/waste-planning-programs/solid-waste/solid-waste-alternatives-program
# https://www.iowadnr.gov/news-release/2026-05-07/solid-waste-alternatives-program-accepting-applications-funding
#
# STATE ID | Idaho
# Screening note: No commercial process-specific state incentive established in this
# screening. Current State Energy Loan page is limited to single-family homes; do not
# assign it to an industrial AD/HTC/HTG/pyrolysis/compost plant. This is not proof that
# no other state/local award exists.
# https://oemr.idaho.gov/loan-program/
# No eligible industrial state-specific mechanism established in this review.
#
# STATE IL | Illinois
#
# IL-1: Biomethane Emissions Reduction, Capture, and Utilization Program
# Processes: ad_rng
# Cash flow: capital_grant_or_cost_reimbursement; receipt year and tax/basis adjustments
# are project-specific
# Scope/eligibility: Competitive localized biomethane capture/production/use, including
# AD and manure/organic-waste management. Award readiness, feedstock reliability and
# GHG/community benefits govern; not generic HTC/HTG production support.
# CI/inventory/method: Program-specific quantifiable lifecycle GHG reductions; identify
# eligible methane baseline, capture/use, leakage, energy and feedstock logistics. Retain
# grant quantification methodology rather than label generic LCA as a certified credit.
# Status: Official program page says Coming soon; do not book a current award.
# https://epa.illinois.gov/topics/energy/business-and-industry-/biomethane-emissions-reduction--capture--and-utilization-program.html
#
# IL-2: Illinois Power Agency renewable electricity / REC eligibility
# Processes: ad_rng; htc; htg_methane; htg_hydrogen; fast_pyrolysis
# Cash flow: taxable_S_sales_if_actual_REC_procurement_or_ownership_contract
# Scope/eligibility: Current 2026 plan lists AD and untreated/unadulterated organic waste
# biomass, with fuel exclusions. Definition alone does not guarantee a funded procurement
# category or receipt to an upstream fuel producer.
# CI/inventory/method: Qualified MWh, resource/feedstock definitions, facility/registry
# certification and ownership; no automatic generic GWP-to-credit conversion.
# Status: 2026 official plan reviewed; no universal REC price, award or procurement
# entitlement.
# https://ipa.illinois.gov/content/dam/soi/en/web/ipa/documents/20260602-2026-modified-ipa-long-term-plan.pdf
# https://www.ilga.gov/Documents/legislation/ilcs/documents/002038550k1-10.htm
#
# STATE IN | Indiana
#
# IN-1: Recycling Market Development Program
# Processes: composting
# Cash flow: capital_grant_or_cost_reimbursement; receipt year and tax/basis adjustments
# are project-specific
# Scope/eligibility: Indiana businesses and specified public/nonprofit applicants;
# organics are priority materials, but waste-to-energy projects are explicitly excluded.
# Thermochemical fuel manufacture must not be relabelled recycling to claim support.
# Status: 2027 funding round closed; eligible award review and funding remain
# conditional.
# https://www.in.gov/idem/recycle/recycling-market-development-program/index
#
# STATE KS | Kansas
#
# KS-1: KDHE Solid Waste Reduction Grants
# Processes: composting
# Cash flow: capital_grant_or_cost_reimbursement; receipt year and tax/basis adjustments
# are project-specific
# Scope/eligibility: Eligible counties/municipalities/regions/private entities;
# composting equipment, food/yard-waste and tree/brush composting listed; current permits
# and reporting required.
# Status: FY2027 solid-waste application period ended 15 May 2026; award-specific support
# only.
# https://www.kdhe.ks.gov/700/Waste-Reduction-Public-Education-Grants
# https://www.kdhe.ks.gov/DocumentCenter/View/36023/Solid-Waste-Reduction-Grant-Guide-Revision-10-23
#
# STATE KY | Kentucky
#
# KY-1: Kentucky Pride Fund Composting Grants
# Processes: composting
# Cash flow: capital_grant_or_cost_reimbursement; receipt year and tax/basis adjustments
# are project-specific
# Scope/eligibility: Competitive local-government grants for equipment/organic-waste
# diversion; a private operator benefits only through an eligible award/partnership
# contract, not automatically.
# Status: Program or statutory mechanism identified; current award, approval and
# eligibility must be confirmed before cash is modeled.
# https://eec.ky.gov/Environmental-Protection/Waste/recycling-and-local-assistance/recycling/Pages/default.aspx
# https://eec.ky.gov/Environmental-Protection/Waste/recycling-and-local-assistance/Documents/May%202026%20Press%20Release%20for%20DWM%20Grants.pdf
#
# STATE LA | Louisiana
#
# LA-1: Industrial Tax Exemption Program (ITEP)
# Processes: ad_rng; htc; htg_methane; htg_hydrogen; fast_pyrolysis; composting
# Cash flow: reduce_actual_property_tax_component_of_C/FOC;
# do_not_book_as_fuel_sales_or_reduce_FCI_by_award_face_value
# Scope/eligibility: Manufacturing eligibility (normally NAICS31-33), new qualifying
# investment and project approvals; waste handling alone is not automatically
# manufacturing. Actual exemption terms and assessable property determine benefit.
# Status: Program or statutory mechanism identified; current award, approval and
# eligibility must be confirmed before cash is modeled.
# https://www.opportunitylouisiana.gov/incentive/industrial-tax-exemption
#
# STATE MA | Massachusetts
#
# MA-1: Alternative Portfolio Standard useful-thermal AECs
# Processes: ad_rng; htc; htg_methane; htg_hydrogen; fast_pyrolysis
# Cash flow: taxable_S_sales_of_owned_AECs
# Scope/eligibility: Massachusetts useful-thermal load, DOER qualification, sustainable
# fuel/emission/efficiency rules; biomass, biogas and biofuel fuel types require
# individual certification. Current emergency-rulemaking transition must be checked
# before assuming continued eligibility.
# CI/inventory/method: DOER's fuel/source-specific lifecycle GHG reductions, conversion
# efficiency, emissions and sustainable forestry requirements; inventory upstream
# feedstock, transport, processing and useful heat per current guideline. Generic
# net-negative process GWP is insufficient.
# Status: Program or statutory mechanism identified; current award, approval and
# eligibility must be confirmed before cash is modeled.
# https://www.mass.gov/alternative-energy-portfolio-standard
# https://www.mass.gov/doc/guideline-on-biomass-biogas-and-biofuels-for-renewable-thermal-generation-units-111517/download
# https://www.mass.gov/info-details/alternative-energy-portfolio-standard-emergency-rulemaking
#
# MA-2: Recycling & Reuse Business Development / AD project assistance
# Processes: ad_rng; composting
# Cash flow: capital_grant_or_cost_reimbursement; receipt year and tax/basis adjustments
# are project-specific
# Scope/eligibility: Massachusetts businesses/nonprofits expanding approved
# recycling/composting infrastructure; separate AD assistance programs have their own
# applicant and capital-scope requirements.
# Status: Program or statutory mechanism identified; current award, approval and
# eligibility must be confirmed before cash is modeled.
# https://www.mass.gov/how-to/recycling-reuse-business-development-grant
# https://www.mass.gov/info-details/financial-technical-assistance-for-anaerobic-digestion-projects
#
# STATE MD | Maryland
#
# MD-1: Animal Waste Technology Fund
# Processes: ad_rng; htc; htg_methane; htg_hydrogen; fast_pyrolysis; composting
# Cash flow: capital_grant_or_cost_reimbursement; receipt year and tax/basis adjustments
# are project-specific
# Scope/eligibility: Proven innovative Maryland livestock-waste
# nutrient-reduction/product/energy technologies; research-stage projects excluded and
# specific conversion pathway must be accepted.
# Status: FY2026 grant window closed; current FY2027 award terms must be confirmed.
# https://mda.maryland.gov/conservation/grants-soil-water-conservation/animal-waste-technology-fund
#
# MD-2: RPS/thermal biomass RECs
# Processes: ad_rng; htc; htg_methane; htg_hydrogen; fast_pyrolysis
# Cash flow: taxable_S_sales_REC_receipts_only_if_owned_and_sold; no credit for
# unconverted fuel/char output
# Scope/eligibility: Thermal biomass using AD can qualify; thermochemical systems require
# MDE demonstrations regarding local/regional air quality and NOx improvement relative to
# direct burn. Generator certification and actual eligible output required.
# CI/inventory/method: Document energy metering, approved feedstock/resource, air
# emissions and comparative NOx demonstration; this is not an automatic generic
# lifecycle-carbon credit. Waste-to-energy/refuse-derived-fuel eligibility removals
# require care.
# Status: Program or statutory mechanism identified; current award, approval and
# eligibility must be confirmed before cash is modeled.
# https://www.psc.state.md.us/wp-content/uploads/2025/11/01032025-Educational-and-Training-Legal-Reference-Manual-2024-SB-1-1.pdf
# https://www.psc.state.md.us/wp-content/uploads/2025-RPS-Report.pdf
#
# STATE ME | Maine
#
# ME-1: Thermal RPS/T-RECs and Thermal Energy Investment Program
# Processes: ad_rng; htc; htg_methane; htg_hydrogen; fast_pyrolysis
# Cash flow: taxable_S_sales_of_owned_T_RECs;
# equipment_incentive_is_separate_capital_support
# Scope/eligibility: Qualifying useful thermal energy/wood-derived biofuel boiler
# projects with PUC certification and current TEIP conditions. Buyer/system-owner
# benefits do not automatically accrue to a char/oil/fuel producer; non-wood HTC char is
# not assumed eligible.
# CI/inventory/method: Meter approved useful thermal output or permitted biomass-fuel
# purchase records, eligible fuel/source and emissions requirements. Do not convert
# T-RECs into lifecycle CO2 removal credits.
# Status: Program or statutory mechanism identified; current award, approval and
# eligibility must be confirmed before cash is modeled.
# https://www.efficiencymaine.com/thermal-energy-investment-program/
# https://legisweb0.legislature.maine.gov/statutes/35-A/title35-Asec3210.html
#
# STATE MI | Michigan
#
# MI-1: EGLE Organics Infrastructure Grants
# Processes: ad_rng; composting
# Cash flow: capital_grant_or_cost_reimbursement; receipt year and tax/basis adjustments
# are project-specific
# Scope/eligibility: Approved infrastructure increasing food-waste/food-scrap composting
# or AD; no automatic thermal-conversion eligibility.
# Status: Program or statutory mechanism identified; current award, approval and
# eligibility must be confirmed before cash is modeled.
# https://www.michigan.gov/egle/-/media/Project/Websites/egle/Documents/Programs/MMD/Recycling/FY2026OrganicsInfrastructureRFP.pdf
# https://www.michigan.gov/egle/about/organization/materials-management/recycling/funding-opportunities
#
# MI-2: RPS / Michigan Renewable Energy Credit Registry
# Processes: ad_rng; htc; htg_methane; htg_hydrogen; fast_pyrolysis
# Cash flow: taxable_S_sales_REC_receipts_only_if_owned_and_sold; no credit for
# unconverted fuel/char output
# Scope/eligibility: Qualifying renewable electricity and registry/utility approval;
# biomass eligibility is energy-system specific and does not create a credit for
# standalone RNG/char manufacture.
# Status: Program or statutory mechanism identified; current award, approval and
# eligibility must be confirmed before cash is modeled.
# https://www.michigan.gov/mpsc/consumer/electricity/renewable-energy
#
# STATE MN | Minnesota
#
# MN-1: AGRI Advanced Biofuel and Biomass Thermal Bioincentives
# Processes: ad_rng; htg_methane; fast_pyrolysis
# Cash flow: production_support_as_taxable_S_or_awarded_receipts;
# use_actual_program_units_and_caps
# Scope/eligibility: Advanced biofuels must meet national RFS definition including >=50%
# lifecycle GHG improvement; biomass thermal has separate commissioning, quarterly
# output, eligible cellulosic fraction, source and cap requirements. Not blanket support
# for hydrochar, hydrogen, compost or every gas product.
# CI/inventory/method: Advanced-biofuel eligibility follows approved RFS
# lifecycle/pathway requirements. Record eligible feedstock sourcing, full fuel
# lifecycle, fossil comparator and delivered/produced energy. Thermal payments depend on
# eligible heat/energy rather than generic tCO2e.
# Status: Program or statutory mechanism identified; current award, approval and
# eligibility must be confirmed before cash is modeled.
# https://www.mda.state.mn.us/environment-sustainability/advanced-biofuel-production-incentive-program
# https://www.mda.state.mn.us/environment-sustainability/biomass-thermal-energy-production-incentive-program
#
# MN-2: Natural Gas Innovation Act utility plans
# Processes: ad_rng; htg_methane; htg_hydrogen
# Cash flow: contracted_S_sales_or_negotiated_premium; not automatic producer_credit
# Scope/eligibility: PUC-approved utility innovation plan and awarded offtake/project
# agreement; RNG/biogas and specified other innovative resources are statutory
# categories, not guaranteed payments to all producers.
# CI/inventory/method: Use approved innovation-plan lifecycle accounting and attribute
# ownership; track gas source, process/emissions, delivery and displaced resource. Do not
# double sell the same attributes.
# Status: Program or statutory mechanism identified; current award, approval and
# eligibility must be confirmed before cash is modeled.
# https://mn.gov/puc/activities/economic-analysis/ngia/
# https://www.revisor.mn.gov/statutes/2026/cite/216B.2427
#
# MN-3: Renewable Electricity Standard certificates
# Processes: ad_rng; htc; htg_methane; htg_hydrogen; fast_pyrolysis
# Cash flow: taxable_S_sales_of_owned_and_sold_RECs
# Scope/eligibility: Section216B.1691 eligible renewable electricity includes AD and
# qualifying biomass; wastewater sludge incineration is excluded. Combustion, co-firing
# and some waste-to-energy geographic exclusions apply. Upstream gas/char output alone
# earns no electric REC.
# CI/inventory/method: Meter eligible renewable MWh and fuel attribution. Statutory
# carbon-free means electricity generation without CO2 emissions; do not assume biomass
# combustion is carbon-free from a lifecycle offset.
# Status: 2026 statute reviewed; project certification, registry and ownership required.
# https://www.revisor.mn.gov/statutes/2026/cite/216B.1691
#
# STATE MO | Missouri
#
# MO-1: Solid Waste Management District Grants and Market Development Program
# Processes: composting
# Cash flow: capital_grant_or_cost_reimbursement; receipt year and tax/basis adjustments
# are project-specific
# Scope/eligibility: District grants explicitly support composting/diversion; approved
# market-development projects can support recovered-material capacity.
# Regional/applicant/eligible-cost rules govern; thermal-fuel eligibility not inferred.
# Status: Program or statutory mechanism identified; current award, approval and
# eligibility must be confirmed before cash is modeled.
# https://dnr.mo.gov/waste-recycling/financial-assistance-opportunities
# https://eiera.mo.gov/programs/mo-market-development-program/
#
# STATE MS | Mississippi
#
# MS-1: MDEQ Solid Waste Assistance / Recycling Cooperative Grants
# Processes: composting
# Cash flow: capital_grant_or_cost_reimbursement; receipt year and tax/basis adjustments
# are project-specific
# Scope/eligibility: Eligible local-government/cooperative recycling and waste-management
# activities; organics project eligibility and award must be confirmed. Not a universal
# private-refinery subsidy.
# Status: Program or statutory mechanism identified; current award, approval and
# eligibility must be confirmed before cash is modeled.
# https://deq.state.ms.us/about-mdeq/grants-loans-and-trust-funds-available-through-mdeq/solid-waste-assistance-grants/
# https://www.mdeq.ms.gov/wp-content/uploads/2024/04/MDEQ-Grants-Fact-Sheet_revised-April-2024-1.pdf
#
# STATE MT | Montana
#
# MT-1: Alternative Energy Revolving Loan Program
# Processes: ad_rng; htc; htg_methane; htg_hydrogen; fast_pyrolysis
# Cash flow: financing_only: Loan/LP/LI_and_debt_terms; not_S_or_incentive_receipts
# Scope/eligibility: Qualified non-fossil energy systems and low-emission biomass;
# stand-alone conversion product projects require DEQ approval and loan underwriting.
# Demand/ranking limits apply; no guarantee of funding.
# Status: Program or statutory mechanism identified; current award, approval and
# eligibility must be confirmed before cash is modeled.
# https://deq.mt.gov/energy/programs/aerlp
#
# STATE NC | North Carolina
#
# NC-1: Food Waste Reduction and Recycling Business Development Grants
# Processes: AD food-waste recycling; composting
# Cash flow: capital_grant
# Scope/eligibility: Specific annual RFPs support food/organics processing, collection
# and facility equipment; businesses, nonprofits and governments have program-specific
# eligibility.
# CI/inventory/method: No program CI credit inferred; retain eligibility evidence and
# metered/awarded quantities.
# Status: 2027 rounds shown closed; Food Waste Reduction deadline Nov5 2026 passed
# https://www.deq.nc.gov/about/divisions/environmental-assistance-and-customer-service/recycling-and-materials-management/programs-offered/grant-opportunities
# https://www.deq.nc.gov/news/events/food-waste-reduction-grant
#
# NC-2: Renewable energy certificates / swine and poultry waste requirements
# Processes: eligible swine/poultry AD or thermal energy
# Cash flow: taxable_credit_sales
# Scope/eligibility: NCUC certification, N.C.G.S.62-133.8 and actual utility offtake
# govern eligibility; no assumption all mixed food/sludge/manure output qualifies for a
# waste-specific set-aside.
# CI/inventory/method: No program CI credit inferred; retain eligibility evidence and
# metered/awarded quantities.
# Status: statutory program; current tranche/requirements and offtake must be checked
# https://www.ncuc.gov/reports/repsreport2019.pdf
# https://www.ncelectriccooperatives.com/energy/sustainability-renewables
#
# STATE ND | North Dakota
#
# ND-1: Industrial Commission Renewable Energy Program
# Processes: biofuels/AD-RNG; HTG/hydrogen; pyrolysis/biomaterials; HTC if approved
# renewable/biomaterial project
# Cash flow: capital_assistance_with_conditional_loan_terms
# Scope/eligibility: Project-specific
# research/development/demonstration/commercialization assistance for renewable energy
# and biomaterials. Policies can make a cooperative grant repayable; do not book a
# conditional loan as permanent free cash.
# CI/inventory/method: No program CI credit inferred; retain eligibility evidence and
# metered/awarded quantities.
# Status: program identified; current award/contract and facility approval must be
# confirmed
# https://www.ndic.nd.gov/research-grant-programs/renewable-energy-program
# https://www.ndic.nd.gov/sites/www/files/documents/Renewable-Energy-Program/Applicant-Information/Guidelines--Application-Documents/REP-Policies.pdf
#
# STATE NE | Nebraska
#
# NE-1: ONE RED Biochar Incentive Program
# Processes: pyrolysis/biochar
# Cash flow: capital_grant
# Scope/eligibility: Woody-organic-waste-to-biochar processing-facility support; verify
# current NOFO and Nebraska compliance. Hydrochar/HTC, sewage sludge and creditable
# carbon are not automatically eligible.
# CI/inventory/method: Document feedstock origin, pyrolysis/material balances, carbon
# fate, energy use and grant-specific GHG measures; a capital award does not itself issue
# carbon-removal credits.
# Status: announced implementation program; do not assume an open award or booked
# receipts
# https://dwee.nebraska.gov/aid/one-red-opportunity-nebraska-reducing-emissions-decarbonization/implementation-grant/one-red-biochar-incentive-program
# https://dwee.nebraska.gov/sites/default/files/energy/ONE%20RED%20Fact%20Sheet%202024-11-12.pdf
#
# NE-2: ONE RED Wastewater Treatment Facility Anaerobic Digestion Program
# Processes: AD/RNG
# Cash flow: capital_grant
# Scope/eligibility: POTWs developing/expanding/optimizing co-digestion with agricultural
# feedstocks; private entities may be partners/contractors/co-applicants. Entire project
# in Nebraska. RNG use may include onsite power/heat or pipeline sale.
# CI/inventory/method: Grant-specific organic diversion and RNG beneficial use/GHG
# evidence required; no automatic regulatory fuel CI or tradable carbon credit.
# Status: first-round deadline passed; official page anticipates a late-2026 second
# round; verify actual opening
# https://dwee.nebraska.gov/aid/one-red-opportunity-nebraska-reducing-emissions-decarbonization/implementation-grant/wastewater-treatment-facility-anaerobic-digestion-program
#
# STATE NH | New Hampshire
#
# NH-1: Class I renewable electricity and useful-thermal certificates
# Processes: AD methane electricity/heat; eligible biomass heat/electricity; eligible
# biomass-derived hydrogen energy
# Cash flow: taxable_credit_sales
# Scope/eligibility: RSA362-F:4 defines Class I including methane, eligible biomass
# technologies and hydrogen from biomass/water/methane. Thermal methane and specified
# thermal technologies have placed-in-service requirements. Requires certification and
# actual eligible output.
# CI/inventory/method: No program CI credit inferred; retain eligibility evidence and
# metered/awarded quantities.
# Status: program identified; current award/contract and facility approval must be
# confirmed
# https://gc.nh.gov/rsa/html/xxxiv/362-f/362-f-4.htm
#
# NH-2: Renewable Energy Fund
# Processes: eligible renewable electric/thermal projects
# Cash flow: capital_grant_or_rebate
# Scope/eligibility: Eligible NH thermal/electric projects through specific
# solicitations; funds vary with alternative compliance payments, not an entitlement.
# CI/inventory/method: No program CI credit inferred; retain eligibility evidence and
# metered/awarded quantities.
# Status: program identified; current award/contract and facility approval must be
# confirmed
# https://gc.nh.gov/rsa/html/XXXIV/362-F/362-F-10.htm
# https://www.puc.nh.gov/Consumer/REF%20rebates%20FAQ%204a.pdf
#
# STATE NJ | New Jersey
#
# NJ-1: Class I RECs and biomass sustainability certification
# Processes: AD energy; eligible biomass electricity
# Cash flow: taxable_credit_sales
# Scope/eligibility: NJDEP confirms AD facilities can qualify; BPU facility certification
# and applicable biomass sustainability determination required. Certificates attach to
# eligible electric generation, not standalone RNG/char/compost mass.
# CI/inventory/method: No program CI credit inferred; retain eligibility evidence and
# metered/awarded quantities.
# Status: program identified; current award/contract and facility approval must be
# confirmed
# https://dep.nj.gov/cleanenergy/technologies/bioenergy/
# https://www.nj.gov/bpu/pdf/boardorders/2026/20260422/8D%20ORDER%20Joint%20Meeting%20of%20Essex%20and%20Union%20%24500K%20Incentive.pdf
#
# STATE NM | New Mexico
#
# NM-1: Clean Transportation Fuel Program
# Processes: AD/RNG transportation fuel; HTG methane/hydrogen transportation fuel;
# qualified upgraded pyrolysis transportation fuel
# Cash flow: taxable_credit_sales
# Scope/eligibility: Enacted and operating, rule effective Apr1 2026; registered eligible
# transportation fuel supplied into NM jurisdiction. Approved pathway/EER and quarterly
# reporting; raw bio-oil, char, hydrochar and compost not automatically fuel-eligible.
# CI/inventory/method: NM-GREET Tier1/Tier2 and verification for certified AFP; approved
# temporary pathways possible, including other-state pathways only after NMED review.
# Well-to-wheel inventory including feedstock-specific methane baseline/leakage,
# processing energy/H2, transport/distribution/end use; gCO2e/MJ, correct annual
# benchmark and EER; retain quarterly destination and ownership evidence.
# Status: operational; first compliance period Apr1 2026-Dec31 2027; credit trading
# timetable and realized price/ownership remain project-specific
# https://www.env.nm.gov/clean-transportation-fuel-program/
# https://www.env.nm.gov/clean-transportation-fuel-program/how-to-participate/
# https://www.env.nm.gov/clean-transportation-fuel-program/forpotentialparticipants/
#
# NM-2: Healthy Soil Program
# Processes: compost application; qualified biochar application
# Cash flow: customer_grant_or_procurement_only
# Scope/eligibility: Awards to qualifying land managers/entities for soil-health
# practices; producer has sales only under an actual contract, not the farmer award.
# Hydrochar not assumed interchangeable with permitted biochar.
# CI/inventory/method: Follow grant-practice monitoring; no automatic per-tonne carbon
# credit from soil-carbon estimates.
# Status: next FY2028 application cycle announced for Jan2027
# https://nmdeptag.nmsu.edu/healthy-soil-program.html
# https://nmdeptag.nmsu.edu/media/pdf/HSP-Project-Development-Guidance-Document-FY27.pdf
#
# STATE NV | Nevada
#
# NV-1: Renewable Portfolio Standard / Portfolio Energy Credits
# Processes: AD electricity; eligible biomass electricity from thermal routes
# Cash flow: taxable_credit_sales
# Scope/eligibility: PUCN-approved renewable electricity generator; biomass listed on
# official PEC application. RNG sold as gas and char/compost sales do not alone create
# electricity credits.
# CI/inventory/method: No program CI credit inferred; retain eligibility evidence and
# metered/awarded quantities.
# Status: program identified; current award/contract and facility approval must be
# confirmed
# https://www.energy.nv.gov/resources/renewable-portfolio-standard-reporting/
# https://puc.nv.gov/uploadedFiles/pucnvgov/Content/About/Docs/Forms/ApplicationForRewewableEnergyGenerators.pdf
#
# NV-2: Renewable Energy Tax Abatement program
# Processes: qualified wholesale biomass electricity facility
# Cash flow: reduced_eligible_sales_use_tax_capital_cost_and_property_tax_FOC
# Scope/eligibility: GOE-approved statutory qualifying renewable wholesale generation,
# generally at least10MW, with investment, employment/wage and operation requirements.
# Biomass is eligible but a small refinery or RNG/char/compost production unit is not
# automatically a qualifying electricity facility. Abatement prospective only after
# agreement.
# CI/inventory/method: No CI-based credit inferred; document eligible assets, output,
# exemptions and ownership.
# Status: statutory/program eligibility identified; project-specific certification and
# realized benefit must be verified
# https://www.energy.nv.gov/programs/renewable-energy-tax-abatement-reta-program/reta-program-requirements/
# https://www.leg.state.nv.us/NRS/NRS-701A.html
# https://www.leg.state.nv.us/nac/NAC-701A.html
#
# STATE NY | New York
#
# NY-1: Climate Resilient Farming
# Processes: farm manure management associated with AD; soil-health/compost application
# Cash flow: customer_or_award_specific_capital_grant
# Scope/eligibility: Competitive grants applied for by county Soil and Water Conservation
# Districts on behalf of farms; eligible methane-management/soil-health practices depend
# on round. Does not establish a generic private HTC/HTG/pyrolysis grant.
# CI/inventory/method: Document actual baseline/manure/soil practice, GHG reduction and
# farm monitoring required by round; project grant is not an issued carbon offset.
# Status: round-specific; verify practice and current RFP
# https://agriculture.ny.gov/node/5331
# https://agriculture.ny.gov/system/files/documents/2026/03/minutes_swccmeeting_february2026_0.pdf
#
# NY-2: CES Renewable Energy Standard Tier1 RECs
# Processes: approved AD/biogas electricity; eligible biomass electricity and fuel-cell
# configurations
# Cash flow: taxable_credit_sales
# Scope/eligibility: NYSERDA certification under current RES Tier1 guidelines/biomass
# power guide, eligible biomass feedstock, actual eligible electric generation and NYGATS
# certificate creation. Co-fired generation limited to eligible biomass share. A
# gas/char/compost product, or merely locating a refinery in NY, does not itself earn
# RECs.
# CI/inventory/method: Program biomass sustainability/air-quality requirements and
# verified eligible MWh; do not replace with a generic low-CI result or count the same
# sold environmental attributes twice.
# Status: statutory/program eligibility identified; project-specific certification and
# realized benefit must be verified
# https://www.nyserda.ny.gov/All-Programs/Large-Scale-Renewables/RES-Tier-One-Eligibility/Eligibility
# https://www.nyserda.ny.gov/-/media/Project/Nyserda/Files/Programs/Clean-Energy-Standard/Eligibility-Certification-Guidelines.pdf
# https://www.nyserda.ny.gov/-/media/Project/Nyserda/Files/Programs/Clean-Energy-Standard/2018-June-Biomass-Power-Guide.pdf
#
# NY-3: Agricultural anaerobic-digestion property exemption, RPTL483-e
# Processes: qualified agricultural AD/RNG
# Cash flow: reduced_property_tax_in_FOC
# Scope/eligibility: Qualifying permanently affixed AD structures and related
# agricultural-material handling/biogas energy equipment; initial RP-483-e filing and
# qualifying agricultural materials required. Does not automatically exempt a general
# mixed municipal/sludge refinery.
# CI/inventory/method: No CI-based credit inferred; document eligible assets, output,
# exemptions and ownership.
# Status: statutory/program eligibility identified; project-specific certification and
# realized benefit must be verified
# https://www.tax.ny.gov/research/property/assess/manuals/vol4/pt2/sec4_08/sec483_e.htm
#
# NY-4: Production machinery/equipment sales-tax exemption
# Processes: qualifying for-sale RNG/fuel/hydrochar/biochar/compost production assets
# Cash flow: reduce_eligible_purchased_asset_cost_or_eligible_supplies_cost
# Scope/eligibility: Machinery/equipment must meet NY directly-and-predominantly
# production-for-sale requirements. Asset/activity-specific eligibility and exemption
# documentation; no automatic whole-facility exemption and no double count as grant
# revenue.
# CI/inventory/method: No CI-based credit inferred; document eligible assets, output,
# exemptions and ownership.
# Status: statutory/program eligibility identified; project-specific certification and
# realized benefit must be verified
# https://www.tax.ny.gov/bus/st/transactions_not_subject_to_sales_tax.htm
# https://www.tax.state.ny.us/data/stats/ter/fiscal-year26/sales-and-use-tax.htm
#
# NY-5: RPTL483-e agricultural anaerobic-digestion real-property exemption
# Processes: qualifying agricultural-material AD/biogas energy facilities
# Cash flow: reduce_eligible_property_tax_in_FOC
# Scope/eligibility: Qualified permanently affixed agricultural-material AD structures
# and specified handling, gas/energy conversion, storage and sale equipment; assessor
# eligibility and RP483-e application apply. Mixed food/sludge/manure non-agricultural
# feed cannot simply be deemed qualified. This is not a cash grant or income-tax credit.
# CI/inventory/method: No automatic CI credit; document agricultural feedstock
# definition, qualifying property use and assessor approval.
# Status: statutory; actual eligibility/assessment required
# https://www.tax.ny.gov/research/property/assess/manuals/vol4/pt2/sec4_08/sec483_e.htm
#
# STATE OH | Ohio
#
# OH-1: Renewable energy resource facility certification / RECs
# Processes: AD energy; eligible biomass electricity
# Cash flow: taxable_credit_sales
# Scope/eligibility: Biomass includes food/animal waste and biologically derived methane
# in Ohio rules. Certification, in-service/deliverability, approved tracking system and
# utility-grade metering govern actual credit eligibility. Does not issue credits for raw
# char, compost or RNG sale alone.
# CI/inventory/method: No program CI credit inferred; retain eligibility evidence and
# metered/awarded quantities.
# Status: program identified; current award/contract and facility approval must be
# confirmed
# https://puco.ohio.gov/utilities/electricity/resources/ohio-renewable-energy-portfolio-standard/renewable-energy-resource-generating-facility-certification
# https://codes.ohio.gov/ohio-administrative-code/chapter-4901%3A1-40
#
# STATE OK | Oklahoma
#
# OK-1: Credit for Investment in Clean-Burning Motor Vehicle Fuel Property
# Processes: RNG/CNG/LNG fueling assets; hydrogen vehicle/fueling assets if qualified
# Cash flow: tax_credit_on_eligible_downstream_assets
# Scope/eligibility: Form567-A covers qualified vehicles/conversions and property
# delivering/storage of fuel into motor-vehicle tanks; not a blanket credit on AD, HTG,
# pyrolysis or HTC production equipment. Use claimant, asset basis and current statutory
# windows.
# CI/inventory/method: No program CI credit inferred; retain eligibility evidence and
# metered/awarded quantities.
# Status: qualified-asset tax program; confirm current-year forms/statutory dates
# https://oklahoma.gov/content/dam/ok/en/tax/documents/forms/tax-credits/567-A.pdf
# https://afdc.energy.gov/laws/all?state=OK
#
# STATE OR | Oregon
#
# OR-1: Clean Fuels Program
# Processes: AD/RNG transportation fuel; HTG methane/hydrogen transport fuel; qualified
# upgraded pyrolysis fuels
# Cash flow: taxable_credit_sales
# Scope/eligibility: Registered eligible fuel supplied for Oregon transportation;
# approved pathway, actual ownership and destination, energy/EER and annual benchmarks.
# No automatic credit for crude bio-oil, solid char/hydrochar or compost.
# CI/inventory/method: Use current permitted OR-GREET/localized assumptions and pathway
# verification; full fuel lifecycle with feedstock methane counterfactual/leakage,
# conversion/upgrading/H2, energy sourcing, transport/distribution/end use. gCO2e/MJ plus
# EER/benchmark and reported energy; an approved CA CI is not automatically Oregon
# operational CI.
# Status: operating program; 2026 rulemaking proposals are not automatically effective
# https://www.oregon.gov/deq/ghgp/cfp/pages/cfp-overview.aspx
# https://www.oregon.gov/deq/ghgp/cfp/Pages/Clean-Fuel-Pathways.aspx
#
# OR-2: CERTA Measure11 Food Waste Processing Infrastructure Grants
# Processes: composting; food-waste AD
# Cash flow: capital_grant
# Scope/eligibility: Specific grants for infrastructure/markets, including proprietors
# seeking new food-waste compost or AD facilities; actual RFP defines claimant, scope and
# eligible costs.
# CI/inventory/method: No program CI credit inferred; retain eligibility evidence and
# metered/awarded quantities.
# Status: two opportunities launched Sept2026; verify current deadlines/award
# https://www.oregon.gov/deq/mm/food/pages/commercial-case-studies.aspx
#
# OR-3: SB98 renewable natural gas utility programs
# Processes: AD/RNG; other qualified renewable natural gas
# Cash flow: contracted_taxable_sales_or_financing
# Scope/eligibility: Utility procurement/rate-recovery framework, not a guaranteed
# per-unit producer credit. Model negotiated RNG/attributes only once under the approved
# contract.
# CI/inventory/method: No program CI credit inferred; retain eligibility evidence and
# metered/awarded quantities.
# Status: program identified; current award/contract and facility approval must be
# confirmed
# https://olis.oregonlegislature.gov/liz/2019R1/Measures/Overview/SB98
# https://apps.puc.state.or.us/orders/2024ords/24-445.pdf
#
# STATE PA | Pennsylvania
#
# PA-1: Alternative Energy Portfolio Standard Tier I credits
# Processes: AD electricity; eligible biomass electricity
# Cash flow: taxable_credit_sales
# Scope/eligibility: Certified eligible electric generation and tracking; biologically
# derived methane/biomass can be Tier I. Fuel and generator class determination required;
# raw gas, char and compost alone do not generate electric AECs.
# CI/inventory/method: No program CI credit inferred; retain eligibility evidence and
# metered/awarded quantities.
# Status: program identified; current award/contract and facility approval must be
# confirmed
# https://pennaeps.com/alternative-energy-resource-types-tiers/
# https://www.puc.beta.pa.gov/electricity/renewable-energy/
#
# PA-2: Act101 Section902 recycling development grants
# Processes: municipal composting infrastructure
# Cash flow: capital_grant
# Scope/eligibility: Local-government recycling projects; grant-funded
# composting/recycling equipment subject to the solicitation, eligible cost shares and
# exclusions. Private refinery not automatically the claimant.
# CI/inventory/method: No program CI credit inferred; retain eligibility evidence and
# metered/awarded quantities.
# Status: round-specific; current applications/awards must be checked
# https://www.pa.gov/agencies/dep/programs-and-services/grants-loans-rebates
# https://www.pacodeandbulletin.gov/secure/pabulletin/data/vol56/56-9/301.html
#
# STATE RI | Rhode Island
#
# RI-1: Biomass energy programs: REF, Renewable Energy Growth, net metering and PACE
# Processes: eligible biomass/AD electricity
# Cash flow: grant_or_contracted_sales_or_financing_as_applicable
# Scope/eligibility: RI OER identifies biomass as eligible technology under these
# programs. Each program has separate generator, capacity, procurement and installation
# conditions; PACE is financing and net-metering is actual bill offset, not grant
# revenue. Thermal fuel/char/compost output alone is not certified electric generation.
# CI/inventory/method: No program CI credit inferred; retain eligibility evidence and
# metered/awarded quantities.
# Status: program screening; check current solicitation, technology and asset approval
# https://energy.ri.gov/renewable-energy/biomass
# https://commerceri.com/renewable-energy-fund/
#
# STATE SC | South Carolina
#
# SC-1: Local-government recycling grant funding
# Processes: eligible composting/recycling infrastructure
# Cash flow: capital_grant
# Scope/eligibility: SCDES local counties/cities/towns/regions providing solid-waste
# services; organics/compost equipment requires actual eligible RFP and award. Private
# process owner is not automatically grant recipient.
# CI/inventory/method: No program CI credit inferred; retain eligibility evidence and
# metered/awarded quantities.
# Status: program identified; current award/contract and facility approval must be
# confirmed
# https://des.sc.gov/community/recycling-waste-reduction/local-government-recycling/grant-funding-local-governments
#
# SC-2: Legacy biomass resource tax credit
# Processes: legacy qualified biomass energy
# Cash flow: legacy_tax_credit_only
# Scope/eligibility: Section12-6-3631 credit expired for new qualification before tax
# year2020. Retain only a documented qualified prior project/carryforward; no new-project
# cash assumption.
# CI/inventory/method: No program CI credit inferred; retain eligibility evidence and
# metered/awarded quantities.
# Status: expired for new projects
# https://www.scstatehouse.gov/code/t12c006
# https://www.dor.sc.gov/sites/dor/files/forms/SC1120TC_2024.pdf
#
# STATE SD | South Dakota
#
# SD-1: Renewable resource property-tax exemption under SDCL10-4-44
# Processes: eligible biomass/biogas electricity below5MW
# Cash flow: reduced_property_tax_in_FOC
# Scope/eligibility: Qualified renewable electricity property below5MW; assessed-value
# exemption is greater of first $50,000 or70% under statute. Apply actual assessor
# valuation/rate; neither an income credit nor production receipt. Eligibility for a
# particular thermal biomass asset must be confirmed.
# CI/inventory/method: No program CI credit inferred; retain eligibility evidence and
# metered/awarded quantities.
# Status: statutory; assessor-specific eligibility
# https://sdlegislature.gov/api/Statutes/10-4-44.html
# https://dor.sd.gov/media/aa2jrhcj/renewable-resource-property.pdf
#
# STATE TN | Tennessee
#
# TN-1: TDEC Organics Management / Recycling Equipment grants
# Processes: composting; eligible organics recovery infrastructure
# Cash flow: capital_grant
# Scope/eligibility: Municipalities/counties/nonprofits; awarded eligible organics
# equipment and processing costs. Do not assign to an unaffiliated private HTC/HTG
# refinery or assume recurring support.
# CI/inventory/method: No program CI credit inferred; retain eligibility evidence and
# metered/awarded quantities.
# Status: official grants page currently lists applications closed
# https://www.arts.tn.gov/environment/program-areas/solid-waste/materials-management/grants-administration.html
# https://www.arts.tn.gov/environment/about-tdec/grants/materials-management/waste-reduction.html
#
# STATE TX | Texas
#
# TX-1: ERCOT Renewable Energy Credit program
# Processes: eligible biomass/biogas electricity
# Cash flow: taxable_credit_sales
# Scope/eligibility: Certified generator relying on naturally regenerated renewable
# resources including biomass/biomass-based waste. Claim metered eligible MWh and
# retained attributes; not RNG/char/compost production tonnage.
# CI/inventory/method: No program CI credit inferred; retain eligibility evidence and
# metered/awarded quantities.
# Status: program identified; current award/contract and facility approval must be
# confirmed
# https://www.ercot.com/services/programs/rec/index
#
# STATE UT | Utah
#
# UT-1: Renewable Energy Systems Tax Credit
# Processes: qualified commercial biomass electricity/thermal energy systems
# Cash flow: tax_credit
# Scope/eligibility: OED certification of eligible commercial asset. Current official
# page lists commercial biomass/thermal technologies and upcoming 2028 sunset; use
# current statute and actual placed-in-service window. No automatic whole-refinery
# eligible basis.
# CI/inventory/method: No program CI credit inferred; retain eligibility evidence and
# metered/awarded quantities.
# Status: current statutory certification; verify current-year window and election
# exclusions
# https://energy.utah.gov/homepage/tax-credits/renewable-energy-systems-tax-credit/
#
# UT-2: Renewable electricity Production Tax Credit
# Processes: large qualified biomass electricity
# Cash flow: tax_credit
# Scope/eligibility: OED identifies biomass electricity projects over660kW; actual
# qualifying electricity, installed capacity, certification, statutory production years
# and elections determine credit.
# CI/inventory/method: No program CI credit inferred; retain eligibility evidence and
# metered/awarded quantities.
# Status: program identified; taxpayer-specific qualification
# https://energy.utah.gov/homepage/tax-credits/production-tax-credit/
#
# UT-3: Qualified hydrogen production refundable state tax credit
# Processes: RNG-to-hydrogen; qualifying clean-electricity water electrolysis; direct
# waste HTG not presumed eligible
# Cash flow: refundable_tax_credit
# Scope/eligibility: Utah Code59-7-614(7) requires a defined hydrogen production system
# (clean-source electricity from water, or renewable natural gas to hydrogen), OED
# certification and eligible in-service window; excludes duplicate electricity/hydrogen
# state credits. Rate $0.12/kg, at most5,600 metric tonnes/year, for48 months. Direct
# biomass/wet-waste HTG is not itself within the stated RNG/electrolysis definition.
# CI/inventory/method: Not a GREET CI production tier: document qualifying feed/energy
# source and certified produced kg, ownership/use or sales; federal45V qualification
# remains separate.
# Status: statutory section effective Jan1 2026; systems must meet current-law
# placed-in-service/certification dates; caller verifies amendments
# https://le.utah.gov/xcode/Title59/Chapter7/C59-7-S614_2026010120250507.pdf
#
# STATE VA | Virginia
#
# VA-1: RPS eligibility limitations for biomass/waste resources
# Processes: specified grandfathered biomass/landfill electricity
# Cash flow: taxable_credit_sales_only_if_certified
# Scope/eligibility: Current Virginia RPS lists narrow grandfathered
# waste-to-energy/landfill/biomass facilities and conditions. Do not infer a new
# mixed-waste AD/HTC/HTG/pyrolysis plant is eligible from generic biomass status. 2026
# Energy Plan biogas opportunities are planning proposals, not cash awards.
# CI/inventory/method: No program CI credit inferred; retain eligibility evidence and
# metered/awarded quantities.
# Status: new generic bioenergy facility eligibility not established
# https://law.lis.virginia.gov/vacode/title56/chapter23/section56-585.5/
# https://www.energy.virginia.gov/va-energy-plan
#
# STATE VT | Vermont
#
# VT-1: Renewable Energy Standard and standard-offer programs
# Processes: qualified AD methane electricity; eligible biomass electricity
# Cash flow: taxable_credit_sales_or_contracted_power_sales
# Scope/eligibility: 30VSA8002 includes sewage/landfill/agricultural/food-waste anaerobic
# methane but excludes other solid waste except silvicultural waste. PUC certification,
# resource category and contract govern. No automatic certificate on methane sold without
# eligible power.
# CI/inventory/method: No program CI credit inferred; retain eligibility evidence and
# metered/awarded quantities.
# Status: program identified; current award/contract and facility approval must be
# confirmed
# https://legislature.vermont.gov/statutes/section/30/089/08002
# https://puc.vermont.gov/electric/renewable-energy-standard
# https://legislature.vermont.gov/statutes/fullchapter/30/089
#
# VT-2: Clean Energy Development Fund
# Processes: eligible renewable biomass energy projects
# Cash flow: capital_grant_or_loan
# Scope/eligibility: Only actual authorized funding round and eligible resource/practice;
# statute allows grants and loans. Closed historic programs are not assumed open.
# CI/inventory/method: No program CI credit inferred; retain eligibility evidence and
# metered/awarded quantities.
# Status: program identified; current award/contract and facility approval must be
# confirmed
# https://publicservice.vermont.gov/renewables/clean-energy-development-fund-cedf/funding-opportunities
# https://legislature.vt.gov/statutes/section/30/089/08015
#
# STATE WA | Washington
#
# WA-1: Clean Fuel Standard
# Processes: AD/RNG transportation fuel; HTG methane/hydrogen transport fuel; qualified
# upgraded pyrolysis fuels
# Cash flow: taxable_credit_sales
# Scope/eligibility: Eligible approved transportation fuel supplied/used in Washington,
# registered credit generator and owned attributes; no generic credits for raw oil or
# solid/compost output.
# CI/inventory/method: WA-GREET well-to-wheel approved pathway; Oregon/California pathway
# may support an application but Ecology approval/adjustment required. Retain
# feedstock-source methane baseline/leakage, energy/H2, processing, distribution and
# end-use inventory, gCO2e/MJ, EER, annual benchmark and quarterly destination/ownership
# verification.
# Status: operating program
# https://ecology.wa.gov/air-climate/reducing-greenhouse-gas-emissions/clean-fuel-standard/fuel-pathways-and-carbon-intensity
#
# WA-2: Dairy Digester Program
# Processes: dairy AD/biogas/RNG
# Cash flow: capital_grant
# Scope/eligibility: Commerce grants for development/repair of dairy anaerobic digesters,
# actual grant terms and applicants. No automatic award for non-dairy mixed-waste plants.
# CI/inventory/method: No program CI credit inferred; retain eligibility evidence and
# metered/awarded quantities.
# Status: awards/program confirmed; new current application round must be checked
# https://www.commerce.wa.gov/epic/dairy-digester-program/
# https://content.govdelivery.com/accounts/WADOC/bulletins/41d89a5
#
# WA-3: Compost Reimbursement Program
# Processes: compost application
# Cash flow: customer_grant_not_producer_credit
# Scope/eligibility: Farmer-direct purchase/use reimbursement. Statutory program remains,
# but WSDA says no funding in 2025–2027 operating budget; no enabled current cash.
# Producer gets only actual product sales.
# CI/inventory/method: No program CI credit inferred; retain eligibility evidence and
# metered/awarded quantities.
# Status: unfunded in2025–2027; do not assume receipts
# https://agr.wa.gov/departments/land-and-water/natural-resources/soil-health/compost-reimbursement
# https://app.leg.wa.gov/RCW/default.aspx?cite=15.04.420
#
# WA-4: Anaerobic-digester and biogas-processing sales/use-tax exemption
# Processes: AD/RNG; qualifying digester-biogas/digestate coproduct equipment
# Cash flow: reduce_eligible_capital_or_repair_cost_and_depreciable_basis_as_applicable
# Scope/eligibility: Owners/operators of ADs and persons processing AD or landfill biogas
# into marketable coproducts. Covers eligible components/construction/repair and biogas
# equipment; definition includes conditioning, compression, nutrient recovery and
# electricity generation. Buyer exemption certificate and MyDOR preference addendum
# required. No assumption of exemption for standalone HTC/HTG/pyrolysis/compost plant.
# CI/inventory/method: No CI-based credit inferred; document eligible assets, output,
# exemptions and ownership.
# Status: Expires Jan1 2029; use actually exempt asset purchases/services and avoid a
# duplicate incentive receipt.
# https://dor.wa.gov/education/industry-guides/agriculture-tax-guide/anaerobic-digesters-salesuse-tax-exemption
# https://dor.wa.gov/taxes-rates/tax-incentives/tax-incentive-programs
#
# STATE WI | Wisconsin
#
# WI-1: Focus on Energy renewable-energy custom incentives
# Processes: biogas systems; biomass energy systems
# Cash flow: award_specific_rebate_or_grant
# Scope/eligibility: Participating utility customer and pre-approved eligible custom
# renewable energy upgrade; current program guide, cost-effectiveness and installation
# requirements govern. Biogas/biomass listed; not a universal RNG/char production rate.
# CI/inventory/method: No program CI credit inferred; retain eligibility evidence and
# metered/awarded quantities.
# Status: program identified; current award/contract and facility approval must be
# confirmed
# https://focusonenergy.com/business/custom-incentives
#
# WI-2: PSC Energy Innovation Grant Program
# Processes: approved bioenergy/energy project
# Cash flow: capital_grant
# Scope/eligibility: Eligible project/applicant categories and energy priorities are
# chosen for each Commission grant round; no automatic application to every
# waste-conversion technology.
# CI/inventory/method: No program CI credit inferred; retain eligibility evidence and
# metered/awarded quantities.
# Status: program identified; current award/contract and facility approval must be
# confirmed
# https://psc.wi.gov/Pages/ServiceType/OEI/EnergyInnovationGrantProgram.aspx
#
# STATE WV | West Virginia
#
# WV-1: Recycling Assistance Grant Program
# Processes: eligible non-sludge compost/recycling infrastructure
# Cash flow: capital_grant
# Scope/eligibility: Actual eligible recycling projects/applicants; official grant
# booklet expressly excludes sewage-sludge processing facilities and sewage-sludge
# compost from recycling definitions. Verify other organics eligibility before claiming.
# CI/inventory/method: No program CI credit inferred; retain eligibility evidence and
# metered/awarded quantities.
# Status: program identified; no blanket AD/HTC/HTG/pyrolysis eligibility
# https://dep.wv.gov/environmental-advocate/reap/grantprograms/Documents/Recycling%20Assistance%20Grant%20Booklet.pdf
# https://grants.wv.gov/grants/Pages/grantdetails.aspx?grantid=71
#
# STATE WY | Wyoming
# Screening note: No state-specific production/CI credit or direct incentive for the five
# process families established in this bounded primary-source review. This is not proof
# of absence; review current state/agency solicitations and project-specific
# utility/local contracts. Federal programs remain separate. Official sources:
# https://sbd.wyo.gov/grants/grants-connect-hub ;
# https://agriculture.wy.gov/divisions/index.php?section=Grants-and-Opportunities .
# No eligible industrial state-specific mechanism established in this review.
#
# Further primary screening and current solicitations:
# https://afdc.energy.gov/laws
# https://afdc.energy.gov/laws/state
# https://www.epa.gov/lmop/state-funding-resources-landfill-gas-energy-projects
# A directory, mandate or announced grant is not an awarded cash receipt.
#endregion
