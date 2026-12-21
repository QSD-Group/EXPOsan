# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Common mixed-feed examples and reproducible HTG audit reports."""
from dataclasses import asdict,replace
from pathlib import Path
from html import escape
import json,math
import numpy as np
from scipy.optimize import brentq
from .._common import Feedstock,Economics
from .._capacity import comparison_schedule, dry_short_tpd_to_kg_h, resolve_uptime_ratio, SHORT_TON_KG
from .system import create_system,local_cost_settings
from .process_settings import HTGConfig
from ..pyrolysis.process_settings import existing_feed_price


def clean(value):
    if isinstance(value,dict):return {str(k):clean(v) for k,v in value.items()}
    if isinstance(value,(tuple,list,np.ndarray)):return [clean(v) for v in value]
    if isinstance(value,(np.integer,)):return int(value)
    if isinstance(value,(float,np.floating)):return float(value) if math.isfinite(value) else None
    return value


def mixed_basis(dry_short_tons_day=110.,capacity_uptime_ratio=None,*,uptime_ratio=None):
    """Resolve the comparison recipe, online nameplate feed and annual schedule."""
    config=json.loads((Path(__file__).parents[2]/'comparison_lhs_config.json').read_text())
    selected_uptime=resolve_uptime_ratio(uptime_ratio,capacity_uptime_ratio)
    if selected_uptime is not None:
        config.pop('capacity_uptime_ratio',None)
        config['uptime_ratio']=selected_uptime
    schedule=comparison_schedule(config)
    recipe=config['recipe_wet_mass']
    composition={};fibers={};price=0.
    for name,weight in recipe.items():
        feed=Feedstock.from_name(name)
        for k,v in feed.composition.items():composition[k]=composition.get(k,0.)+weight*v
        for k,v in feed.carbohydrate_fractions.items():fibers[k]=fibers.get(k,0.)+weight*v
        price+=weight*existing_feed_price(name)
    if config.get('feedstock_price_usd_t') is not None:price=config['feedstock_price_usd_t']
    ts=1-composition['Water']
    feed=Feedstock(name='+'.join(f'{k}:{v:g}' for k,v in recipe.items()),
        total_solids=ts,vs_fraction=1-composition['Ash']/ts,composition=composition,
        carbohydrate_fractions=fibers)
    dry_kg_h=dry_short_tpd_to_kg_h(dry_short_tons_day)
    wet_tpd=dry_kg_h/ts*24/1000
    transport=config.get('feedstock_transport',{})
    from .._transport import DEFAULT_DISTANCE_KM,DEFAULT_RATE_USD_DRY_T_KM
    economics=Economics.from_htl(feedstock_price_usd_t=price,operating_days=schedule['operating_days'],
        feedstock_transport_distance_km=transport.get('distance_km',DEFAULT_DISTANCE_KM),
        feedstock_transport_usd_dry_t_km=transport.get('usd_dry_t_km',DEFAULT_RATE_USD_DRY_T_KM))
    if config.get('electricity_price_usd_kwh') is not None:
        p=config['electricity_price_usd_kwh']
        economics=replace(economics,electricity_buy_usd_kwh=p,electricity_sell_usd_kwh=p)
    basis=dict(recipe_wet_mass=recipe,dry_short_tons_day=dry_short_tons_day,
        capacity_uptime_ratio=schedule['uptime_ratio'],uptime_ratio=schedule['uptime_ratio'],dry_kg_h=dry_kg_h,
        wet_metric_tpd_operating=wet_tpd,operating_days=economics.operating_days,
        operating_hours=schedule['operating_hours'],
        annual_dry_short_tons=dry_kg_h*schedule['operating_hours']/SHORT_TON_KG,
        annual_dry_metric_tonnes=dry_kg_h*schedule['operating_hours']/1000,
        feedstock_price_usd_wet_metric_tonne=price,
        hourly_conversion='nameplate dry short tons/day * 907.18474 / 24; uptime changes annual hours only')
    return feed,economics,basis,config


def irr(tea):
    """Bracket every finite cash-flow root; never report the discount rate as IRR."""
    from .tea import cashflow_irr
    return cashflow_irr(tea)


def serialize(result,basis):
    analysis,tea=result.tea(return_tea=True)
    rate,status=irr(tea)
    analysis.update(IRR=rate,IRR_status=status,total_purchased_equipment_cost=
                    sum(x['purchase_usd'] for x in result.equipment))
    native=result.native_system
    with local_cost_settings(result.economics):
        native_outputs={
            'sys.installed_equipment_cost':float(native.installed_equipment_cost),
            'sys.material_cost':float(native.material_cost),'sys.sales':float(native.sales),
            'sys.utility_cost':float(native.utility_cost),
            'sys.power_utility.cost*sys.operating_hours':float(native.power_utility.cost*native.operating_hours),
            'sys.operating_hours':float(native.operating_hours),
            'tea.TDC':float(tea.TDC),'tea.FCI':float(tea.FCI),'tea.TCI':float(tea.TCI),
            'tea.AOC':float(tea.AOC),'tea.FOC':float(tea.FOC),'tea.VOC':float(tea.VOC),
            'tea.sales':float(tea.sales),'tea.NPV':float(tea.NPV),
            'product.F_mass*sys.operating_hours':float(result.native_streams[result.config.route].F_mass*result.hours)}
    streams={}
    for name,s in result.native_streams.items():
        streams[name]=dict(temperature_K=s.T,pressure_Pa=s.P,phase=s.phase,mass_kg_h=s.F_mass,
            CPA_enthalpy_kJ_h=result.properties.enthalpy(s),
            composition_kg_h={c.ID:float(s.imass[c.ID]) for c in s.chemicals if s.imass[c.ID]},
            mass_fraction={c.ID:float(s.imass[c.ID]/s.F_mass) for c in s.chemicals if s.imass[c.ID]})
    product=result.native_streams[result.config.route]
    target=result.design['product_target']
    raw=result.native_streams['raw_gas']
    recovery=float(product.imass[target]/raw.imass[target]) if raw.imass[target] else 0.
    unit_table=[dict(ID=u.ID,unit_class=type(u).__name__,ins=[s.ID for s in u.ins],outs=[s.ID for s in u.outs],
        design=dict(u.design_results),purchased_usd=sum(u.purchase_costs.values()),
        installed_usd=sum(u.installed_costs.values()),electricity_kW=u.power_utility.rate,
        heating_service_kJ_h=sum(h.unit_duty for h in u.heat_utilities if h.agent and h.agent.isheating_agent),
        cooling_service_kJ_h=-sum(min(h.unit_duty,0.) for h in u.heat_utilities if h.agent and h.agent.iscooling_agent),
        heat_kJ_h=sum(h.unit_duty for h in u.heat_utilities)) for u in result.native_system.units]
    return clean(dict(technology=result.technology,capacity_basis=basis,feedstock=asdict(result.feedstock),
        economics=asdict(result.economics),config=asdict(result.config),tea=analysis,
        streams=streams,equipment=result.equipment,units=unit_table,design=result.design,native_biosteam_outputs=native_outputs,
        inventory_annual=result.inventory_annual,notes=result.notes,
        product=dict(target=target,component_kg_h=float(product.imass[target]),
            total_kg_h=product.F_mass,recovery_from_raw_gas=recovery,
            recovery_specification=result.config.recovery,
            recovery_basis='PSA recovery is specified; methane train recovery is calculated, not forced to the absorption benchmark',
            yield_kg_per_dry_metric_tonne=float(product.imass[target]/basis['dry_kg_h']*1000))))


def table(rows,columns):
    return '<table><thead><tr>'+''.join('<th>'+escape(c)+'</th>' for c in columns)+'</tr></thead><tbody>'+''.join(
        '<tr>'+''.join('<td>'+escape(str(row.get(c,'')))+'</td>' for c in columns)+'</tr>' for row in rows)+'</tbody></table>'


def write_report(records,directory):
    pieces=['<!doctype html><html lang="en"><meta charset="utf-8"><title>HTG baseline audit</title>',
        '<style>body{font:15px Calibri,Arial;margin:32px;color:#183140}table{border-collapse:collapse;margin:18px 0;width:100%}th,td{border:1px solid #b8c8d0;padding:7px;text-align:left;vertical-align:top}th{background:#183d53;color:white}tr:nth-child(even){background:#edf3f6}pre{white-space:pre-wrap}h1,h2{color:#183d53}</style>',
        '<h1>Wet-feed HTG: baseline audit</h1><p>Constant 2020 USD. Numerical closure is separate from experimental validation. These are illustrative mixed-waste conversion scenarios; IRR differences are not validated technology rankings.</p>']
    rows=[]
    for r in records:
        t=r['tea'];p=r['product']
        rows.append(dict(route=r['config']['route'],dry_short_tons_day=r['capacity_basis']['dry_short_tons_day'],
            wet_metric_tpd=r['capacity_basis']['wet_metric_tpd_operating'],product_kg_h=p['component_kg_h'],
            yield_kg_dry_t=p['yield_kg_per_dry_metric_tonne'],
            purity=r['design']['validation']['product_purity_dry_mol'],
            purchased_USD=t['total_purchased_equipment_cost'],installed_USD=t['installed_cost'],
            FCI_USD=t['fixed_capital'],TCI_USD=t['total_investment'],OPEX_USD_yr=t['annual_opex'],
            gate_USD_yr=t['annual_revenues']['gate_fee'],commodity_sales_USD_yr=t['annual_revenues'][r['config']['route']],
            RIN_sales_USD_yr=t['annual_revenues'].get('RIN_credit',0.),LCFS_sales_USD_yr=t['annual_revenues'].get('LCFS_credit',0.),
            IRR=t['IRR'],IRR_status=t['IRR_status'],NPV_USD=t['NPV']))
    pieces.append(table(rows,list(rows[0])))
    for r in records:
        pieces.extend(['<h2>'+escape(r['config']['route'])+'</h2>',
            '<p>Physical checks: '+str(r['design']['validation']['numerical_checks_passed'])+
            '; raw-gas target recovery: '+str(r['product']['recovery_from_raw_gas'])+'</p>',
            '<h3>Source-to-assumption map</h3>',table(r['design']['source_assumptions'],['item','source','locator','value','scope']),
            '<h3>Equipment design and installed cost</h3>',
            table(r['units'],['ID','unit_class','ins','outs','design','purchased_usd','installed_usd','electricity_kW','heat_kJ_h']),
            table(r['equipment'],['owner','unit_class','name','purchase_usd','installed_usd','design_basis','source','locator','exponent','reference_cepci','reference_size','actual_size','pressure_material_correction','validity']),
            '<h3>Streams: component flows in kg/h</h3>',
            table([dict(name=k,**v) for k,v in r['streams'].items()],['name','temperature_K','pressure_Pa','phase','mass_kg_h','composition_kg_h']),
            '<h3>Annual operating costs and revenues</h3>',
            table([dict(item=k,USD_year=v) for k,v in r['tea']['annual_costs'].items()],['item','USD_year']),
            table([dict(item=k,USD_year=v) for k,v in r['tea']['annual_revenues'].items()],['item','USD_year']),
            '<h3>Utility inventory</h3>',table([dict(item=k,annual_quantity=v) for k,v in r['inventory_annual'].items()],['item','annual_quantity']),
            '<h3>Mass, CHONS, energy and equilibrium checks</h3><pre>'+escape(json.dumps(r['design']['validation'],indent=2))+'</pre>',
            '<h3>Equilibrium diagnostics</h3><pre>'+escape(json.dumps(r['design']['equilibrium'],indent=2))+'</pre>',
            '<h3>Independent literature screen</h3><pre>'+escape(json.dumps(r.get('literature_benchmark'),indent=2))+'</pre>',
            '<h3>Model limitations</h3><ul>'+''.join('<li>'+escape(x)+'</li>' for x in r['notes'])+'</ul>'])
    pieces.append('</html>')
    (directory/'baseline_report.html').write_text('\n'.join(pieces),encoding='utf8')


def run_baselines(output_directory,*,routes=('methane','hydrogen'),dry_short_tons_day=110.,capacity_uptime_ratio=None,uptime_ratio=None):
    directory=Path(output_directory).resolve()
    # Analysis outputs must remain in a module tmp directory.
    tmp=(Path(__file__).parent/'tmp').resolve()
    if not directory.is_relative_to(tmp):raise ValueError('HTG analysis outputs must be inside htg/tmp/')
    directory.mkdir(parents=True,exist_ok=True)
    feed,economics,basis,comparison=mixed_basis(dry_short_tons_day,capacity_uptime_ratio,uptime_ratio=uptime_ratio)
    records=[];benchmark=None
    for route in routes:
        settings=comparison.get('htg_'+route,{})
        result=create_system(basis['wet_metric_tpd_operating'],feedstock=feed,economics=economics,
            config=HTGConfig(route=route),markets=settings.get('markets'),ID='baseline_htg_'+route,
            cooling_price_usd_mj=settings.get('system_kwargs',{}).get('cooling_price_usd_mj',0.))
        record=serialize(result,basis)
        if benchmark is None:
            from .validation import literature_benchmark
            benchmark=literature_benchmark(result.properties.chemicals,result.properties)
        record['literature_benchmark']=benchmark;records.append(record)
        (directory/(route+'_baseline.json')).write_text(json.dumps(record,indent=2,allow_nan=False),encoding='utf8')
        # Native BioSTEAM diagram; no browser launch is required.
        result.native_system.diagram(kind='thorough',file=str(directory/(route+'_flowsheet')),format='svg',display=False)
        print(route,json.dumps(dict(product=record['product'],installed_USD=record['tea']['installed_cost'],
            FCI_USD=record['tea']['fixed_capital'],TCI_USD=record['tea']['total_investment'],
            OPEX_USD_year=record['tea']['annual_opex'],IRR=record['tea']['IRR'],
            checks_passed=record['design']['validation']['numerical_checks_passed'])),flush=True)
    write_report(records,directory)
    (directory/'summary.json').write_text(json.dumps([dict(route=r['config']['route'],
        product=r['product'],tea=r['tea']) for r in records],indent=2,allow_nan=False),encoding='utf8')
    return records


def run_perturbations(output_directory,*,relative_change=.10,baseline_directory=None):
    """Compare two independently rebalanced organic composition perturbations."""
    if not 0<relative_change<1:raise ValueError('Use a relative perturbation between zero and one')
    directory=Path(output_directory).resolve()
    tmp=(Path(__file__).parent/'tmp').resolve()
    if not directory.is_relative_to(tmp):raise ValueError('Analysis outputs must be inside htg/tmp/')
    directory.mkdir(parents=True,exist_ok=True)
    feed,economics,basis,comparison=mixed_basis()
    records=[];rows=[];feed_rows=[]
    for route in ('methane','hydrogen'):
        baseline_file=Path(baseline_directory or tmp/'baselines')/(route+'_baseline.json')
        baseline=json.loads(baseline_file.read_text())
        base_fci=baseline['tea']['fixed_capital']
        for component in ('Lipids','Proteins'):
            composition=dict(feed.composition)
            organic=sum(composition[k] for k in ('Lipids','Proteins','Carbohydrates'))
            target=composition[component]*(1+relative_change)
            other=sum(composition[k] for k in ('Lipids','Proteins','Carbohydrates') if k!=component)
            multiplier=(organic-target)/other
            for k in ('Lipids','Proteins','Carbohydrates'):
                composition[k]=target if k==component else composition[k]*multiplier
            fibers={k:v*multiplier for k,v in feed.carbohydrate_fractions.items()}
            case=component.lower()+'_plus_'+str(round(relative_change*100))+'percent'
            changed=replace(feed,name=feed.name+' '+case,composition=composition,carbohydrate_fractions=fibers)
            result=create_system(basis['wet_metric_tpd_operating'],feedstock=changed,economics=economics,
                config=HTGConfig(route=route),markets=comparison['htg_'+route].get('markets'),
                ID=route+'_'+case)
            record=serialize(result,basis);record['perturbation']=dict(component=component,
                relative_change=relative_change,rebalance='Other organics decrease proportionally; water, ash and dry capacity fixed')
            records.append(record)
            (directory/(route+'_'+case+'.json')).write_text(json.dumps(record,indent=2,allow_nan=False),encoding='utf8')
            check=record['design']['validation'];t=record['tea'];p=record['product']
            basecheck=baseline['design']['validation'];bt=baseline['tea'];bp=baseline['product']
            total_org=sum(result.streams_kg_h['reactor_feed'].get(k,0.) for k in result.process_units['gasifier'].availability)
            converted=total_org-check['unconverted_biochemical_kg_h']
            baseorg=sum(baseline['streams']['reactor_feed']['composition_kg_h'].get(k,0.) for k in result.process_units['gasifier'].availability)
            baseconverted=baseorg-basecheck['unconverted_biochemical_kg_h']
            row=dict(route=route,case=case,available_organic_kg_h=converted,
                available_organic_change_percent=(converted/baseconverted-1)*100,
                overall_available_fraction=converted/total_org,
                product_kg_h=p['component_kg_h'],product_change_percent=(p['component_kg_h']/bp['component_kg_h']-1)*100,
                yield_kg_dry_t=p['yield_kg_per_dry_metric_tonne'],
                heating_MJ_h=record['inventory_annual']['heat_import_mj']/result.hours,
                heating_change_percent=(record['inventory_annual']['heat_import_mj']/baseline['inventory_annual']['heat_import_mj']-1)*100,
                cooling_MJ_h=record['inventory_annual']['cooling_mj']/result.hours,
                electricity_kW=record['inventory_annual']['electricity_import_kwh']/result.hours,
                electricity_change_percent=(record['inventory_annual']['electricity_import_kwh']/baseline['inventory_annual']['electricity_import_kwh']-1)*100,
                water_kg_h=record['inventory_annual']['water_kg']/result.hours,
                installed_USD=t['installed_cost'],installed_change_percent=(t['installed_cost']/bt['installed_cost']-1)*100,
                FCI_USD=t['fixed_capital'],FCI_change_USD=t['fixed_capital']-base_fci,
                TCI_USD=t['total_investment'],OPEX_USD_year=t['annual_opex'],OPEX_change_USD_year=t['annual_opex']-bt['annual_opex'],
                product_sales_USD_year=t['annual_revenues'][route],
                policy_revenue_USD_year=sum(t['annual_revenues'].get(k,0.) for k in ('RIN_credit','LCFS_credit')),
                sales_change_USD_year=t['annual_revenue']-bt['annual_revenue'],
                NPV_USD=t['NPV'],NPV_change_USD=t['NPV']-bt['NPV'],IRR=t['IRR'],IRR_status=t['IRR_status'],
                numerical_checks_passed=check['numerical_checks_passed'],
                independent_water_check_passed=check['independent_water_property_check']['passed'])
            rows.append(row)
            feed_rows.append(dict(route=route,case=case,wet_mass_fractions=result.design['effective_wet_composition'],
                                  component_conversion=result.design['component_availability']))
            print('PERTURBATION',json.dumps(clean(row)),flush=True)
    data=clean(dict(basis=basis,perturbation_relative_change=relative_change,results=rows,feeds_and_conversion=feed_rows,
        interpretation='Availability fractions are held at their calibrated-anchor/illustrative scenario values; converted masses, elemental inventory, equilibrium products, downstream design and costs are recalculated. All IRRs are equity cash-flow roots; undefined roots are not zero.',
        limitations=['Methane CPA water-density screen fails at 400 C and 30 MPa.',
                     'Biochemical relative reactivities, methane nitrogen rejection and high-temperature equipment prices require calibration/quotes.']))
    (directory/'perturbation_summary.json').write_text(json.dumps(data,indent=2,allow_nan=False),encoding='utf8')
    html=['<!doctype html><html lang="en"><meta charset="utf-8"><title>HTG composition perturbations</title>',
          '<style>body{font:15px Calibri,Arial;margin:28px;color:#183140}table{border-collapse:collapse;font-size:13px}th,td{padding:7px;border:1px solid #bdccd4;vertical-align:top}th{background:#183d53;color:white}tr:nth-child(even){background:#edf3f6}</style>',
          '<h1>HTG composition perturbation check</h1><p>110 dry US short tons/day; the same 0.9 conversion convention and 330 operating days. Lipid or protein wet mass fraction increases by 10% relative, paid for by proportional reduction of the other organics. Feed water and ash, total dry feed, gate fee and finance remain fixed.</p>',
          '<p>Scenario diagnostics only: methane water-density screening fails (CPA +34.4% versus IAPWS-95). Mixed-feed conversion and separation specifications are not experimentally validated. No IRR root is reported as undefined, never as zero.</p>',
          table(rows,list(rows[0])), '<h2>Feed and availability details</h2>',table(feed_rows,['route','case','wet_mass_fractions','component_conversion']),'</html>']
    (directory/'perturbation_report.html').write_text('\n'.join(html),encoding='utf8')
    return data


