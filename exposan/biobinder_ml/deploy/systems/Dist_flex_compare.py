# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    
    Ali Ahmad <aliahmad1331@gmail.com>
    Yalin Li <mailto.yalin.li@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.

References
[1] Snowden-Swan et al., Wet Waste Hydrothermal Liquefaction and Biocrude Upgrading to Hydrocarbon Fuels:
    2021 State of Technology; PNNL-32731; Pacific Northwest National Lab. (PNNL), Richland, WA (United States), 2022.
    https://doi.org/10.2172/1863608.
'''

# !!! Temporarily ignoring warnings
# import warnings
# warnings.filterwarnings('ignore')
import numpy as np
import os, biosteam as bst, qsdsan as qs
from qsdsan import sanunits as qsu
from qsdsan.utils import clear_lca_registries
from exposan.htl import create_tea
# from exposan.saf.utils import find_Lr_Hr
from exposan.biobinder_ml import (
    _HHV_per_GGE,
    _load_components,
    _load_process_settings,
    _units as u,
    BiobinderTEA,
    cutoff_fracs_from_feed,
    data_path,
    find_Lr_Hr,
    # feedstock_composition,
    HTL_yields,
    pilot_dry_flowrate as default_pilot,
    price_dct,
    results_path,
    tea_kwargs,
    limit_internal_hx,
    configure_utilities,
    set_eff_hx_temperature,
    feedprice_dct,
    )

_psi_to_Pa = 6894.76
SnowdenSwan_factor= 1.0646188596312727
configure_utilities()
from exposan.biobinder_ml._feedstocks import get_feedstock_composition
from exposan.biobinder_ml._rf_htl_predictor import predict_htl_yields_from_rf
from exposan.biobinder_ml._ml_features import FeatureDefaults
from joblib import load
from exposan.biobinder_ml._distill_utils_flex import add_runtime_LHK_LrHr_spec
from exposan.biobinder_ml.deploy.technologies._transport import (
    DEFAULT_DISTANCE_KM, DEFAULT_RATE_USD_DRY_T_KM)
from exposan.biobinder_ml.deploy.technologies._capacity import (
    DEFAULT_DRY_SHORT_TPD, DEFAULT_OPERATING_DAYS, dry_short_tpd_to_kg_h)
import os
DISTILLATION_POLICY = "min_purchase_cost"

from pathlib import Path
from joblib import load

_RF_MODEL = None

def _get_rf_model():
    """
    Load the trained RF HTL yield model once and cache it.
    """
    global _RF_MODEL

    if _RF_MODEL is None:

        model_path = Path(
            r"C:\Work\Rutgers\QSDsan\EXPOsan\exposan\biobinder_ml\results\rf_yield_model.joblib"
        )

        if not model_path.exists():
            raise FileNotFoundError(
                f"RF model not found:\n{model_path}"
            )

        print(f"\nLoading RF model from:\n{model_path}")

        _RF_MODEL = load(model_path)

        print("RF model loaded successfully.\n")

    return _RF_MODEL

# %%

__all__ = ('create_system', 'gwp_dict')



gwp_dict = {
       'feedstock': 0,
       'landfill': 400/1e3, # nearly 400 kg CO2e/tonne, Nordahl et al., 2020
       'composting': -41/1e3, # -41 kg CO2e/tonne, Nordahl et al., 2020
       'anaerobic_digestion': (-36-2)/2, # -36 to -2 kg CO2e/tonne, Nordahl et al., 2020
       'trans_feedstock': 0.011856, # 78 km, https://ecoquery.ecoinvent.org/3.10/cutoff/dataset/9393/impact_assessment, Snowden-Swan PNNL 32731
       'trans_biocrude': 0.024472, # 100 miles,https://ecoquery.ecoinvent.org/3.10/cutoff/dataset/9393/impact_assessment, Snowden-Swan PNNL 32731
       'H2': -9.3368, # Compressed gaseous H2 produced from NA NG for SAF Prodcution, GREET 2024
       'natural_gas': 0.3674+(44/16), # NA NG from Shale and Conventional Recovery, include combustion, GREET 2024
       'process_water': 0,
       'electricity': 0.3855 , # kg CO2e/kWh, Non-distributed U.S. Mix, GREET 2024
       'steam': 85.4330/1e3, # g CO2e/MJ, Mix: Natural Gas and Still Gas, GREET 2024
       'cooling_water': 0.068359242, # https://ecoquery.ecoinvent.org/3.10/cutoff/dataset/14408/impact_assessment
       'chilled_water': 0.068359242, # https://ecoquery.ecoinvent.org/3.10/cutoff/dataset/14408/impact_assessment
       'cooling': 0.066033, # kg CO2e/MJ, Feng et al., 2024
       'diesel': -0.6456 , # kg CO2e/kg, Conventional Diesel from Crude Oil for US Refineries, GREET 2024
       'N': -3.5022, # kg CO2e/kg N, Mix: Nitrogen Average, GREET 2024
       'P': -1.1506*(98/31), # H3PO4, Production of Phosphoric Acid, GREET 2024
       'K': -1.6145*(56/39), # KOH, Production, GREET 2024
       'COD': 1.7, # Li et al., 2023
       'wastewater': 0.2629/1e3, # kg CO2e/m3, Industrial Wastewater Treatment, GREET 2024
       'ethylene': 1.0159 #US Average Production, GREET 2024
       }

def create_system(
        flowsheet=None,
        feedstock_id='sludge',
        feedstock_composition_override=None,
        tea_overrides=None,
        central_dry_flowrate=None,
        pilot_dry_flowrate=None,
        decentralized_HTL=False,
        decentralized_upgrading=False,
        skip_EC=False,
        generate_H2=False,
        EC_config=None,
        # crude_fracs=None,
        # oil_fracs=None,
        cutoff_fracs=None,
        biocrude_ratios=None,
        HTL_yields_override=None,
        distillation_policy = "min_purchase_cost",
        heavy_route="binder",
        feedstock_transport_distance_km=DEFAULT_DISTANCE_KM,
        feedstock_transport_usd_dry_t_km=DEFAULT_RATE_USD_DRY_T_KM,
        ):
    if heavy_route not in ("binder", "chp"):
        raise ValueError("heavy_route must be binder or chp")
    if not all(np.isfinite(v) and v >= 0 for v in (
            feedstock_transport_distance_km,feedstock_transport_usd_dry_t_km)):
        raise ValueError('Feedstock haul distance and tariff must be finite and nonnegative')
    qs.main_flowsheet.clear()
    clear_lca_registries()
    print(f"Received flowsheet: {flowsheet}")
    
    if central_dry_flowrate is None:        
        central_dry_flowrate = dry_short_tpd_to_kg_h(DEFAULT_DRY_SHORT_TPD)
    if pilot_dry_flowrate is None:
        pilot_dry_flowrate = default_pilot
    
    if decentralized_HTL is False:
        if decentralized_upgrading is False:
            flowsheet_ID = 'bb_CHCU'
            N_HTL = N_upgrading = 1
        else:
            raise ValueError('Centralized HTL, decentralized upgrading is not a valid configuration.')
    else:
        if decentralized_upgrading is False:
            flowsheet_ID = 'bb_DHCU'
            N_HTL = round(central_dry_flowrate/pilot_dry_flowrate)
            N_upgrading = 1
            pilot_dry_flowrate = central_dry_flowrate/N_HTL
        else:
            flowsheet_ID = 'bb_DHDU'
            N_HTL = N_upgrading = 1
            central_dry_flowrate = pilot_dry_flowrate
        
    if skip_EC is True:
        if generate_H2 is True:
            raise ValueError('Cannot generate H2 without EC.')
        if EC_config is not None:
            raise ValueError('Cannot set EC configurations while `skil_EC` is True.')
    
    if flowsheet is None:
        print(f"Creating new flowsheet with ID: {flowsheet_ID}")
        flowsheet = qs.Flowsheet(flowsheet_ID)
        qs.main_flowsheet.set_flowsheet(flowsheet)
    else:
        print(f"Using provided flowsheet with ID: {flowsheet.ID}")
    print(f"Active flowsheet set to: {qs.main_flowsheet.ID}")
    
    if hasattr(qs.main_flowsheet.flowsheet, flowsheet_ID):
        getattr(qs.main_flowsheet.flowsheet, flowsheet_ID).clear()  
    
    _load_process_settings()
    _load_components()
    
    scaled_feedstock = qs.WasteStream('scaled_feedstock', price=0.0)
    try:
        scaled_feedstock.price = float(feedprice_dct[feedstock_id])
    except KeyError:
        raise KeyError(f"No feedstock price defined for '{feedstock_id}'")
    FeedstockScaler = u.Scaler(
        'FeedstockScaler', ins=scaled_feedstock, outs='feedstock',
        scaling_factor=N_HTL, reverse=True,
        )
       
    FeedstockTrans = u.Transportation(
        'FeedstockTrans',
        ins=(FeedstockScaler-0, 'feedstock_trans_surrogate'),
        outs=('transported_feedstock',),
        N_unit=N_HTL,
        copy_ins_from_outs=True,
        transportation_unit_cost=0, # will be adjusted later
        transportation_distance=1, # 25 km ref [1]
        )

    # Price accounted for in PWC
    scaled_process_water = qs.WasteStream('scaled_process_water')
    feedstock_composition = (get_feedstock_composition(feedstock_id)
                            if feedstock_composition_override is None else
                            dict(feedstock_composition_override))
    required = {'Carbohydrates', 'Proteins', 'Lipids', 'Ash', 'Water'}
    if (set(feedstock_composition) != required or
        any(not np.isfinite(v) or v < 0 for v in feedstock_composition.values()) or
        abs(sum(feedstock_composition.values())-1) > 1e-9):
        raise ValueError('feedstock_composition_override must contain five nonnegative wet fractions summing to one')
    print(f'Feedstock used is {feedstock_id}')
    print("Corresponding composition:")
    for k, v in feedstock_composition.items():
         print(f"  {k}: {v:.2f}")
         
    dry_mass = (
    feedstock_composition["Carbohydrates"]
  + feedstock_composition["Proteins"]
  + feedstock_composition["Lipids"]
  + feedstock_composition["Ash"]
    )
    carb_wt    = feedstock_composition["Carbohydrates"] / dry_mass * 100
    protein_wt = feedstock_composition["Proteins"]      / dry_mass * 100
    lipids_wt  = feedstock_composition["Lipids"]        / dry_mass * 100
    ash_wt     = feedstock_composition["Ash"]           / dry_mass * 100
    
    rf_model = _get_rf_model()
    
    rf_pred = predict_htl_yields_from_rf(
     rf_model=rf_model,
     carb_wt=carb_wt,
     protein_wt=protein_wt,
     lipids_wt=lipids_wt,
     ash_wt=ash_wt,
     process={
         "Temperature (C)": 280,
         "Residence Time": 15,          # minutes
         "Solid content (w/w) %": 20,
         },
      )
    print("RF-predicted HTL yields:")
    for k, v in rf_pred.items():
        print(f"  {k}: {v:.3f}")
        
    HTL_yields.clear()
    HTL_yields.update(rf_pred if HTL_yields_override is None else HTL_yields_override)

    ProcessWaterScaler = u.Scaler(
        'ProcessWaterScaler', ins=scaled_process_water, outs='htl_process_water',
        scaling_factor=N_HTL, reverse=True,
        )

    FeedstockCond = u.Conditioning(
        'FeedstockCond', ins=(FeedstockTrans-0, ProcessWaterScaler.outs[0]),
        outs='conditioned_feedstock',
        feedstock_composition=feedstock_composition,
        feedstock_dry_flowrate=central_dry_flowrate if decentralized_HTL is False else pilot_dry_flowrate,
        target_HTL_solid_loading=0.2,
        )
    FeedstockCond.N_unit = N_HTL # init doesn't take this property

    aqueous_composition = {
        'N': 0.48/100,
        }
    aqueous_composition['HTLaqueous'] = 1 - sum(aqueous_composition.values())
    HTL_kwargs = dict(
        ID='HTL',
        ins=FeedstockCond.outs[0],
        outs=('gas','HTL_aqueous','biocrude','hydrochar'),
        T=280+273.15,
        P=12.4e6, # may lead to HXN error when HXN is included
        # P=101325, # setting P to ambient pressure not practical, but it has minimum effects on the results (several cents)
        tau=15/60,
        dw_yields=HTL_yields,
        gas_composition={'CO2': 1,},
        aqueous_composition=aqueous_composition,
        biocrude_composition={'HTLbiocrude': 1,},
        char_composition={'HTLchar': 1},
        internal_heat_exchanging=True,
        eff_T=60+273.15, # 140.7°F
        eff_P=30*_psi_to_Pa,
        )
    if decentralized_HTL is False:
        HTL_unit = u.CentralizedHTL
    else:
        HTL_unit = u.PilotHTL
        HTL_kwargs['N_unit'] = N_HTL
    HTL = HTL_unit(**HTL_kwargs)

    HTLgasScaler = u.Scaler(
        'HTLgasScaler', ins=HTL-0, outs='scaled_HTLgas',
        scaling_factor=N_HTL, reverse=False,
        )
    
    HTLcharScaler = u.Scaler(
        'HTLcharScaler', ins=HTL.outs[-1], outs='scaled_HTLchar',
        scaling_factor=N_HTL, reverse=False,
        )
    default_EO_voltage = 5
    default_ED_voltage = 30
    default_electrode_cost = 40000
    default_anion_exchange_membrane_cost = 170
    default_cation_exchange_membrane_cost = 190
    
   
    # Only need separate ECs for decentralized HTL, centralized upgrading
    if N_HTL != N_upgrading:
        HTL_EC = u.Electrochemical(
            'HTL_EC',
            ins=(HTL-1, 'HTL_EC_replacement_surrogate'),
            outs=('HTL_EC_gas', 'HTL_EC_H2', 'HTL_EC_N', 'HTL_EC_P', 'HTL_EC_K', 'HTLww_to_disposal'),
            include_PSA=generate_H2,
            EO_voltage=EC_config.get('EO_voltage', default_EO_voltage) if EC_config else default_EO_voltage,
            ED_voltage=EC_config.get('ED_voltage', default_ED_voltage) if EC_config else default_ED_voltage,
            electrode_cost=EC_config.get('electrode_cost', default_electrode_cost) if EC_config else default_electrode_cost,
            anion_exchange_membrane_cost=EC_config.get('anion_exchange_membrane_cost', default_anion_exchange_membrane_cost) if EC_config else default_anion_exchange_membrane_cost,
            cation_exchange_membrane_cost=EC_config.get('cation_exchange_membrane_cost', default_cation_exchange_membrane_cost) if EC_config else default_cation_exchange_membrane_cost,
        )
        HTL_EC.N_unit = N_HTL
        HTL_EC.skip = skip_EC
        
        HTL_ECgasScaler = u.Scaler(
            'HTL_ECgasScaler', ins=HTL_EC.outs[0], outs='scaled_HTLgas',
            scaling_factor=N_HTL, reverse=False,
            )
        
        HTL_ECH2Scaler = u.Scaler(
            'HTL_ECH2Scaler', ins=HTL_EC.outs[1], outs='scaled_HTLH2',
            scaling_factor=N_HTL, reverse=False,
            )
        
        HTL_ECNScaler = u.Scaler(
            'HTL_ECNScaler', ins=HTL_EC.outs[2], outs='scaled_HTLN',
            scaling_factor=N_HTL, reverse=False,
            )
        
        HTL_ECPScaler = u.Scaler(
            'HTL_ECPScaler', ins=HTL_EC.outs[3], outs='scaled_HTLP',
            scaling_factor=N_HTL, reverse=False,
            )
        
        HTL_ECKScaler = u.Scaler(
            'HTL_ECKScaler', ins=HTL_EC.outs[4], outs='scaled_HTLK',
            scaling_factor=N_HTL, reverse=False,
            )

        HTL_ECwwScaler = u.Scaler(
            'HTL_ECscaler', ins=HTL_EC.outs[5], outs='scaled_HTLww_to_disposal',
            scaling_factor=N_HTL, reverse=False,
            )
        
        streams_to_upgrading_EC_lst = []
        # Aggregate HTL gas once across N_HTL and recover its energy in CHP.
        # HTLchar remains in solids_to_disposal_lst below (inert surrogate).
        streams_to_CHP_lst = [HTLgasScaler-0]
        H2_streams = [HTL_ECH2Scaler-0]
        N_streams = [HTL_ECNScaler-0]
        P_streams = [HTL_ECPScaler-0]
        K_streams = [HTL_ECKScaler-0]
        liquids_to_disposal_lst = [HTL_ECwwScaler-0]
        solids_to_disposal_lst = [HTLcharScaler-0]
    else:
        streams_to_upgrading_EC_lst = [HTL-1]
        streams_to_CHP_lst = [HTLgasScaler-0, HTLcharScaler-0]
        H2_streams = []
        N_streams = []
        P_streams = []
        K_streams = []
        liquids_to_disposal_lst = []
        solids_to_disposal_lst = []
    
    # limit_internal_recovery_to_coldest_allowed(HTL, coldest_id='cooling_water')
    limit_internal_hx(HTL, coldest_id='chilled_water', cap_margin_K=2.0, cooler_margin_K=3.0)
    set_eff_hx_temperature(HTL, clamp_to='cooling_water')  # or 'chilled_water'

    BiocrudeTrans = u.Transportation(
        'BiocrudeTrans',
        ins=(HTL-2, 'biocrude_trans_surrogate'),
        outs=('transported_biocrude',),
        N_unit=N_HTL,
        transportation_unit_cost=0, # will be adjusted later
        transportation_distance=1,
        )
    BiocrudeScaler = u.Scaler(
        'BiocrudeScaler', ins=BiocrudeTrans-0, outs='scaled_biocrude',
        scaling_factor=N_HTL, reverse=False,
        )

    # crude_fracs = crude_fracs or [0.0339, 0.8104 + 0.1557]
    # oil_fracs = oil_fracs or [0.5316, 0.4684]
    
    # def cutoff_fracs_from_feed(feedstock_composition, HTL_yields):
    #     moisture = feedstock_composition['Water']
    #     # Convert wet basis lipid back to dry basis
    #     lipid_dry = feedstock_composition['Lipids'] / (1 - moisture)
    #     lipid_wt = 100 * lipid_dry    
    #     mass_wt = 100 * HTL_yields['biocrude']
                                                       
    #     a, b, c = -22.02, 0.33, 2.90
    #     biofuel_range = (a * (lipid_wt ** b) + c * mass_wt)/100

    #     # Clamp to valid range
    #     biofuel_range = max(0.01, min(0.95 - 0.05, biofuel_range))
        
    #     light_frac = 0.05
    #     mid_frac = biofuel_range
    #     heavy_frac = 1 - light_frac - mid_frac

    #     return [light_frac, mid_frac, heavy_frac]
    
    # cutoff_fracs = cutoff_fracs_from_feed(feedstock_composition, HTL_yields, dewatered=True)
    # cutoff_fracs = [0.01, 0.69, 0.30]
    if cutoff_fracs is None:
       cutoff_fracs = [0.01, 0.69, 0.30]
    cutoff_fracs = [float(i) for i in cutoff_fracs]
    if len(cutoff_fracs) != 3:
        raise ValueError(
        "cutoff_fracs must contain [light, medium, heavy]."
        )
    if not np.isclose(sum(cutoff_fracs), 1.0, atol=1e-8):
       raise ValueError(
        f"cutoff_fracs must sum to 1.0; received "
        f"{cutoff_fracs} with sum={sum(cutoff_fracs):.8f}."
        )
    if any(i < 0 or i > 1 for i in cutoff_fracs):
       raise ValueError(
        f"All cutoff fractions must be between 0 and 1: "
        f"{cutoff_fracs}"
       )
    print(
    "Biocrude boiling-point fractions: "
    f"light={cutoff_fracs[0]:.2f}, "
    f"medium={cutoff_fracs[1]:.2f}, "
    f"heavy={cutoff_fracs[2]:.2f}"
     )


    
    BiocrudeSplitter = u.BiocrudeSplitter(
        'BiocrudeSplitter', ins=BiocrudeScaler-0, outs='splitted_crude',
        biocrude_IDs=('HTLbiocrude'),
        cutoff_fracs= cutoff_fracs,
        # cutoff_fracs=[crude_fracs[0], crude_fracs[1]*oil_fracs[0], crude_fracs[1]*oil_fracs[1]],
        cutoff_Tbs=(150+273.15, 343+273.15,),
        **({"biocrude_ratios": biocrude_ratios} if biocrude_ratios is not None else {}),
        )
    
    CrudePump = qsu.Pump('CrudePump', init_with='Stream', 
                          ins=BiocrudeSplitter-0, outs='crude_to_dist',)
    
    # Separate water from organics (bp<150°C)
    CrudeLightDis = qsu.ShortcutColumn(
        'CrudeLightDis', ins=CrudePump-0,
        outs=('crude_light','crude_medium_heavy'),
        LHK= BiocrudeSplitter.keys[0],
        P=50*_psi_to_Pa,
        Lr=0.87,
        Hr=0.98,
        k=2, is_divided=True)
    
    CrudeLightFlash = qsu.Flash('CrudeLightFlash', ins=CrudeLightDis-0, T=298.15, P=101325,)
    streams_to_CHP_lst.append(CrudeLightFlash.outs[0])
    streams_to_upgrading_EC_lst.append(CrudeLightFlash.outs[1])
    
    # print("\n---- CrudeLightDis Bottom Output Composition ----")
    # print(CrudeLightDis.outs[1].show())
    
    # def get_dynamic_LHK(stream, Tb_threshold=600):
   
    #     cmps = stream.chemicals
    #     mol_comps = stream.mol
        
    #     # Filter out components that are present in stream
    #     present_IDs = [i.ID for i in cmps if mol_comps[cmps.index(i.ID)] > 0]
        
    #     if len(present_IDs) < 2:
    #        raise RuntimeError("Not enough volatile components to select LHK pair.")
        
      
    #     # Filter out components that are present in stream
    #     Tb_dict = {i.ID: i.Tb for i in cmps if i.ID in present_IDs}

    #     # Sort by boiling point
    #     sorted_cmps = sorted(Tb_dict.items(), key=lambda x: x[1])
    
    #     # Find light and heavy components around threshold
    #     light_keys = [k for k, Tb in sorted_cmps if Tb < Tb_threshold]
    #     heavy_keys = [k for k, Tb in sorted_cmps if Tb >= Tb_threshold]

    #     if not light_keys or not heavy_keys:
    #         raise RuntimeError("Failed to find both light and heavy keys for ShortcutColumn.")

    #     return (light_keys[-1], heavy_keys[0])
    
    # LHK_keys = get_dynamic_LHK(CrudeLightDis-1)
    # def select_valid_LHK(stream):
    #     comps = [(c.ID, c.Tb) for c in stream.chemicals
    #          if stream.imol[c.ID] > 1e-4 and c.Tb]
    #     comps = sorted(comps, key=lambda x: x[1])
    #     if len(comps) < 2:
    #        raise ValueError(f"Cannot determine valid LHK: {[c.ID for c in stream.chemicals if stream.imol[c.ID] > 0]}")
    #     return (comps[0][0], comps[-1][0])



    # Separate fuel from biobinder
    CrudeHeavyDis = qsu.ShortcutColumn(
        'CrudeHeavyDis', ins=CrudeLightDis-1,
        outs=('hot_biofuel','hot_biobinder'),
        LHK= ('4M-PHYNO','INDOLE'), #BiocrudeSplitter.keys[1]
        P=50*_psi_to_Pa,
        Lr=0.98, # 0.57, 0.65, 0.97
        Hr=0.89,
        # y_top=0.95,
        # x_bot=0.05,
        # product_specification_format='Composition',
        k=2,
        is_divided=True)
    
    target_fuel_share = cutoff_fracs[1] / (cutoff_fracs[1] + cutoff_fracs[2])
    print(
    f"Target CrudeHeavyDis top ratio: "
    f"{target_fuel_share:.6f}"
    )
    
    add_runtime_LHK_LrHr_spec(
    splitter=BiocrudeSplitter,
    col=CrudeHeavyDis,
    idx=1,
    fallback_LHK=("4M-PHYNO", "INDOLE"),
    target_ratio=target_fuel_share,
    tol=0.10,
    prefer=distillation_policy,
    Lr_grid=[.995,.99,.98,.95,.90,.85,.80,.70,.60],
    Hr_grid=[.99,.98,.95,.90,.85,.80,.70,.60],
    require_design=True,
    require_cost=True, max_purchase_cost=1e7, cost_band=0.0, cost_tiebreak="min_err",
      )
#     add_runtime_LHK_LrHr_spec(
#     splitter=BiocrudeSplitter,
#     col=CrudeHeavyDis,
#     idx=1,
#     fallback_LHK=("4M-PHYNO", "INDOLE"),
#     target_ratio=target_fuel_share,
#     tol=0.20,
#     prefer="min_err",
#     require_design=True,
# )

    
    # add_runtime_LHK_LrHr_spec(
    # splitter=BiocrudeSplitter,
    # col=CrudeHeavyDis,
    # idx=1,  # heavy split
    # fallback_LHK=("4M-PHYNO", "INDOLE"),
    # target_ratio= target_fuel_share,   
    # tol=0.20,
    # prefer="max_Hr_then_max_Lr"
    # )
    
    
         
    # target_light_frac = cutoff_fracs[1]   # fraction to distill as 'biofuel'

    # # Reasonable trial ranges
    # Lr_range = np.linspace(0.6, 1.0, 9)
    # Hr_range = np.linspace(0.8, 1.0, 9)

    # def optimize_CrudeHeavyDis():
    #     """Find and apply best Lr/Hr for CrudeHeavyDis to match predicted cutoff fraction."""
    #     try:
    #       print(f"\n[Optimization] Target biofuel fraction: {target_light_frac:.3f}")
    #       results_df, best_Lr, best_Hr, max_yield = find_Lr_Hr(
    #            CrudeHeavyDis,
    #            Lr_trial_range=Lr_range,
    #            Hr_trial_range=Hr_range,
    #           )
    #       if best_Lr and best_Hr:
    #             CrudeHeavyDis.Lr = best_Lr
    #             CrudeHeavyDis._Lr = best_Lr
    #             CrudeHeavyDis.Hr = best_Hr
    #             CrudeHeavyDis._Hr = best_Hr
    #             print(f"[Optimization] Applied optimal Lr={best_Lr:.3f}, Hr={best_Hr:.3f} "
    #                     f"→ Biofuel yield={max_yield:.3f}")
    #       else:
    #             print("[Optimization] No convergence found; keeping default Lr/Hr.")
    #     except Exception as e:
    #      print(f"[Optimization] Distillation optimization failed: {e}")
    
    # CrudeHeavyDis.check_LHK = False
    # # CrudeHeavyDis.add_specification(optimize_CrudeHeavyDis)
    # CrudeHeavyDis.run_after_specifications = True
    
    
    # ratio0 = oil_fracs[0]
    # lb, ub = round(ratio0,2)-0.20, round(ratio0,2)+0.20
    
    # def get_ratio():
    #     if CrudeHeavyDis.F_mass_out > 0:
    #         return CrudeHeavyDis.outs[0].F_mass/CrudeHeavyDis.F_mass_out
    #     return 0
    # def select_valid_LHK():
    #     try:
    #         feed = CrudeLightDis.outs[1]
    #         comps = [(c.ID, c.Tb) for c in feed.chemicals if feed.imol[c.ID] > 1e-4 and c.Tb]
    #         comps = sorted(comps, key=lambda x: x[1])
    #         for i in range(len(comps)-1):
    #             if comps[i+1][1] - comps[i][1] > 30:
    #                 CrudeHeavyDis._LHK = (comps[i][0], comps[i+1][0])
    #                 return
    #         CrudeHeavyDis._LHK = (comps[0][0], comps[-1][0])
    #     except Exception as e:
    #         print(f"[LHK update skipped] {e}")
    
    # def _pick_LHK_for_heavy():
    #     feed = CrudeLightDis.outs[1]
    #     chems = feed.chemicals
    #     # IDs present with a valid Tb and non-trace mol
    #     IDs = [ID for ID in chems.IDs
    #         if getattr(chems[ID], 'Tb', None)
    #         and feed.imol[ID] > 1e-6]
    #     if len(IDs) < 2:
    #           # nothing to do; keep whatever is set
    #         return

    #     IDs.sort(key=lambda ID: chems[ID].Tb)
    #     n = len(IDs)
    #     # start near the median and expand outwards until we find a pair that’s separable & present
    #     MIN_DT = 80.0  # K, minimum boiling point gap
    #     MIN_Z  = 0.03  # mol fraction of LK+HK in the feed
    #     idx = chems.index

    #     for off in range(0, n//2):
    #         iL = max(0, n//2 - 1 - off)
    #         iH = min(n-1, n//2 + off)
    #         LK, HK = IDs[iL], IDs[iH]
    #         dT = chems[HK].Tb - chems[LK].Tb
    #         zLK = feed.mol[idx(LK)] / feed.F_mol if feed.F_mol else 0.0
    #         zHK = feed.mol[idx(HK)] / feed.F_mol if feed.F_mol else 0.0
    #         if dT >= MIN_DT and (zLK + zHK) >= MIN_Z:
    #             CrudeHeavyDis._LHK = (LK, HK)
    #             # CrudeHeavyDis._y_top = 0.95  
    #             # CrudeHeavyDis._x_bot = 0.05
    #             return

    #     # Fallback if nothing satisfies the guards
    #     CrudeHeavyDis._LHK = ('4M-PHYNO', 'INDOLE')
    #     # CrudeHeavyDis._y_top = 0.95
    #     # CrudeHeavyDis._x_bot = 0.05

    # CrudeHeavyDis.add_specification(_pick_LHK_for_heavy)
    # CrudeHeavyDis.run_after_specifications = True

        # feed= CrudeLightDis.outs[1]
        # comps = [(c.ID, c.Tb) for c in feed.chemicals
        #       if feed.imol[c.ID] > 1e-4 and c.Tb]
        # comps = sorted(comps, key=lambda x: x[1])
        # if len(comps) < 2:
        #     raise ValueError(f"Cannot determine valid LHK: {[c.ID for c in feed.chemicals if feed.imol[c.ID] > 0]}")
        # CrudeHeavyDis.LHK = (comps[0][0], comps[-1][0])

    # CrudeHeavyDis.add_specification(select_valid_LHK)
    # CrudeHeavyDis.run_after_specifications = True
    
    # # Simulation may converge at multiple points, filter out unsuitable ones
    # def screen_results():
    #     n = 0
    #     status = False
    #     while (status is False) and (n<20):
    #         try:
    #             CrudeHeavyDis._run()
    #             ratio = get_ratio()
    #             # assert(lb<=ratio<=ub)
    #             # Log it instead of enforcing
    #             print(f"[INFO] Actual biofuel ratio: {ratio:.3f}, target: {ratio0:.3f}")
    #             CrudeHeavyDis._design()
    #             CrudeHeavyDis._cost()
    #             assert(all([v>0 for v in CrudeHeavyDis.baseline_purchase_costs.values()]))
    #             status = True
    #         except:
    #             n += 1
    #             status = False
    #     if n >= 20:
    #         raise RuntimeError(f'No suitable solution for `CrudeHeavyDis` within {n} simulation.')
    # CrudeHeavyDis.add_specification(screen_results)
    # CrudeHeavyDis.run_after_specifications = True

    # import numpy as np
    # from exposan.saf.utils import find_Lr_Hr
    # oil_fracs = [0.5316, 0.4684]
    # Lr_range = np.arange(0.5, 1, 0.01)
    # Hr_range = [0.89]
    # # Hr_range = np.arange(0.85, 1, 0.05)
    # results = find_Lr_Hr(CrudeHeavyDis, Lr_trial_range=Lr_range, Hr_trial_range=Hr_range)
    # results = find_Lr_Hr(CrudeHeavyDis, target_light_frac=oil_fracs[0], Lr_trial_range=Lr_range, Hr_trial_range=Hr_range)
    # # results_df, Lr, Hr = results

    BiofuelFlash = qsu.Flash('BiofuelFlash', ins=CrudeHeavyDis-0, outs=('', 'cooled_biofuel',),
                              T=298.15, P=101325)
    streams_to_upgrading_EC_lst.append(BiofuelFlash.outs[0])
    
    if heavy_route == 'chp':
        streams_to_CHP_lst.append(CrudeHeavyDis.outs[1])
    binder_feed = CrudeHeavyDis.outs[1] if heavy_route == 'binder' else qs.WasteStream('empty_binder_feed')
    BiobinderHX = qsu.HXutility('BiobinderHX', ins=binder_feed, outs=('cooled_biobinder',),
                                T=298.15)
    
    UpgradingECmixer = qsu.Mixer('UpgradingECmixer', ins=streams_to_upgrading_EC_lst, outs='ww_to_upgrading_EC',)
    Upgrading_EC = u.Electrochemical(
        'Upgrading_EC',
        ins=(UpgradingECmixer-0, 'Upgrading_EC_replacement_surrogate'),
        outs=('Upgrading_EC_gas', 'Upgrading_EC_H2', 'Upgrading_EC_N', 'Upgrading_EC_P', 'Upgrading_EC_K', 'ECww_to_disposal'),
        include_PSA=generate_H2,
        EO_voltage=EC_config.get('EO_voltage', default_EO_voltage) if EC_config else default_EO_voltage,
        ED_voltage=EC_config.get('ED_voltage', default_ED_voltage) if EC_config else default_ED_voltage,
        electrode_cost=EC_config.get('electrode_cost', default_electrode_cost) if EC_config else default_electrode_cost,
        anion_exchange_membrane_cost=EC_config.get('anion_exchange_membrane_cost', default_anion_exchange_membrane_cost) if EC_config else default_anion_exchange_membrane_cost,
        cation_exchange_membrane_cost=EC_config.get('cation_exchange_membrane_cost', default_cation_exchange_membrane_cost) if EC_config else default_cation_exchange_membrane_cost,
        )
    Upgrading_EC.N_unit = N_upgrading
    Upgrading_EC.skip = skip_EC
    H2_streams.append(Upgrading_EC-1)
    N_streams.append(Upgrading_EC-2)
    P_streams.append(Upgrading_EC-3)
    K_streams.append(Upgrading_EC-4)
    
    liquids_to_disposal_lst.append(Upgrading_EC.outs[-1])
    
    ww_to_disposal = qs.WasteStream('ww_to_disposal')
    WWdisposalMixer = qsu.Mixer('WWdisposalMixer', ins=liquids_to_disposal_lst, outs=ww_to_disposal)
    @WWdisposalMixer.add_specification        
    def adjust_prices():
        FeedstockTrans._run()        
        # Centralized HTL and upgrading, transport feedstock
        if decentralized_HTL is False:
            # PNNL-32731 pp.32-34: 78 km truck haul, 50 USD/dry tonne;
            # common 2020 tariff, charged to the plant separately from tipping.
            # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-32731.pdf
            dw_price = feedstock_transport_usd_dry_t_km/1000
            factor = 1 - FeedstockTrans.ins[0].imass['Water']/FeedstockTrans.ins[0].F_mass
            FeedstockTrans.transportation_distance = feedstock_transport_distance_km
            FeedstockTrans.transportation_unit_cost = dw_price * factor
            BiocrudeTrans.transportation_unit_cost = 0
        # Decentralized HTL, centralized upgrading, transport biocrude
        elif decentralized_upgrading is False:
            FeedstockTrans.transportation_unit_cost = 0
            GGE_price = price_dct['trans_biocrude'] # $/GGE
            # PNNL-32731 biocrude tariff: USD/GGE over 100 miles. Convert
            # MJ/kg to GGE/kg because the SAF surrogate price is USD/kg.
            # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-32731.pdf
            mass = BiocrudeTrans.ins[0].F_mass
            factor = BiocrudeTrans.ins[0].HHV/1e3/mass/_HHV_per_GGE if mass else 0.
            BiocrudeTrans.transportation_unit_cost = GGE_price * factor
        # Decentralized HTL and upgrading, no transportation needed
        else:
            FeedstockTrans.transportation_unit_cost = BiocrudeTrans.transportation_unit_cost = 0
        
        # Wastewater
        WWdisposalMixer._run()
        COD_mass_content = ww_to_disposal.COD*ww_to_disposal.F_vol/1e3 # mg/L*m3/hr to kg/hr
        factor = COD_mass_content/ww_to_disposal.F_mass
        ww_to_disposal.price = price_dct['COD']*factor
    
    # dilution_ratio = 20  # 1:20 ratio
    # dilution_water = qs.WasteStream('dilution_water', phase='l', T=298.15, P=101325)
    # hydroponic_water= qs.WasteStream('hydroponic_water')
    # DilutionTank = qsu.MixTank(
    #     'DilutionTank',
    #     ins=liquids_to_disposal_lst,
    #     tau=24,  #hours
    #     outs='hydroponic_water'
    # )

    # def adjust_prices_and_water_flow():
    #     FeedstockTrans._run()        
    #     # Centralized HTL and upgrading, transport feedstock
    #     if decentralized_HTL is False:
    #         dw_price = price_dct['trans_feedstock'] # $/dry mass
    #         factor = 1 - FeedstockTrans.ins[0].imass['Water']/FeedstockTrans.ins[0].F_mass
    #         FeedstockTrans.transportation_unit_cost = dw_price * factor
    #         BiocrudeTrans.transportation_unit_cost = 0
    #     # Decentralized HTL, centralized upgrading, transport biocrude
    #     elif decentralized_upgrading is False:
    #         FeedstockTrans.transportation_unit_cost = 0
    #         GGE_price = price_dct['trans_biocrude'] # $/GGE
    #         # 1e3 to convert from kJ/hr to MJ/hr, 264.172 is m3/hr to gal/hr
    #         factor = BiocrudeTrans.ins[0].HHV/1e3/(BiocrudeTrans.ins[0].F_vol*264.172)/_HHV_per_GGE
    #         BiocrudeTrans.transportation_unit_cost = GGE_price * factor
    #     # Decentralized HTL and upgrading, no transportation needed
    #     else:
    #         FeedstockTrans.transportation_unit_cost = BiocrudeTrans.transportation_unit_cost = 0
        
    #     #DilutionWater
    #     total_ap = DilutionTank.ins[0].F_vol
    #     required_water = total_ap * dilution_ratio
    #     # print(f"Total aqueous phase flow: {total_ap} m³/hr")
    #     # print(f"Required dilution water: {required_water} m³/hr")
    #     dilution_water.empty()
    #     dilution_water.imol['H2O'] = required_water * 55.46
    #     DilutionTank._run
    
    # DilutionTank.add_specification(adjust_prices_and_water_flow)
    
    # 3-day storage time as in the SAF module
    biofuel = qs.WasteStream('biofuel', price=price_dct['diesel'])
    BiofuelStorage = qsu.StorageTank(
        'BiofuelStorage',
        BiofuelFlash-1, outs=biofuel,
        tau=24*3, vessel_material='Stainless steel',
        include_construction=False,
        )
    def adjust_biofuel_price():
        BiofuelStorage._run()
        GGE = biofuel.HHV/1e3/_HHV_per_GGE # MJ/gal
        GGE_per_kg = GGE/biofuel.F_mass
        biofuel.price = price_dct['diesel'] * GGE_per_kg
    BiofuelStorage.add_specification(adjust_biofuel_price)
    price_dct['biobinder'] = 0.10
    biobinder = qs.WasteStream('biobinder', price=price_dct['biobinder'])
    BiobinderStorage = qsu.StorageTank(
        'BiobinderStorage', BiobinderHX-0, outs=biobinder,
        tau=24*3, vessel_material='Stainless steel',
        include_construction=False,
        )
    
    # Other co-products

    # price_dct['H2'] = 6.65 # 2020$, https://www.energy.gov/sites/default/files/2024-12/hydrogen-shot-water-electrolysis-technology-assessment.pdf    
    recovered_H2 = qs.WasteStream('recovered_H2', price=price_dct['H2'])
    H2mixer = qsu.Mixer('H2mixer', ins=H2_streams, outs=recovered_H2)

    recovered_N = qs.WasteStream('recovered_N', price=price_dct['N'])
    Nmixer = qsu.Mixer('Nmixer', ins=N_streams, outs=recovered_N)

    recovered_P = qs.WasteStream('recovered_P', price=price_dct['P'])
    Pmixer = qsu.Mixer('Pmixer', ins=P_streams, outs=recovered_P)
    
    recovered_K = qs.WasteStream('recovered_K', price=price_dct['K'])
    Kmixer = qsu.Mixer('Kmixer', ins=K_streams, outs=recovered_K)

    natural_gas = qs.WasteStream('natural_gas', CH4=1, price=price_dct['natural_gas'])
    
    CHPmixer = qsu.Mixer('CHPmixer', ins=streams_to_CHP_lst,)
    CHP = qsu.CombinedHeatPower('CHP', 
                                ins=(CHPmixer-0, natural_gas, 'air'),
                                outs=('gas_emissions', 'CHP_solids_to_disposal'),
                                init_with='WasteStream',
                                supplement_power_utility=False)
    CHP.outs[1].price = 0
    solids_to_disposal_lst.append(CHP.outs[-1])
    
    solids_to_disposal = qs.WasteStream('solids_to_disposal', price=price_dct['solids'])
    SolidsDisposalMixer = qsu.Mixer('SolidsDisposalMixer',
                                    ins=solids_to_disposal_lst,
                                    outs=solids_to_disposal)
    
    # Potentially recycle the water from aqueous filtration (will be ins[2])
    # Can ignore this if the feedstock moisture if close to desired range
    PWC = u.ProcessWaterCenter(
        'ProcessWaterCenter',
        process_water_streams=scaled_process_water,
        process_water_price=price_dct['process_water']
        )
    PWC.register_alias('PWC')
    @PWC.add_specification
    def run_scalers():
        FeedstockScaler._run()
        ProcessWaterScaler._run()
        PWC._run()

    binder_tea_kwargs = dict(tea_kwargs)
    binder_tea_kwargs.update(tea_overrides or {})
    binder_tea_kwargs.setdefault('operating_days',DEFAULT_OPERATING_DAYS)
    sys = qs.System.from_units(
        'sys',
    units=list(flowsheet.unit),
    operating_hours=24 * binder_tea_kwargs['operating_days'],
      )

    for unit in sys.units: unit.include_construction = False
    
    # gwp_dict = {
    #       'feedstock': 0,
    #       'landfill': 400/1e3, # nearly 400 kg CO2e/tonne, Nordahl et al., 2020
    #       'composting': -41/1e3, # -41 kg CO2e/tonne, Nordahl et al., 2020
    #       'anaerobic_digestion': (-36-2)/2, # -36 to -2 kg CO2e/tonne, Nordahl et al., 2020
    #       'trans_feedstock': 0.011856, # 78 km, https://ecoquery.ecoinvent.org/3.10/cutoff/dataset/9393/impact_assessment, Snowden-Swan PNNL 32731
    #       'trans_biocrude': 0.024472, # 100 miles,https://ecoquery.ecoinvent.org/3.10/cutoff/dataset/9393/impact_assessment, Snowden-Swan PNNL 32731
    #       'H2': -9.3368, # Compressed gaseous H2 produced from NA NG for SAF Prodcution, GREET 2024
    #       'natural_gas': 0.3674+(44/16), # NA NG from Shale and Conventional Recovery, include combustion, GREET 2024
    #       'process_water': 0,
    #       'electricity': 0.3855 , # kg CO2e/kWh, Non-distributed U.S. Mix, GREET 2024
    #       'steam': 85.4330/1e3, # g CO2e/MJ, Mix: Natural Gas and Still Gas, GREET 2024
    #       'cooling_water': 0.068359242, # https://ecoquery.ecoinvent.org/3.10/cutoff/dataset/14408/impact_assessment
    #       'chilled_water': 0.068359242, # https://ecoquery.ecoinvent.org/3.10/cutoff/dataset/14408/impact_assessment
    #       'cooling': 0.066033, # kg CO2e/MJ, Feng et al., 2024
    #       'diesel': -0.6456 , # kg CO2e/kg, Conventional Diesel from Crude Oil for US Refineries, GREET 2024
    #       'N': -3.5022, # kg CO2e/kg N, Mix: Nitrogen Average, GREET 2024
    #       'P': -1.1506*(98/31), # H3PO4, Production of Phosphoric Acid, GREET 2024
    #       'K': -1.6145*(56/39), # KOH, Production, GREET 2024
    #       'COD': 1.7, # Li et al., 2023
    #       'wastewater': 0.2629/1e3, # kg CO2e/m3, Industrial Wastewater Treatment, GREET 2024
    #       'ethylene': 1.0159 #US Average Production, GREET 2024
    #       }
    
    price_dct['electricity'] = 0.074 #2020$, https://www.energy.gov/sites/default/files/2024-12/hydrogen-shot-water-electrolysis-technology-assessment.pdf
    price_dct['natural_gas'] = 0.14  # $/kg, 2020$, https://www.eia.gov/dnav/ng/hist/n3035us3m.htm 
    qs.PowerUtility.price = EC_config.get('electricity_price', price_dct['electricity']) if EC_config else price_dct['electricity']
    electricity_GHG = EC_config.get('electricity_GHG', gwp_dict['electricity']) if EC_config else gwp_dict['electricity']

    tea = create_tea(sys, cls=BiobinderTEA, **binder_tea_kwargs)
    land_factor = 115000/24 #115000 gal/day, PNNL 32731
    tea.land = lambda: 90000+(tea.system.flowsheet.unit.BiocrudeScaler.outs[0].F_vol*264.172)/land_factor*4.692*1e6 # 6% of 78.2M$, PNNL 32731

# Load impact indicators and items
    # clear_lca_registries()
    # qs.ImpactIndicator.load_from_file(os.path.join(data_path, 'impact_indicators.csv'))
    # qs.ImpactItem.load_from_file(os.path.join(data_path, 'impact_items.xlsx'))
    # print("Loaded Impact Items:")
   
    GWP = qs.ImpactIndicator('GWP',
                              alias='GlobalWarmingPotential',
                              method='Ecoinvent',
                              category='environmental impact',
                              unit='kg CO2-eq',)
           
    feedstock_item = qs.StreamImpactItem(
        ID='feedstock_item',
        linked_stream=scaled_feedstock,
        GWP=-gwp_dict['landfill'],
        )
    trans_feedstock_item = qs.StreamImpactItem(
        ID='feedstock_trans_surrogate_item',
        linked_stream=FeedstockTrans.ins[1],
        GWP=gwp_dict['trans_feedstock'],
        )
    process_water_item = qs.StreamImpactItem(
        ID='scaled_process_water_item',
        linked_stream=ProcessWaterScaler.ins[0],
        GWP=gwp_dict['process_water'],
        )
    trans_biocrude_item=qs.StreamImpactItem(
        ID='biocrude_trans_surrogate_item',
        linked_stream=BiocrudeTrans.ins[1],
        GWP=gwp_dict['trans_biocrude'],
        )
    natural_gas_item = qs.StreamImpactItem(
        ID='natural_gas_item',
        linked_stream=natural_gas,
        GWP=gwp_dict['natural_gas'],
        )
    ww_to_disposal_item = qs.StreamImpactItem(
        ID='ww_to_disposal_item',
        linked_stream=ww_to_disposal,
        GWP=gwp_dict['wastewater'], 
        )
    # hydroponic_water_item = qs.StreamImpactItem(
    #     ID='hydroponic_water',
    #     linked_stream=hydroponic_water,
    #     GWP=gwp_dict['process_water'], 
    #     )
    solids_to_disposal_item = qs.StreamImpactItem(
        ID='solids_to_disposal_item',
        linked_stream=solids_to_disposal,
        GWP=gwp_dict['trans_feedstock'],
        )
    recovered_N_item = qs.StreamImpactItem(
        ID='recovered_N_item',
        linked_stream=recovered_N,
        GWP=gwp_dict['N'],
        )
    recovered_P_item = qs.StreamImpactItem(
        ID='recovered_P_item',
        linked_stream=recovered_P,
        GWP=gwp_dict['P'],
        )
    recovered_K_item = qs.StreamImpactItem(
        ID='recovered_K_item',
        linked_stream=recovered_K,
        GWP=gwp_dict['K'],
        )
    recovered_H2_item = qs.StreamImpactItem(
        ID='recovered_H2_item',
        linked_stream=recovered_H2,
        GWP=gwp_dict['H2'],
        )
    biofuel_item = qs.StreamImpactItem(
        ID='biofuel_item',
        linked_stream=biofuel,
        GWP=gwp_dict['diesel'],
        )
    e_item = qs.ImpactItem(
        ID='e_item',
        GWP=electricity_GHG,
        )
    steam_item = qs.ImpactItem(
        ID='steam_item',
        GWP=gwp_dict['steam'],
        )
    cooling_item = qs.ImpactItem(
        ID='cooling_item',
        GWP=gwp_dict['cooling'],
        )
    # LCA adjustment based on system configuration
    fake_stream= qs.SanStream('Nothing', price=0)
    nothing_item = qs.StreamImpactItem(
        ID='nothing_item',
        linked_stream=fake_stream,
        GWP=0,
        )
    if decentralized_HTL is False:
    # Centralized HTL, Centralized upgrading
        trans_feedstock_item.linked_stream = FeedstockTrans.ins[1]  # feedstock transportation stream
        trans_biocrude_item.linked_stream = fake_stream             # No biocrude transportation
    elif decentralized_upgrading is False:
    # Decentralized HTL, centralized upgrading
        trans_feedstock_item.linked_stream = fake_stream            # No feedstock transportation
        trans_biocrude_item.linked_stream = BiocrudeTrans.ins[1]    #biocrude tranportation stream
    else:
    # Fully decentralized (no transportation needed)
        trans_feedstock_item.linked_stream = fake_stream            # No feedstock transportation
        trans_biocrude_item.linked_stream = fake_stream             # No biocrude transportation
          
    # def update_cooling_impacts():
    #     # cooling_duties = {}
    #     # total_cooling_duty = sys.get_cooling_duty()
    #     # for unit in sys.units:
    #     #     for utility in unit.heat_utilities:
    #     #         if utility.agent and utility.agent.ID in gwp_dict:
    #     #             agent_id = utility.agent.ID
    #     #             duty = utility.duty
    #     #             cooling_duties[agent_id] = cooling_duties.get(agent_id, 0) + duty
    #     #             total_cooling_duty += duty
    
    #     # if total_cooling_duty == 0:
    #     #     raise ValueError("Total cooling duty is zero; no cooling agents are contributing.")
    
    #     # # Calculate weighted GWP
    #     # weighted_gwp = sum(
    #     #     (cooling_duties[agent] / total_cooling_duty) * gwp_dict[agent]
    #     #     for agent in cooling_duties
    #     # )

    #     cooling_item.CFs['GWP'] = gwp_dict['cooling'] # weighted_gwp
    #     return sys.get_cooling_duty() / 1000 * lifetime
        
    lifetime = tea_kwargs['duration'][1] - tea_kwargs['duration'][0]
    lca = qs.LCA(
        system=sys,
        lifetime=lifetime,
        simulate_system=False,
        uptime_ratio=sys.operating_hours / (365 * 24),
        e_item=lambda: (sys.get_electricity_consumption() - sys.get_electricity_production()) * lifetime,
        steam_item=lambda: sys.get_heating_duty() / 1000 * lifetime,
        cooling_item=lambda: sys.get_cooling_duty() / 1000 * lifetime, # this function will run during LCA
        )

    return sys

def get_EBITDA(tea):
    """
    Return EBITDA [USD/yr] for a BioSTEAM/QSDsan TEA object.
    """
    return tea.sales - tea.AOC


def get_EBITDA_margin(tea):
    sales = tea.sales
    return get_EBITDA(tea) / sales if sales else np.nan


def get_EBITDA_over_TCI(tea):
    TCI = tea.TCI
    return get_EBITDA(tea) / TCI if TCI else np.nan

def simulate_and_print(sys, save_report=False):
    sys.simulate()
    tea = sys.TEA
    lca = sys.LCA
    biobinder = sys.flowsheet.stream.biobinder
    scaled_feedstock=sys.flowsheet.stream.scaled_feedstock


    #https://idot.illinois.gov/doing-business/procurements/construction-services/transportation-bulletin/price-indices.html
    #bitumnous, IL
    # price_dct['biobinder'] = 0.67
    biobinder.price = MSP = tea.solve_price(biobinder)
    # biobinder.price = 0.10
    # IRR= tea.solve_IRR()
    print(f'Minimum selling price of the biobinder is ${MSP:.2f}/kg.')
    # print(f'Internal rate of return of the system is {IRR * 100:.2f}%')
    
    capex_per_ton= tea.FCI/(scaled_feedstock.F_mass * sys.operating_hours/1000)
    opex_per_ton = abs(tea.AOC)/(scaled_feedstock.F_mass * sys.operating_hours/1000)
    EBITDA = get_EBITDA(tea)
    EBITDA_margin = get_EBITDA_margin(tea)
    EBITDA_over_TCI = get_EBITDA_over_TCI(tea) 
    print(f"OPEX intensity: ${opex_per_ton:.2f} per ton-feed")
    print(f"CAPEX intensity: ${capex_per_ton:.2f} per ton-feed")
    print(f"EBITDA: ${EBITDA/1e6:.2f} million/yr")
    print(f"EBITDA margin: {EBITDA_margin:.2%}")
    print(f"EBITDA / TCI: {EBITDA_over_TCI:.2%}")
        
    all_impacts = lca.get_allocated_impacts(streams=(biobinder,), operation_only=True, annual=True)
    GWP = all_impacts['GWP']/(biobinder.F_mass*lca.system.operating_hours)
    print(f'Global warming potential of the biobinder is {GWP:.4f} kg CO2e/kg.')
    
    if save_report:
        # Use `results_path` and the `join` func can make sure the path works for all users
        sys.save_report(file=os.path.join(results_path, f'{sys.ID}.xlsx'))

if __name__ == '__main__':
    
    EC_future_config = {
        'EO_voltage': 2.5, # originally 5, Ref [5] at 2.5 V
        'ED_voltage': 2.5, # originally 30
        'electrode_cost': 225, # originally 40,000, Ref [5] high-end is 1,000, target is $225/m2
        'anion_exchange_membrane_cost': 0,
        'cation_exchange_membrane_cost': 0,
        'electricity_price': 0.03,
        'electricity_GHG': 0,
        }
        
    config_kwargs = dict(
        flowsheet=None, 
        central_dry_flowrate=None,
        pilot_dry_flowrate=None,
        EC_config=None
        )

    # What to do with HTL-AP
    config_kwargs.update(dict(skip_EC=True, generate_H2=False, EC_config=None)) # no EC
    # config_kwargs.update(dict(skip_EC=False, generate_H2=False, EC_config=None)) # EC, recover nutrients only
    # config_kwargs.update(dict(skip_EC=False, generate_H2=True, EC_config=None)) # EC, recover nutrients and generate H2
    # config_kwargs.update(dict(skip_EC=False, generate_H2=True, EC_config=EC_future_config)) # EC, recovery nutrients, generate H2, optimistic assumptions
    
    # Decentralized vs. centralized configuration
    # config_kwargs.update(dict(decentralized_HTL=False, decentralized_upgrading=False)) # CHCU
    config_kwargs.update(dict(decentralized_HTL=True, decentralized_upgrading=False)) # DHCU
    
    # Distillation column cost calculation doesn't scale down well, so the cost is very high now.
    # But maybe don't need to do the DHDU scenario, if DHCU isn't too different from CHCU
    # However, maybe the elimination of transportation completely will make a difference
    # config_kwargs.update(dict(decentralized_HTL=True, decentralized_upgrading=True)) # DHDU
    
    sys = create_system(**config_kwargs)
    dct = globals()
    dct.update(sys.flowsheet.to_dict())
    tea = sys.TEA
    lca = sys.LCA
    
    simulate_and_print(sys)
    CrudeHeavyDis = sys.flowsheet.unit.CrudeHeavyDis
    print("Used Lr, Hr, LHK:", CrudeHeavyDis.Lr, CrudeHeavyDis.Hr, CrudeHeavyDis.LHK)
    # sweep_tipping_fee(sys,  price_dct, factor=SnowdenSwan_factor)



