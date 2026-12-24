# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Shared flat GWP factors and QSDsan/program boundary cases.

Reviewed factors use GREET 2026 v1, simulation year 2026, AR6/GWP-100.
Ecoinvent 3.11 material factors retain IPCC 2021 GWP100 excluding biogenic CO2.
IPA metal factors retain the reported AR6 fossil GWP100 and allocation basis.
Literature transport factors retain their stated reference cases and GWP horizons.
Supply factors follow the listed delivery or factory-gate boundary. Stream and
utility linkage sets purchase/displacement signs and biogenic-carbon accounting.
None marks a pending factor. Ecoinvent fallback: 3.11 cutoff.
Original biobinder/SAF reference dictionaries preserve their source values.
"""
from math import isfinite

GREET_VERSION = 'R&D GREET 2026'
ECOINVENT_VERSION = '3.11 cutoff'
GWP_METHOD = 'AR6/GWP-100'  # GREET 2026 v1

# GREET 2026 v1, AR6/GWP-100, simulation year 2026
# Supply CFs apply to purchased makeup; regeneration uses its own material/utility inventory.
# Energy conversions: 1 kWh = 3.6e6 J; 1 MJ = 1e6 J; 1 m3 water = 1000 kg.
gwp_dict = {

    # Waste inputs and counterfactuals
    'feedstock': 0, # kg CO2e/kg wet waste, waste-generation cutoff
    'avoided_landfill': -0.4, # Calculation: -400/1e3; kg CO2e/kg wet waste, avoided landfill, 400 kg CO2e/tonne; Nordahl et al., 2020; https://doi.org/10.1021/acs.est.0c00364
    'avoided_composting': -0.041, # Calculation: -41/1e3; kg CO2e/kg wet waste, net composting scenario, -41 kg CO2e/tonne; Nordahl et al., 2020; https://doi.org/10.1021/acs.est.0c00364
    'avoided_AD_RNG_diesel': -0.036, # Calculation: -36/1e3; kg CO2e/kg wet waste, dry AD + digestate composting/land application + RNG replacing diesel; -36/1000; Nordahl et al., 2020; https://doi.org/10.1021/acs.est.0c00364
    'avoided_AD_RNG_pipeline': -0.002, # Calculation: -2/1e3; kg CO2e/kg wet waste, dry AD + digestate composting/land application + pipeline RNG replacing NG; -2/1000; Nordahl et al., 2020; https://doi.org/10.1021/acs.est.0c00364

    # Transport
    # Common truck: diesel Heavy Heavy-Duty Truck, 22.679625-t payload, loaded delivery + empty return.
    # CF = 0.012287654770229391 fuel supply + 0.06489244039782473 tailpipe, kg CO2e/tonne-km.
    # Biocrude CF = common CF x 22.679625/20.865273834039424; GREET cargo payload.
    # Transport GWP = wet cargo_kg/1000 x one-way distance_km x CF; GREET 2026, AR6/GWP-100.
    'trans_feedstock': 0.0771800951680541, # kg CO2e/tonne-km, common wet-feed line-haul, GREET 2026 transport mode "Heavy Heavy-Duty Truck", fuel "Conventional Diesel"
    'trans_biocrude': 0.08389133206678391, # kg CO2e/tonne-km, biocrude haul, 20.865-t payload, GREET 2026 transport mode "Heavy Heavy-Duty Truck", fuel "Conventional Diesel"
    'trans_residue': 0.0771800951680541, # kg CO2e/tonne-km, common residual line-haul, GREET 2026 transport mode "Heavy Heavy-Duty Truck", fuel "Conventional Diesel"
    'trans_product': 0.0771800951680541, # kg CO2e/tonne-km, common product line-haul, GREET 2026 transport mode "Heavy Heavy-Duty Truck", fuel "Conventional Diesel"
    'trans_hydrogen_liquid': 1.0356186537288898, # kg CO2e/tonne-km, LH2 truck, 4000-kg payload; 0.1 x 1000/(60 x 1.609344); Argonne 2016, slides 20-21; https://www.energy.gov/documents/fctoawsmwkshp6elgowainypdf#page=20
    'trans_hydrogen_gas': 7.2493305761022295, # kg CO2e/tonne-km, GH2 tube trailer, 250 bar, 550-kg payload; 0.7 x 1000/(60 x 1.609344); Argonne 2016; https://www.energy.gov/documents/fctoawsmwkshp6elgowainypdf#page=20
    'trans_rng_pipeline': 0.00000751859142607174, # kg CO2e/(MJ-km), transmission compression/storage + leakage, GWP20; 1.21/1000/(100 x 1.609344); Bhatt et al., 2026; https://doi.org/10.1021/acsomega.5c09259
    'trans_CO2_pipeline_leakage': 0.0000007207905829953073, # kg CO2e/(kg CO2-km), NETL reference 10,000 short tons/day; 1.16e-4/(100 x 1.609344), pipeline leakage component; https://www.netl.doe.gov/projects/files/DF_Stage3_O_CO2_Pipeline_2012.02.pdf#page=3
    # Combined CO2 CF = holding loss + distance_km x pipeline leak_CF + transport/storage energy_CF + geological loss over the assessment horizon.

    # Utilities and water
    'electricity': 0.40108653359289304, # Calculation: 1.1141292599802585e-7 * 3.6e6; kg CO2e/kWh, Distributed U.S. Mix, grid delivery included, GREET 2026 database: "Distributed - U.S. Mix"; output "Electricity"
    'electricity_displaced': 0.40108653359289304, # Calculation: 1.1141292599802585e-7 * 3.6e6; kg CO2e/kWh, U.S. average delivered-grid displacement benchmark, GREET 2026 database: "Distributed - U.S. Mix"; output "Electricity"
    'steam': 0.08134137737186148, # Calculation: 8.134137737186148e-8 * 1e6; kg CO2e/MJ, Natural Gas and Still Gas steam supply, boiler combustion included, GREET 2026 database: "Natural Gas and Still Gas"; output "Steam"
    'heat_displaced': 0.08134137737186148, # Calculation: 8.134137737186148e-8 * 1e6; kg CO2e/MJ, displaced NG/still-gas steam supply benchmark, GREET 2026 database: "Natural Gas and Still Gas"; output "Steam"
    'cooling': 0.066033, # kg CO2e/MJ heat removed, cooling service; Feng et al., 2024; https://github.com/QSD-Group/EXPOsan/blob/main/exposan/saf/_process_settings.py
    'cooling_water': 0.068359242, # cooling-water supply proxy, ecoinvent 3.10 cutoff, dataset 14408; https://ecoquery.ecoinvent.org/3.10/cutoff/dataset/14408/impact_assessment
    'chilled_water': 0.068359242, # cooling-water supply proxy, ecoinvent 3.10 cutoff, dataset 14408; https://ecoquery.ecoinvent.org/3.10/cutoff/dataset/14408/impact_assessment
    'process_water': 0, # kg CO2e/kg water, process-water supply cutoff assumption

    # Fossil fuels and purchased hydrogen
    'natural_gas_supply': 0.47020400424785624, # kg CO2e/kg NG, North American stationary supply, storage + transmission/distribution, upstream, GREET 2026 database: "NA NG from Shale and Conventional Recovery as Stationary Fuels"; output "Natural Gas"
    'methane_combustion_CO2': 2.7433068412030543, # Calculation: 44.0095/16.0425; kg CO2e/kg CH4, complete-combustion CO2 = MW_CO2/MW_CH4; https://webbook.nist.gov/cgi/cbook.cgi?ID=C74828&Units=SI
    'natural_gas': 3.1174, # Calculation: 0.3674+(44/16); kg CO2e/kg NG, legacy supply 0.3674 + methane-combustion CO2 (44/16); GREET 2024, "NA NG from Shale and Conventional Recovery"
    'diesel_supply': 0.6324924118963612, # kg CO2e/kg diesel, conventional U.S. refinery supply, upstream, GREET 2026 database: "Conventional Diesel from Crude Oil for US Refineries"; output "Conventional Diesel"
    # GREET 2026 "Conventional Diesel from Crude Oil for US Refineries", output "Conventional Diesel": supply = 0.5291639543529714 kg CO2e/L.
    # Conversion "Farming Tractor - Diesel For Non Road Engines"; Flow "Conventional Diesel": density 0.836632889818256 kg/L; carbon 0.865 kg C/kg; LHV 35.8011048736776 MJ/L.
    # Flow "Conventional Diesel" -> "Elemental Composition: [carbon]"; complete-oxidation CO2 = density * carbon * 44/12; CH4 = 5.971247857973899e-7 kg/MJ; N2O = 8.719917506882518e-7 kg/MJ.
    # Conversion "Farming Tractor - Diesel For Non Road Engines" -> "Emission Factor: [CH4]" / "Emission Factor: [N2O]" -> "amount" (kg/J).
    # Total = 0.5291639543529714 + 0.836632889818256*0.865*44/12 + 35.8011048736776*(5.971247857973899e-7*29.8 + 8.719917506882518e-7*273).
    'diesel_total_L': 3.1918442466889907, # kg CO2e/L diesel, supply + complete-oxidation CO2 + non-road CH4/N2O, AR6/GWP100, composting machinery proxy
    'heating_oil_supply': 0.46082704447386996, # kg CO2e/kg residual oil, petroleum residual-oil supply, upstream, GREET 2026 database: "Residual Oil (Petroleum) from Crude Oil"; output "Residual Oil"
    'H2': 10.368924205018757, # kg CO2e/kg H2, central-plant compressed H2 supply mix, 100% NG at default shares, GREET 2026 database: "Central Plants: Compressed G.H2 production"; output "Gaseous Hydrogen"

    # Direct emissions
    'fossil_co2': 1.0, # kg CO2e/kg CO2 emitted, CO2 characterization, GREET 2026 flow "CO2", method "AR6/GWP-100"
    'biogenic_co2': 1.0, # kg CO2e/kg biogenic CO2 emitted, GREET emission CF; carbon uptake accounted separately, GREET 2026 flow "CO2_Biogenic", method "AR6/GWP-100"
    'fossil_methane': 29.8, # kg CO2e/kg CH4 emitted, fossil CH4 characterization, GREET 2026 flow "CH4", method "AR6/GWP-100"
    'biogenic_methane': 29.8, # kg CO2e/kg CH4 emitted, CH4_Biogenic characterization as stored, GREET 2026 flow "CH4_Biogenic", method "AR6/GWP-100"
    'n2o': 273.0, # kg CO2e/kg N2O emitted, N2O characterization, GREET 2026 flow "N2O", method "AR6/GWP-100"
    # Cao et al. (2019), composting NH3 deposition: EF4 = 0.01 kg N2O-N/kg NH3-N; https://doi.org/10.1016/j.jclepro.2019.06.288
    # CF = (14/17 kg N/kg NH3) * 0.01 * (44/28 kg N2O/kg N2O-N) * 273 kg CO2e/kg N2O; GREET 2026 flow "N2O", method "AR6/GWP-100".
    'ammonia_indirect': 3.5329411764705885, # kg CO2e/kg NH3 emitted, indirect N2O from atmospheric deposition
    'nitrogen_gas': 0, # kg CO2e/kg atmospheric N2 emitted, direct-emission convention

    # Catalysts and purification media
    'SMR_nickel_catalyst': 4.772859994384966, # kg CO2e/kg catalyst, GREET 2026 database: "Production of Ni/Al2O3 catalyst"; output "Ni/Al2O3 catalyst", AR6/GWP-100; SMR reformer component; shift/guard inventories separate
    'CoMo_alumina_catalyst': 8.984853749643216, # kg CO2e/kg catalyst, GREET 2026 database: "Production of Mo/Co/ gamma Al2O3 catalyst "; output "Mo/Co/gamma Al2O3", AR6/GWP-100; hydrotreating formulation candidate
    'HTcatalyst': 6.1901, # kg CO2e/kg fresh hydrotreating catalyst, formulation proxy; Feng et al., 2024; https://github.com/QSD-Group/EXPOsan/blob/main/exposan/saf/_process_settings.py
    'HCcatalyst': 6.1901, # kg CO2e/kg fresh hydrocracking catalyst, formulation proxy; Feng et al., 2024; https://github.com/QSD-Group/EXPOsan/blob/main/exposan/saf/_process_settings.py
    # Commercial 5 wt% Ru/C is a common bio-oil hydrotreatment/stabilization reference.
    # https://doi.org/10.1039/B923170F ; https://pmc.ncbi.nlm.nih.gov/articles/PMC12109086/
    # Materials proxy=0.05*42000+0.95*3.27; Ru uses IPA primary supply, carbon uses the granular-carbon market mix.
    'stabilizer_catalyst': 2103.1065, # kg CO2e/kg catalyst, 5% Ru + 95% activated-carbon supply; catalyst preparation is an additional inventory
    # PNNL-24176 Table A.1: 1.8 lb/h replacement, three-year life, zeolite supply proxy; methane-scaled to PNNL-23053 S651/S656=11753 lb CH4/h.
    'hydrogen_plant_catalyst': 5.12, # kg CO2e/kg replacement hydrogen-plant catalyst; PNNL whole-train zeolite proxy, ecoinvent 3.11 cutoff "market for zeolite, powder - GLO - zeolite, powder", IPCC 2021 GWP100 excl. biogenic CO2; https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-24176.pdf ; https://ecoquery.ecoinvent.org/3.11/cutoff/dataset/1544/impact_assessment
    'hydrogen_catalyst_basis_H2': 0.0009364901940859668, # kg CO2e/kg H2 supplied, reference throughput proxy=(1.8/9841)*5.12; H2=8846+995 lb/h, PNNL-23053 S250/S532; live adapter uses methane-scaled replacement mass instead; https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
    # Gassner et al. Sec.4.4: 2 wt% Ru; Wambach et al.: coconut-shell activated-carbon support.
    # https://doi.org/10.1039/C0EE00629G ; https://doi.org/10.2533/chimia.2012.706
    # Materials-only Ru/C proxy = 0.02*42000 + 0.98*5.46 = 845.3508 kg CO2e/kg catalyst.
    # IPA Table 3 primary Ru + Jacobi virgin coconut AC, p.8; impregnation/activation manufacture is an additional inventory.
    # https://ipa-news.com/assets/contentimg/sustainability/ipa-lca-3-fact-sheet-final-april-2025.pdf ; https://www.jacobi.net/sustainability/life-cycle-assessment/PDF.pdf
    'htg_catalyst': 845.3508, # kg CO2e/kg replacement Ru/C, HTG methane; primary Ru and commercial coconut-support proxy
    'ruthenium': 42000., # kg CO2e/kg Ru, IPA LCA3 Table 3, primary production, 2022 data, AR6 fossil GWP100, economic upstream allocation + mass allocation in precious-metal refinery; https://ipa-news.com/assets/contentimg/sustainability/ipa-lca-3-fact-sheet-final-april-2025.pdf
    'ruthenium_economic_allocation': 6016., # kg CO2e/kg Ru, IPA LCA3 Table 5 sensitivity, economic allocation in precious-metal refinery; Ru/C alternative=0.02*6016+0.98*5.46=125.6708; https://ipa-news.com/assets/contentimg/sustainability/ipa-lca-3-fact-sheet-final-april-2025.pdf
    'ruthenium_secondary': 490., # kg CO2e/kg secondary Ru supplied, Patrick et al. (2026) Table 1 estimate, AR6 GWP100 excl. biogenic CO2, cutoff; recovered-metal supply alternative for Ru/C recipes; https://doi.org/10.1039/D6SU00309E
    'activated_carbon': 3.27, # kg CO2e/kg, ecoinvent 3.11 cutoff "market for activated carbon, granular - GLO - activated carbon, granular", IPCC 2021 GWP100 excl. biogenic CO2; market mix 31.6% virgin hard-coal carbon + 68.4% reactivated carbon; https://ecoquery.ecoinvent.org/3.11/cutoff/dataset/14951/impact_assessment
    'activated_carbon_coconut': 5.46, # kg CO2e/kg virgin coconut-shell AC, Jacobi/Maastricht LCA p.8 "Coconut Based AC Jacobi Average", Asian production through European customer delivery, commercial-grade catalyst-support proxy; https://www.jacobi.net/sustainability/life-cycle-assessment/PDF.pdf
    'alumina': 3.531270052553732, # kg CO2e/kg Al2O3 support, GREET 2026 database: "Gamma Alumina "; output "Gamma Alumina (Al2O3)"; binder/support proxy for cold sulfur-guard pellets
    'zeolite': 5.12, # kg CO2e/kg, ecoinvent 3.11 cutoff "market for zeolite, powder - GLO - zeolite, powder", IPCC 2021 GWP100 excl. biogenic CO2; generic powder proxy for shaped molecular-sieve media; https://ecoquery.ecoinvent.org/3.11/cutoff/dataset/1544/impact_assessment
    # H2 PSA reference: AC/13X=6:4 bed-length ratio, bulk densities 558/751 kg/m3; equal cross-section.
    # Mass fractions: w_AC=(0.6*558)/(0.6*558+0.4*751)=0.5270780856423174; w_13X=0.4729219143576826.
    # Materials CF=w_AC*3.27+w_13X*5.12; the published baseline is a representative LCA recipe.
    # https://doi.org/10.3390/app15105505 Sec.4.2 and Table 1
    'PSA_adsorbent': 4.144905541561713, # kg CO2e/kg H2-PSA media, activated-carbon/13X layered-bed recipe; generic zeolite powder represents shaped 13X
    'methane_PSA_adsorbent': 3.27, # kg CO2e/kg CH4-selective nitrogen-rejection media, 100% activated-carbon proxy (Norit RB3 reference); https://www.sciencedirect.com/science/article/pii/S1383586619329958
    'TSA_adsorbent': 5.12, # kg CO2e/kg replacement TSA media, generic powder proxy: ecoinvent 3.11 cutoff "market for zeolite, powder - GLO - zeolite, powder", IPCC 2021 GWP100 excl. biogenic CO2; bed formulation/binder are refinement inputs; https://ecoquery.ecoinvent.org/3.11/cutoff/dataset/1544/impact_assessment
    'adsorbent_blend': None, # kg CO2e/kg combined PSA/TSA replacement=sum(annual_media_kg*media_CF)/sum(annual_media_kg); inventory_from_result resolves individual HTG media using native bed inventories
    # Commercial PuriStar R3-12 reference: 40 wt% CuO, 40 wt% ZnO, 20 wt% Al2O3.
    # https://patents.google.com/patent/JP6157509B2/en (Component C/2)
    # BASF specifies ambient-50 C service, consistent with the HTG guard's 298.15 K inlet.
    # https://download.basf.com/p1/8a8082048fa5910c018fc44d483763c0/en/PuriStar%C2%AE_R3-12_T5x3_Datasheet_Technical_Data_Sheet_English.pdf
    # Materials CF=0.4*5.99+0.4*0.763+0.2*3.531270052553732; pellet preparation is an additional inventory.
    'sulfur_guard_media': 3.407454010510747, # kg CO2e/kg cold-gas sulfur sorbent, commercial CuO/ZnO/Al2O3 recipe with gamma-alumina support proxy
    'copper_oxide': 5.99, # kg CO2e/kg CuO, ecoinvent 3.11 cutoff "market for copper oxide - GLO - copper oxide", IPCC 2021 GWP100 excl. biogenic CO2; https://ecoquery.ecoinvent.org/3.11/cutoff/dataset/3248/impact_assessment
    'zinc_oxide': 0.763, # kg CO2e/kg ZnO, ecoinvent 3.11 cutoff "market for zinc oxide - GLO - zinc oxide", IPCC 2021 GWP100 excl. biogenic CO2; https://ecoquery.ecoinvent.org/3.11/cutoff/dataset/8327/impact_assessment
    'polysulfone': 7.96, # kg CO2e/kg polymer, ecoinvent 3.11 cutoff "market for polysulfone - GLO - polysulfone", IPCC 2021 GWP100 excl. biogenic CO2; https://ecoquery.ecoinvent.org/3.11/cutoff/dataset/11947/impact_assessment
    'cellulose_acetate_proxy': 2.15, # kg CO2e/kg CA-equivalent, coarse viscose screening proxy: ecoinvent 3.11 cutoff "market for fibre, viscose - GLO - fibre, viscose", IPCC 2021 GWP100 excl. biogenic CO2; acetylation chemistry remains a separate refinement; https://ecoquery.ecoinvent.org/3.11/cutoff/dataset/3368/impact_assessment
    # Attari & Hausler Table 2: 4.7/0.00114=4122.807 kWh/kg CA, laboratory synthesis inventory.
    # Table 1 describes an electrospun CNF/CA nanocomposite; industrial gas-module fabrication requires its own mass/area and solvent inventory.
    # "market for cellulose fibre - RoW - cellulose fibre" is post-consumer-paper building insulation; "market for carboxymethyl cellulose, powder - GLO - carboxymethyl cellulose, powder" is a cellulose ether.
    # https://doi.org/10.11159/ijepr23.003
    # Yadav et al. (2021), Table 1: PSF/NMP, global electricity mix, 5392 kg CO2e/1000 m2; ReCiPe 2016 World-H, ecoinvent 3.5 background.
    # Cradle-to-gate hollow-fiber fabrication: polymer, solvent, spinning, water/nitrogen and electricity; gas-membrane transfer proxy, housing retained; CA/NMP alternative=5375/1000.
    'gas_membrane': 5.392, # kg CO2e/m2 replacement membrane manufactured, 5392/1000; operating compression and membrane end-of-life are separate activities; https://doi.org/10.1016/j.memsci.2020.118987

    # Chemicals and biological inputs
    'dimethyl_sulfide': 2.82, # kg CO2e/kg pure DMS, CAS 75-18-3; ecoinvent 3.11 cutoff "market for dimethyl sulfide - GLO - dimethyl sulfide", IPCC 2021 GWP100 excl. biogenic CO2, market transport included; https://ecoquery.ecoinvent.org/3.11/cutoff/dataset/2270/impact_assessment
    'MEA': 3.8, # kg CO2e/kg neat MEA, CAS 141-43-5; makeup mass=solution mass*MEA fraction; ecoinvent 3.11 cutoff "market for monoethanolamine - GLO - monoethanolamine", IPCC 2021 GWP100 excl. biogenic CO2, market transport included; https://ecoquery.ecoinvent.org/3.11/cutoff/dataset/9782/impact_assessment
    'boiler_chemicals': 2.4, # kg CO2e/kg boiler-water chemicals, screening ammonia/sodium-phosphate blend proxy; indicative constituent CFs 2.1-2.7/2.0 kg CO2e/kg; dose assumption 33e-6 kg/kg BFW makeup; PNNL-23053 Appendix B and Table D-2 process references; https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
    'cooling_chemicals': 2.0, # kg CO2e/kg cooling-water chemicals, screening organic-chemical proxy for phosphonate/polyacrylate/biocide active blend; dose assumption 11e-6 kg/kg cooling-tower makeup; PNNL-23053 Table D-2 process reference; https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
    'NaOH': 1.9127605153346559, # kg CO2e/kg neat NaOH, sodium hydroxide production, CAS 1310-73-2, factory gate, GREET 2026 database: "Sodium Hydroxide"; output "Sodium Hydroxide"
    'H2SO4': 0.04856293866002555, # kg CO2e/kg neat H2SO4, sulfuric acid production, CAS 7664-93-9, factory gate, GREET 2026 database: "Sulfuric Acid Production"; output "Sulfuric Acid"
    'HCl': 0.8885336262700031, # kg CO2e/kg HCl product, U.S. hydrochloric acid production, CAS 7647-01-0, factory gate, GREET 2026 database: "Hydrochloric Acid Production in U.S."; output "Hydrochloric Acid"
    'lime': 1.2786967320188192, # kg CO2e/kg CaO, quicklime production, CAS 1305-78-8, factory gate, GREET 2026 database: "Lime (CaO) production"; output "Calcium Oxide"
    'MgO': 0.5929789823762268, # kg CO2e/kg MgO, magnesium oxide production, CAS 1309-48-4, factory gate, GREET 2026 database: "Magnesium Oxide Production"; output "Magnesium oxide"
    'FeCl3': 1.2652740040360955, # kg CO2e/kg FeCl3, ferric chloride production, CAS 7705-08-0, factory gate, GREET 2026 database: "Ferric Chloride Production Pathway"; output "Ferric Chloride (FeCl3)"
    'polymer': 3.61, # kg CO2e/kg dry polyacrylamide, CAS 9003-05-8, homopolymer flocculant proxy; active mass=solution mass*polymer fraction; ecoinvent 3.11 cutoff "polyacrylamide production - GLO - polyacrylamide", factory gate, IPCC 2021 GWP100 excl. biogenic CO2; https://ecoquery.ecoinvent.org/3.11/cutoff/dataset/10930/impact_assessment
    'polydimethylsiloxane': 9.56, # kg CO2e/kg PDMS, CAS 63148-62-9; ecoinvent 3.11 cutoff "polydimethylsiloxane production - RoW - polydimethylsiloxane", factory gate, IPCC 2021 GWP100 excl. biogenic CO2; https://ecoquery.ecoinvent.org/3.11/cutoff/dataset/94520/impact_assessment
    'hydrophobic_silica': 9.93, # kg CO2e/kg filler, untreated fumed-silica screening proxy; Kunz et al. (2026), Fig.4, cradle-to-gate climate change, PEF 3.1/ecoinvent 3.7.1 background; surface-treatment inventory is additional; https://doi.org/10.1039/D6GC01680D
    # AEROSIL US 204 is PDMS-treated fumed silica; coating material/energy requires grade-specific inventory.
    # https://products.evonik.com/assets/29/22/AEROSIL_US_204_EN_EN_132922.pdf
    # 100%-active silicone antifoam screening recipe: 95 wt% PDMS + 5 wt% hydrophobic silica.
    # Materials CF=0.95*9.56+0.05*9.93=9.5785; PDMS uses IPCC 2021 GWP100 and silica retains the published climate-change method.
    # Silica surface treatment and final compound mixing are additional manufacturing inventories.
    # "market for silica fume, densified - GLO - silica fume, densified" is the industrial by-product treatment market (0.00359 kg CO2e/kg).
    # https://ecoquery.ecoinvent.org/3.11/cutoff/dataset/6537/impact_assessment
    'antifoam': 9.5785, # kg CO2e/kg 100%-active PDMS/silica compound, 95:5 materials screening proxy; XIAMETER ACP-3302 documents PDMS/hydrophobic-silica chemistry; blend ratio is a screening assumption; https://www.dow.com/documents/95/95-0/95-889-xiameter-acp-3302-antifoam-comp.pdf
    'oxygen': 0.03451644670691853, # kg CO2e/kg gaseous O2, cryogenic ASU production, factory gate, GREET 2026 database: "Oxygen production from cryogenic ASU"; output "Oxygen"
    'nitrogen': 0.03451628251239277, # kg CO2e/kg gaseous N2, cryogenic ASU production, factory gate, GREET 2026 database: "Nitrogen production from cryogenic ASU"; output "Nitrogen gas"
    'ethylene': 0.9600818116358641, # kg CO2e/kg ethylene, U.S. average production mix, upstream, GREET 2026 database: "Ethylene U.S. average production"; output "Ethylene"
    'methanol': 0.40975350340173144, # kg CO2e/kg methanol, combined upstream mix, steam-coproduct default, GREET 2026 database: "Combined Upstream - Methanol"; output "Methanol"
    # Waste wood/yard-trimming cutoff: chipping + delivered haul; green-chip fuel range 1.38-2.15 L/wet tonne, midpoint 1.765 L/t.
    # Magagnotti et al. (2016), Baltic Forestry 22(1):107-115; green-wood chipping represents waste-wood processing.
    # https://balticforestry.lammc.lt/bf/PDF_Articles/2016-22%5B1%5D/e-Baltic%20Forestry%202016.1_107-115%20psl.pdf
    # CF=(1.765*3.1918442466889907+78*0.0771800951680541)/1000; 78-km delivery assumption, GREET diesel_total_L and common truck CF above.
    'bulking': 0.01165365251851429, # kg CO2e/kg wet chipped waste, chipping fuel + transport, zero upstream waste burden; existing bulking moisture 40%; reference haul is included in this delivered factor
    # PaCTEA Xmb/Xtb/Xma/Xta/Xmf/Xtf/Xa are seven biomass state variables; endogenous/recycled-compost seed is the supply assumption.
    # https://github.com/nomenazo/PaCTEA/blob/316fa8f9cc809a7bc69d2c0f7d3c46b0121d9fd7/composting.m
    'inoculum': 0.0, # kg CO2e/kg dry microbial seed, on-site recycled compost cutoff; seed=0.001302 kg dry biomass/kg wet mixture; process handling and emissions remain in system inventories

    # Waste treatment
    'wastewater_COD': 1.7, # kg CO2e/kg COD treated, SAF/biobinder reference, Li et al. (2023); load-based alternative to volume/mass treatment; https://github.com/QSD-Group/EXPOsan/blob/main/exposan/saf/_process_settings.py
    'wastewater_volume': 0.2602137955041764, # kg CO2e/m3 wastewater, Industrial Wastewater Treatment Plant, GREET 2026 database: "Industrial Wastewater Treatment Plant"; output "Industrial Wastewater Treatment"
    'wastewater_mass': 0.0002602137955041764, # Calculation: 0.2602137955041764/1000; kg CO2e/kg wet wastewater, volume CF / density (1000 kg/m3), GREET 2026 database: "Industrial Wastewater Treatment Plant"; output "Industrial Wastewater Treatment"
    # SAF solids boundary: transport only, 78-km reference haul; current GREET truck=0.0771800951680541 kg CO2e/tonne-km.
    # CF=78*0.0771800951680541/1000; original SAF value=78*0.152/1000=0.011856 kg CO2e/kg.
    # https://github.com/QSD-Group/EXPOsan/blob/main/exposan/saf/_process_settings.py
    'solid_disposal': 0.00602004742310822, # kg CO2e/kg wet residual, SAF haul-only scope with GREET 2026 "Heavy Heavy-Duty Truck", fuel "Conventional Diesel"; waste-specific treatment is additional
    # ONTOL Manual v1.2.4 p.38: landfilling bottom/fly ash=0.0034 kg CO2e/kg; screening proxy for nonhazardous mineral ash.
    # CF=0.0034+78*0.0771800951680541/1000; ash stabilization is a composition-specific additional inventory.
    'ash_disposal': 0.00942004742310822, # kg CO2e/kg ash as disposed, mineral-ash landfill operations + 78-km haul; https://ovam.vlaanderen.be/documents/825287/828506/Manual_Ontol_V1.2.4.pdf/38a99b04-b6f4-7bf5-5cfd-40ca3a1bb88c?download=true&t=1647529634540
    # Digestate and compost rejects use the solid_disposal haul-only boundary: 78*0.0771800951680541/1000.
    'digestate_disposal': 0.00602004742310822, # kg CO2e/kg wet digestate, 78-km haul-only proxy matching solid_disposal; GREET 2026 "Heavy Heavy-Duty Truck", fuel "Conventional Diesel"; SAF boundary: https://github.com/QSD-Group/EXPOsan/blob/main/exposan/saf/_process_settings.py
    'compost_reject_disposal': 0.00602004742310822, # kg CO2e/kg wet unsold mature compost, 78-km haul-only proxy matching solid_disposal; GREET 2026 "Heavy Heavy-Duty Truck", fuel "Conventional Diesel"; SAF boundary: https://github.com/QSD-Group/EXPOsan/blob/main/exposan/saf/_process_settings.py
    # Biorefinery CoMo/gamma-Al2O3 recycling=1.0 kg CO2e/kg spent catalyst, Benavides et al. (2017), cited in Aromaa-Stubb et al. (2025) Discussion, p.1514.
    # https://doi.org/10.1016/j.susmat.2017.01.002 ; https://doi.org/10.1021/acssusresmgt.5c00243
    # The 2025 Mo/V/Ni/Co study reports 2.7-4.0 kg CO2e/kg spent catalyst, ReCiPe 2016(H), with composition-dependent recovery inputs.
    'hydrotreating_catalyst_recovery_service': 1.0, # kg CO2e/kg spent biorefinery CoMo catalyst, literature screening proxy for a contracted-recovery sensitivity; recovery burden allocation follows the selected waste/recyclable classification
    # Spent Ru/C requires carbon-support treatment and a Ru-specific refining inventory; secondary Ru supply CF is per kg recovered metal.
    # Ecoinvent "treatment of automobile catalyst - RER - rhodium" gives 1340 kg CO2e/kg recovered Rh (reference product), a secondary-metal supply activity.
    # https://ecoquery.ecoinvent.org/3.11/cutoff/dataset/3970/impact_assessment
    # Solvent de-oiling preserves catalyst support; its treatment inventory depends on solvent recovery, drying and contaminants.
    # https://doi.org/10.1371/journal.pone.0296271
    'spent_catalyst': 1.0, # kg CO2e/kg spent base-metal upgrading catalyst, biorefinery CoMo recovery-service proxy; NiMo/hydrocracking transfer is a screening assumption; https://doi.org/10.1016/j.susmat.2017.01.002
    # Ru/C is handed over as a recyclable material to a specialist PGM refiner; downstream recovery belongs to secondary-metal supply in the selected cutoff case.
    # Plant-side conditioning/haul remain separate physical activities; primary-metal substitution credits are a separate system-expansion case.
    # https://www.heraeus.com/media/media/hpm/doc_hpm/202010_HPM_PM_Catalyst_Recycling_Final.pdf ; https://support.ecoinvent.org/system-models
    'spent_RuC_recycling': 0.0, # kg CO2e/kg spent Ru/C at recycler handover, conditional recyclable-material cutoff allocation; includes neither refining service nor transport
    # Ecoinvent 3.11 cutoff; IPCC 2021 GWP100 excl. biogenic CO2, treatment at facility gate; haul is a separate activity.
    'mineral_media_landfill': 0.00626, # kg CO2e/kg clean nonhazardous mineral media, zeolite/alumina screening proxy; "treatment of inert waste, inert material landfill - RoW - inert waste, for final disposal"; https://ecoquery.ecoinvent.org/3.11/cutoff/dataset/3682/impact_assessment
    'MSWI_biowaste_residue_landfill': 0.343, # kg CO2e/kg incinerator air-pollution-control residues, includes 0.4 kg cement/kg waste; "treatment of residues, MSWI, biowaste, residual material landfill - GLO - residues, MSWI, biowaste"; https://ecoquery.ecoinvent.org/3.11/cutoff/dataset/29300/impact_assessment
    # Reactivation reference: 1 kg recovered GAC from 1.11 kg spent GAC; 0.606 kWh electricity + 4.93 MJ NG heat/kg recovered GAC.
    # Cutoff assigns this activity to secondary-carbon supply. A contracted closed-loop service could use 0.979/1.11=0.881981981981982 kg CO2e/kg spent GAC in a separate allocation case.
    'reactivated_activated_carbon': 0.979, # kg CO2e/kg recovered GAC supplied, "treatment of spent activated carbon, granular from hard coal, reactivation - RoW - activated carbon, granular"; https://ecoquery.ecoinvent.org/3.11/cutoff/dataset/15271/impact_assessment
    'spent_adsorbent': 0.00626, # kg CO2e/kg clean spent zeolite/alumina, mineral-landfill screening proxy; HTG TSA default, carbon and sulfur guards use their dedicated factors; https://ecoquery.ecoinvent.org/3.11/cutoff/dataset/3682/impact_assessment
    'spent_carbon_recycling': 0.0, # kg CO2e/kg segregated spent GAC at recycler handover, recyclable-material cutoff case; reactivation is charged to secondary GAC supply; https://support.ecoinvent.org/system-models
    # H2 PSA uses 52.70780856423174% GAC + 47.29219143576826% 13X by mass; carbon is recycled and mineral media landfilled.
    # CF=0.5270780856423174*0+0.4729219143576826*0.00626; spent-media segregation is an explicit service assumption.
    'spent_hydrogen_PSA_adsorbent': 0.002960491183879093, # kg CO2e/kg spent H2-PSA layered media, recycling/mineral-landfill case; https://doi.org/10.3390/app15105505
    # Sulfided Cu/Zn guard media use cement-stabilized inorganic-residue landfill as a screening proxy; direct regeneration requires SO2 handling.
    # https://doi.org/10.1021/acs.energyfuels.9b04277 ; proxy dataset includes 0.4 kg cement/kg residue.
    'spent_sulfur_guard': 0.343, # kg CO2e/kg spent contaminated guard media, stabilized-MSWI-residue proxy for hazardous mineral disposal; https://ecoquery.ecoinvent.org/3.11/cutoff/dataset/29300/impact_assessment
    'membrane_plastic_incineration': 2.38, # kg CO2e/kg waste-plastic mixture, polymer-core screening proxy; "treatment of waste plastic, mixture, municipal incineration - RoW - waste plastic, mixture", cutoff treatment burden; https://ecoquery.ecoinvent.org/3.11/cutoff/dataset/10752/impact_assessment
    'membrane_plastic_landfill': 0.0922, # kg CO2e/kg waste-plastic mixture, alternative polymer-core proxy; "treatment of waste plastic, mixture, sanitary landfill - RoW - waste plastic, mixture"; https://ecoquery.ecoinvent.org/3.11/cutoff/dataset/11079/impact_assessment
    # Yadav et al. (2021), Section 2.2.1: 80 kg polymer/1000 m2, matching gas_membrane manufacturing inventory.
    # Incineration=80/1000*2.38=0.1904 kg CO2e/m2; pressure housings retained, polymer-element replacement scope.
    # https://doi.org/10.1016/j.memsci.2020.118987
    'spent_membrane': 0.1904, # kg CO2e/m2 replacement membrane, polymer-element municipal-incineration proxy, cutoff treatment burden; https://ecoquery.ecoinvent.org/3.11/cutoff/dataset/10752/impact_assessment
    # Generic waste-solvent composition: water 16.5 wt%, fossil C 47.7 wt%, LHV 21.7 MJ/kg; actual CCS outlet MEA/water composition requires a screening-proxy applicability check.
    'spent_solvent': 1.99, # kg CO2e/kg spent aqueous solvent, generic HWI proxy for HTG-CCS MEA; "treatment of spent solvent mixture, hazardous waste incineration, with energy recovery - RoW - spent solvent mixture", cutoff, IPCC 2021 GWP100 excl. biogenic CO2; https://ecoquery.ecoinvent.org/3.11/cutoff/dataset/23642/impact_assessment
    # HTG cooled brine joins the wastewater mixer; salt content and organic losses require a salinity-specific treatment refinement.
    'brine_disposal': 0.0002602137955041764, # kg CO2e/kg wet brine, generic industrial-WWT screening proxy=0.2602137955041764/1000; GREET 2026 "Industrial Wastewater Treatment Plant", output "Industrial Wastewater Treatment"; mixed-outlet inventory uses wastewater_mass once

    # Product displacement
    'avoided_compost_supply': 0.00359, # kg CO2e/kg compost displaced; ecoinvent 3.11 cutoff "market for compost - GLO - compost", IPCC 2021 GWP100 excl. biogenic CO2; delivery contributions: truck 0.00301 + rail 0.000582 (rounded); https://ecoquery.ecoinvent.org/3.11/cutoff/dataset/9067
    'avoided_diesel_supply': 0.6324924118963612, # kg CO2e/kg diesel displaced, conventional U.S. refinery supply, upstream, GREET 2026 database: "Conventional Diesel from Crude Oil for US Refineries"; output "Conventional Diesel"
    'avoided_gasoline_supply': 0.817897946101593, # kg CO2e/kg gasoline displaced, U.S. refinery blendstock supply, upstream, GREET 2026 database: "Gasoline Blendstock from Crude Oil for Use in US Refineries"; output "Gasoline Blendstock"
    'avoided_jet_supply': 0.4655800172704255, # kg CO2e/kg jet displaced, conventional jet supply, upstream, GREET 2026 database: "Conventional Jet Fuel from Crude Oil"; output "Conventional Jet Fuel"
    'avoided_H2_supply': 10.368924205018757, # kg CO2e/kg H2 displaced, central-plant compressed H2 supply mix, GREET 2026 database: "Central Plants: Compressed G.H2 production"; output "Gaseous Hydrogen"
    'avoided_natural_gas_supply': 0.008920353648205483, # Calculation: 9.919602491089082e-9 * 1e6 * (35069964.13972975/38998465.46026249); kg CO2e/MJ HHV, stationary NG supply; CF_J_LHV x 1e6 x LHV/HHV, GREET 2026 database: "NA NG from Shale and Conventional Recovery as Stationary Fuels"; output "Natural Gas"
    # DOE/ORNL-TM-2002/19 Table 3.2: No.6 residual oil HHV=18126 Btu/lb=42.161076 MJ/kg; 1 Btu=1055.05585262 J, 1 lb=0.45359237 kg.
    # Oil-equivalent kg=product_HHV_MJ/HHV_oil*(eta_product/eta_oil); assumed eta_product=eta_oil=0.80, ratio=1.
    # Common industrial boiler-fuel counterfactual for exported bio-oil/hydrochar; upstream supply boundary.
    # https://www.energy.gov/sites/prod/files/2014/05/f15/guide_low_emission.pdf#page=55
    'avoided_boiler_fuel': 0.010930153786252278, # kg CO2e/MJ HHV residual oil displaced=0.46082704447386996/42.161076; GREET 2026 "Residual Oil (Petroleum) from Crude Oil", output "Residual Oil"; fossil combustion belongs to an expanded fuel-use boundary
    'avoided_bitumen': 0.39268136204492865, # kg CO2e/kg asphalt displaced, U.S. refinery asphalt supply proxy, upstream, GREET 2026 database: "Asphalt from Crude Oil for use in US Refineries"; output "Asphalt"
    'avoided_ethylene': 0.9600818116358641, # kg CO2e/kg ethylene displaced, U.S. average production mix, GREET 2026 database: "Ethylene U.S. average production"; output "Ethylene"
    'avoided_diesel_full_cycle': None, # kg CO2e/MJ LHV diesel displaced, complete supply/use lifecycle; https://greet.anl.gov/
    'avoided_gasoline_full_cycle': None, # kg CO2e/MJ LHV gasoline displaced, complete supply/use lifecycle; https://greet.anl.gov/

    # Nutrients, application and carbon storage
    'digestate_direct_use_net': -0.36, # kg CO2e/kg dry matter in raw digestate; Angouria-Tsorochidou et al. (2022), S1, ReCiPe: 10-km transport + direct land application + mineral-fertilizer substitution, digestate production excluded; alternative net-use boundary to separate application/NPK factors; https://doi.org/10.1016/j.scitotenv.2021.152764
    'digestate_application': 0.00749, # kg CO2e/kg wet digestate applied; ecoinvent 3.11 cutoff "solid manure loading and spreading, by hydraulic loader and spreader - US", IPCC 2021 GWP100 excl. biogenic CO2; loading/field transfer/spreading machinery proxy, 22% dry-matter reference, 0.00147 kg diesel/kg; material-derived soil emissions modeled separately; https://ecoquery.ecoinvent.org/3.11/cutoff/dataset/28375
    'fertilizer_N': 3.389358725058868, # kg CO2e/kg elemental N, Nitrogen Average supply mix, GREET 2026 database: "Nitrogen Average"; output "Nitrogen"
    'fertilizer_P': 3.8656023558194983, # Calculation: 1.6877982116958372 * 142/62; kg CO2e/kg elemental P, MAP/DAP phosphate supply; CF_P2O5 x 142/62, GREET 2026 database: "Phosphate (P2O5) from MAP and DAP"; output "Phosphoric acid P2O5"
    'fertilizer_K': 0.5535791464791523, # Calculation: 0.4593529087805731 * 94/78; kg CO2e/kg elemental K, potassium oxide production; CF_K2O x 94/78, GREET 2026 database: "Potassium Oxide Production"; output "Potassium Oxide"
    'N': 3.389358725058868, # kg CO2e/kg elemental N displaced, Nitrogen Average supply mix, GREET 2026 database: "Nitrogen Average"; output "Nitrogen"
    'P': 3.4919948442692705, # Calculation: 1.1046106140035448 * 98/31; kg CO2e/kg elemental P displaced, phosphoric-acid proxy; CF_H3PO4 x 98/31, GREET 2026 database: "Production of phosphoric acid"; output "Phosphoric acid"
    'K': 2.284011245921495, # Calculation: 1.5906506891238983 * 56/39; kg CO2e/kg elemental K displaced, KOH proxy; CF_KOH x 56/39, GREET 2026 database: "Potassium Hydroxide production"; output "Potassium Hydroxide"
    # NETL (2012), Saline Aquifer CO2 Injection Site Operations, Table 2: 1.01 kg CO2 inlet, 1 kg sequestered, 0.0101 kg CO2 released, 1.28e-5 MWh electricity.
    # CF=(0.0101+1.28e-5*1000*0.40108653359289304)/1.01; electricity uses GREET 2026 "Distributed - U.S. Mix", output "Electricity".
    # Reference: 3780 psia injection, 100-year leakage horizon, 1% geological leakage assumption; inlet is already compressed pipeline CO2.
    # Operational screening scope: injection electricity + pump/geological leakage. Well construction, site survey and brine management require separate service inventories; pipeline leakage uses trans_CO2_pipeline_leakage.
    'CO2_storage_service': 0.015083076861375277, # kg CO2e/kg CO2 delivered to storage, HTG hydrogen CCS injection-site operations proxy; https://www.netl.doe.gov/projects/files/DF_Stage3_O_Saline_Aquifer_CO2_Injection_Site_Operations_2012-01.pdf

    # Optional construction outside HTL reference boundary
    'steel': 2.461707663123925, # kg CO2e/kg steel, Average Steel production mix, material supply, GREET 2026 database: "Average Steel"; output "Steel"
    'stainless_steel': 0.8002108961702934, # kg CO2e/kg product, Stainless Steel Production candidate, generic Steel output, factory gate, GREET 2026 database: "Stainless Steel Production"; output "Steel"
    'concrete': 0.09516750634653834, # kg CO2e/kg concrete, concrete production, factory gate, GREET 2026 database: "Concrete Production"; output "Concrete"
    'landfill': 0.4, # Calculation: 400/1e3; kg CO2e/kg wet waste, net landfill scenario; Nordahl et al., 2020; https://doi.org/10.1021/acs.est.0c00364
    'composting': -0.041, # Calculation: -41/1e3; kg CO2e/kg wet waste, net composting scenario; Nordahl et al., 2020; https://doi.org/10.1021/acs.est.0c00364
    'anaerobic_digestion': -19.0, # Calculation: (-36-2)/2; kg CO2e/tonne wet waste, legacy mean of -36 and -2; Nordahl et al., 2020; https://doi.org/10.1021/acs.est.0c00364
    'H2_electrolysis': 0.8913566838759808, # kg CO2e/kg H2, central-plant compressed H2 from HTGR electrolysis, GREET 2026 database: "Central Plants: Compressed G.H2 production from Electrolysis with HTGR"; output "Gaseous Hydrogen"
    'gasoline': 2.305654768280399, # kg CO2e/US gal, U.S. refinery gasoline blendstock, upstream; native density conversion, GREET 2026 database: "Gasoline Blendstock from Crude Oil for Use in US Refineries"; output "Gasoline Blendstock"
    'jet': 1.4134547713265646, # kg CO2e/US gal, conventional jet supply, upstream; native density conversion, GREET 2026 database: "Conventional Jet Fuel from Crude Oil"; output "Conventional Jet Fuel"
    'diesel': 0.6324924118963612, # kg CO2e/kg diesel, conventional U.S. refinery supply, upstream, GREET 2026 database: "Conventional Diesel from Crude Oil for US Refineries"; output "Conventional Diesel"
    'COD': 1.7, # kg CO2e/kg COD treated; Li et al., 2023; https://github.com/QSD-Group/EXPOsan/blob/main/exposan/saf/_process_settings.py
    'wastewater': 0.0002602137955041764, # Calculation: 0.2602137955041764/1000; kg CO2e/kg wet wastewater, Industrial WWT volume CF / 1000 kg/m3, GREET 2026 database: "Industrial Wastewater Treatment Plant"; output "Industrial Wastewater Treatment"
    'solids': 0.0771800951680541, # kg CO2e/tonne-km, common solids line-haul, GREET 2026 transport mode "Heavy Heavy-Duty Truck", fuel "Conventional Diesel"
}

gwp_units = {
    'avoided_landfill': 'kg wet waste',
    'feedstock': 'kg wet waste',
    'avoided_composting': 'kg wet waste',
    'avoided_AD_RNG_diesel': 'kg wet waste',
    'avoided_AD_RNG_pipeline': 'kg wet waste',
    'trans_feedstock': 'tonne*km',
    'trans_biocrude': 'tonne*km',
    'trans_residue': 'tonne*km',
    'trans_product': 'tonne*km',
    'trans_hydrogen_liquid': 'tonne*km',
    'trans_hydrogen_gas': 'tonne*km',
    'trans_rng_pipeline': 'MJ*km',
    'trans_CO2_pipeline_leakage': 'kg*km',
    'electricity': 'kWh',
    'electricity_displaced': 'kWh',
    'steam': 'MJ delivered heat',
    'heat_displaced': 'MJ delivered heat',
    'cooling': 'MJ heat removed',
    'cooling_water': 'kg makeup water',
    'chilled_water': 'MJ cooling delivered',
    'process_water': 'kg water supplied',
    'natural_gas_supply': 'kg natural gas',
    'methane_combustion_CO2': 'kg CH4 completely burned',
    'natural_gas': 'kg natural gas burned',
    'diesel_supply': 'kg diesel',
    'diesel_total_L': 'L diesel burned',
    'heating_oil_supply': 'kg heating oil',
    'H2': 'kg H2',
    'fossil_co2': 'kg fossil CO2 emitted',
    'biogenic_co2': 'kg biogenic CO2 emitted',
    'fossil_methane': 'kg fossil CH4 emitted',
    'biogenic_methane': 'kg biogenic CH4 emitted',
    'n2o': 'kg N2O emitted',
    'ammonia_indirect': 'kg NH3 emitted',
    'nitrogen_gas': 'kg N2 emitted',
    'HTcatalyst': 'kg catalyst',
    'SMR_nickel_catalyst': 'kg catalyst supplied',
    'CoMo_alumina_catalyst': 'kg catalyst supplied',
    'HCcatalyst': 'kg catalyst',
    'stabilizer_catalyst': 'kg catalyst replaced',
    'hydrogen_catalyst_basis_H2': 'kg H2 produced',
    'hydrogen_plant_catalyst': 'kg replacement catalyst',
    'htg_catalyst': 'kg catalyst replaced',
    'ruthenium': 'kg Ru supplied',
    'ruthenium_economic_allocation': 'kg Ru supplied',
    'ruthenium_secondary': 'kg secondary Ru supplied',
    'activated_carbon': 'kg activated carbon',
    'activated_carbon_coconut': 'kg virgin coconut-shell activated carbon',
    'alumina': 'kg alumina supplied',
    'zeolite': 'kg zeolite',
    'PSA_adsorbent': 'kg adsorbent replaced',
    'methane_PSA_adsorbent': 'kg adsorbent replaced',
    'TSA_adsorbent': 'kg adsorbent replaced',
    'adsorbent_blend': 'kg total adsorbent',
    'sulfur_guard_media': 'kg media replaced',
    'copper_oxide': 'kg CuO supplied',
    'zinc_oxide': 'kg ZnO supplied',
    'polysulfone': 'kg polysulfone supplied',
    'cellulose_acetate_proxy': 'kg cellulose-acetate equivalent',
    'gas_membrane': 'm2 membrane replaced',
    'dimethyl_sulfide': 'kg pure dimethyl sulfide',
    'MEA': 'kg neat MEA',
    'boiler_chemicals': 'kg chemicals dosed',
    'cooling_chemicals': 'kg chemicals dosed',
    'NaOH': 'kg pure NaOH',
    'H2SO4': 'kg pure H2SO4',
    'HCl': 'kg HCl product',
    'lime': 'kg CaO',
    'MgO': 'kg MgO',
    'FeCl3': 'kg FeCl3',
    'polymer': 'kg dry polymer',
    'polydimethylsiloxane': 'kg neat PDMS',
    'hydrophobic_silica': 'kg hydrophobic silica',
    'antifoam': 'kg active antifoam compound',
    'oxygen': 'kg purchased O2',
    'nitrogen': 'kg purchased N2',
    'ethylene': 'kg ethylene',
    'methanol': 'kg methanol',
    'bulking': 'kg wet bulking agent',
    'inoculum': 'kg dry microbial seed',
    'wastewater_COD': 'kg COD treated',
    'wastewater_volume': 'm3 wastewater',
    'wastewater_mass': 'kg wet wastewater',
    'solid_disposal': 'kg wet residual',
    'ash_disposal': 'kg ash',
    'digestate_disposal': 'kg wet digestate',
    'compost_reject_disposal': 'kg wet reject',
    'spent_catalyst': 'kg spent catalyst',
    'spent_RuC_recycling': 'kg spent RuC transferred',
    'hydrotreating_catalyst_recovery_service': 'kg spent biorefinery CoMo catalyst',
    'spent_adsorbent': 'kg spent media',
    'spent_carbon_recycling': 'kg spent carbon transferred',
    'spent_hydrogen_PSA_adsorbent': 'kg spent H2 PSA media',
    'spent_sulfur_guard': 'kg spent sulfur guard media',
    'mineral_media_landfill': 'kg clean mineral media disposed',
    'MSWI_biowaste_residue_landfill': 'kg MSWI biowaste residues disposed',
    'reactivated_activated_carbon': 'kg recovered activated carbon',
    'membrane_plastic_incineration': 'kg waste plastic disposed',
    'membrane_plastic_landfill': 'kg waste plastic disposed',
    'spent_membrane': 'm2 spent membrane',
    'spent_solvent': 'kg spent solvent',
    'brine_disposal': 'kg brine',
    'avoided_compost_supply': 'kg compost displaced',
    'digestate_application': 'kg wet digestate applied',
    'digestate_direct_use_net': 'kg dry matter in raw digestate',
    'avoided_diesel_supply': 'kg fossil diesel displaced',
    'avoided_gasoline_supply': 'kg gasoline displaced',
    'avoided_jet_supply': 'kg jet fuel displaced',
    'avoided_H2_supply': 'kg H2 displaced',
    'avoided_natural_gas_supply': 'MJ HHV natural gas displaced',
    'avoided_boiler_fuel': 'MJ HHV residual oil displaced',
    'avoided_bitumen': 'kg bitumen displaced',
    'avoided_ethylene': 'kg ethylene displaced',
    'avoided_diesel_full_cycle': 'MJ LHV diesel displaced',
    'avoided_gasoline_full_cycle': 'MJ LHV gasoline displaced',
    'fertilizer_N': 'kg elemental N',
    'fertilizer_P': 'kg elemental P',
    'fertilizer_K': 'kg elemental K',
    'N': 'kg elemental N displaced',
    'P': 'kg elemental P displaced',
    'K': 'kg elemental K displaced',
    'CO2_storage_service': 'kg CO2 delivered to storage',
    'steel': 'kg steel supplied',
    'stainless_steel': 'kg stainless steel product',
    'concrete': 'kg concrete supplied',
    'landfill': 'kg wet waste',
    'composting': 'kg wet waste',
    'anaerobic_digestion': 'tonne wet waste (original expression retained)',
    'H2_electrolysis': 'kg H2',
    'gasoline': 'gal',
    'jet': 'gal',
    'diesel': 'kg diesel',
    'COD': 'kg COD',
    'wastewater': 'kg wet wastewater (original expression retained)',
    'solids': 'tonne*km',
}





gwp_groups = {
    'avoided_landfill': 'Waste inputs and counterfactuals',
    'feedstock': 'Waste inputs and counterfactuals',
    'avoided_composting': 'Waste inputs and counterfactuals',
    'avoided_AD_RNG_diesel': 'Waste inputs and counterfactuals',
    'avoided_AD_RNG_pipeline': 'Waste inputs and counterfactuals',
    'trans_feedstock': 'Transport',
    'trans_biocrude': 'Transport',
    'trans_residue': 'Transport',
    'trans_product': 'Transport',
    'trans_hydrogen_liquid': 'Transport',
    'trans_hydrogen_gas': 'Transport',
    'trans_rng_pipeline': 'Transport',
    'trans_CO2_pipeline_leakage': 'Transport',
    'electricity': 'Utilities and water',
    'electricity_displaced': 'Utilities and water',
    'steam': 'Utilities and water',
    'heat_displaced': 'Utilities and water',
    'cooling': 'Utilities and water',
    'cooling_water': 'Utilities and water',
    'chilled_water': 'Utilities and water',
    'process_water': 'Utilities and water',
    'natural_gas_supply': 'Fossil fuels and purchased hydrogen',
    'methane_combustion_CO2': 'Fossil fuels and purchased hydrogen',
    'natural_gas': 'Fossil fuels and purchased hydrogen',
    'diesel_supply': 'Fossil fuels and purchased hydrogen',
    'diesel_total_L': 'Fossil fuels and purchased hydrogen',
    'heating_oil_supply': 'Fossil fuels and purchased hydrogen',
    'H2': 'Fossil fuels and purchased hydrogen',
    'fossil_co2': 'Direct emissions',
    'biogenic_co2': 'Direct emissions',
    'fossil_methane': 'Direct emissions',
    'biogenic_methane': 'Direct emissions',
    'n2o': 'Direct emissions',
    'ammonia_indirect': 'Direct emissions',
    'nitrogen_gas': 'Direct emissions',
    'HTcatalyst': 'Catalysts and purification media',
    'SMR_nickel_catalyst': 'Catalysts and purification media',
    'CoMo_alumina_catalyst': 'Catalysts and purification media',
    'HCcatalyst': 'Catalysts and purification media',
    'stabilizer_catalyst': 'Catalysts and purification media',
    'hydrogen_catalyst_basis_H2': 'Catalysts and purification media',
    'hydrogen_plant_catalyst': 'Catalysts and purification media',
    'htg_catalyst': 'Catalysts and purification media',
    'ruthenium': 'Catalysts and purification media',
    'ruthenium_economic_allocation': 'Catalysts and purification media',
    'ruthenium_secondary': 'Catalysts and purification media',
    'activated_carbon': 'Catalysts and purification media',
    'activated_carbon_coconut': 'Catalysts and purification media',
    'alumina': 'Catalysts and purification media',
    'zeolite': 'Catalysts and purification media',
    'PSA_adsorbent': 'Catalysts and purification media',
    'methane_PSA_adsorbent': 'Catalysts and purification media',
    'TSA_adsorbent': 'Catalysts and purification media',
    'adsorbent_blend': 'Catalysts and purification media',
    'sulfur_guard_media': 'Catalysts and purification media',
    'copper_oxide': 'Catalysts and purification media',
    'zinc_oxide': 'Catalysts and purification media',
    'polysulfone': 'Catalysts and purification media',
    'cellulose_acetate_proxy': 'Catalysts and purification media',
    'gas_membrane': 'Catalysts and purification media',
    'dimethyl_sulfide': 'Chemicals and biological inputs',
    'MEA': 'Chemicals and biological inputs',
    'boiler_chemicals': 'Chemicals and biological inputs',
    'cooling_chemicals': 'Chemicals and biological inputs',
    'NaOH': 'Chemicals and biological inputs',
    'H2SO4': 'Chemicals and biological inputs',
    'HCl': 'Chemicals and biological inputs',
    'lime': 'Chemicals and biological inputs',
    'MgO': 'Chemicals and biological inputs',
    'FeCl3': 'Chemicals and biological inputs',
    'polymer': 'Chemicals and biological inputs',
    'polydimethylsiloxane': 'Chemicals and biological inputs',
    'hydrophobic_silica': 'Chemicals and biological inputs',
    'antifoam': 'Chemicals and biological inputs',
    'oxygen': 'Chemicals and biological inputs',
    'nitrogen': 'Chemicals and biological inputs',
    'ethylene': 'Chemicals and biological inputs',
    'methanol': 'Chemicals and biological inputs',
    'bulking': 'Chemicals and biological inputs',
    'inoculum': 'Chemicals and biological inputs',
    'wastewater_COD': 'Waste treatment',
    'wastewater_volume': 'Waste treatment',
    'wastewater_mass': 'Waste treatment',
    'solid_disposal': 'Waste treatment',
    'ash_disposal': 'Waste treatment',
    'digestate_disposal': 'Waste treatment',
    'compost_reject_disposal': 'Waste treatment',
    'spent_catalyst': 'Waste treatment',
    'spent_RuC_recycling': 'Waste treatment',
    'hydrotreating_catalyst_recovery_service': 'Waste treatment',
    'spent_adsorbent': 'Waste treatment',
    'spent_carbon_recycling': 'Waste treatment',
    'spent_hydrogen_PSA_adsorbent': 'Waste treatment',
    'spent_sulfur_guard': 'Waste treatment',
    'mineral_media_landfill': 'Waste treatment',
    'MSWI_biowaste_residue_landfill': 'Waste treatment',
    'reactivated_activated_carbon': 'Catalysts and purification media',
    'membrane_plastic_incineration': 'Waste treatment',
    'membrane_plastic_landfill': 'Waste treatment',
    'spent_membrane': 'Waste treatment',
    'spent_solvent': 'Waste treatment',
    'brine_disposal': 'Waste treatment',
    'avoided_compost_supply': 'Product displacement',
    'digestate_application': 'Nutrients, application and carbon storage',
    'digestate_direct_use_net': 'Nutrients, application and carbon storage',
    'avoided_diesel_supply': 'Product displacement',
    'avoided_gasoline_supply': 'Product displacement',
    'avoided_jet_supply': 'Product displacement',
    'avoided_H2_supply': 'Product displacement',
    'avoided_natural_gas_supply': 'Product displacement',
    'avoided_boiler_fuel': 'Product displacement',
    'avoided_bitumen': 'Product displacement',
    'avoided_ethylene': 'Product displacement',
    'avoided_diesel_full_cycle': 'Product displacement',
    'avoided_gasoline_full_cycle': 'Product displacement',
    'fertilizer_N': 'Nutrients, application and carbon storage',
    'fertilizer_P': 'Nutrients, application and carbon storage',
    'fertilizer_K': 'Nutrients, application and carbon storage',
    'N': 'Nutrients, application and carbon storage',
    'P': 'Nutrients, application and carbon storage',
    'K': 'Nutrients, application and carbon storage',
    'CO2_storage_service': 'Nutrients, application and carbon storage',
    'steel': 'Optional construction outside HTL reference boundary',
    'stainless_steel': 'Optional construction outside HTL reference boundary',
    'concrete': 'Optional construction outside HTL reference boundary',
    'landfill': 'Original reference factors',
    'composting': 'Original reference factors',
    'anaerobic_digestion': 'Original reference factors',
    'H2_electrolysis': 'Original reference factors',
    'gasoline': 'Original reference factors',
    'jet': 'Original reference factors',
    'diesel': 'Original reference factors',
    'COD': 'Original reference factors',
    'wastewater': 'Original reference factors',
    'solids': 'Original reference factors',
}

# End-of-life selections use annual replacement quantities from the named technology.
# These are catalog choices for separate waste records; supply bindings remain unchanged.
# Mixed residue/WWT inventories require component subtraction before separately linking the same spent materials.
gwp_eol_case_bindings = {
    'pyrolysis_on': {
        'stabilizer_catalyst_kg': 'spent_RuC_recycling',
        'hydrotreater_catalyst_kg': 'spent_catalyst',
        'hydrocracker_catalyst_kg': 'spent_catalyst',
    },
    'htg_methane': {
        'catalyst_kg': 'spent_RuC_recycling',
        'methane_PSA_adsorbent_kg': 'spent_carbon_recycling',
        'TSA_adsorbent_kg': 'spent_adsorbent',
        'guard_media_kg': 'spent_sulfur_guard',
        'membrane_m2': 'spent_membrane',
    },
    'htg_hydrogen': {
        'hydrogen_PSA_adsorbent_kg': 'spent_hydrogen_PSA_adsorbent',
        'TSA_adsorbent_kg': 'spent_adsorbent',
        'guard_media_kg': 'spent_sulfur_guard',
    },
}

# EF_fuel_total = EF_supply + CO2_kg_per_kg_fuel + CH4_slip*GWP_CH4 + N2O*GWP_N2O.
# Use bundled fuel factor OR upstream factor plus explicit stack emissions, never both.
# Pure methane combustion CO2 = kg_CH4 *44.0095/16.0425 (CO2 only).
# Diesel_EF_per_L = density_kg_per_L * diesel_EF_per_kg; actual density required.
# Heat_EF_per_MJ = fuel_EF_per_kg/(fuel_energy_MJ_per_kg*efficiency); match HHV/LHV.
# Transport_tonne_km = wet_kg_h/1000 * distance_km * operating_hours.
# Transport_EF_per_kg_feed = EF_per_tonne_km * distance_km/1000.
# COD_kg_h = COD_mg_L * wastewater_m3_h/1000.
# WWT_EF_per_kg_liquid = EF_per_kg_COD * COD_kg_h/liquid_kg_h.
# WWT_EF_per_kg_liquid = EF_per_m3 / density_kg_m3 for the volume-based alternative.
# Do not apply overlapping mass, volume and COD WWT factors together.
# P_EF_per_kg_P = P2O5_EF *141.9445/(2*30.97376), or H3PO4_EF*97.994/30.97376.
# K_EF_per_kg_K = K2O_EF *94.196/(2*39.0983), or KOH_EF*56.1056/39.0983.
# Nutrient_displaced = nutrient_kg * plant_availability * substitution_ratio.
# N2O_kg = N2O_N_kg*44.0128/28.0134; CH4_kg = CH4_C_kg*16.0425/12.0107.
# Char_CO2_removed = char_C_kg *44.0095/12.0107 *durable_fraction; verified end use required.
# Annual_heat_MJ = external_heat_kJ_h * operating_hours/1000.
# Lifetime_stream_mass = kg_h * system.operating_hours * lifetime_years.
# Other-item lifetime quantity = annual quantity * lifetime_years; no second uptime factor.
# https://qsdsan.readthedocs.io/en/latest/api/LCA.html
# https://webbook.nist.gov/cgi/cbook.cgi?ID=C74828&Units=SI
# https://support.ecoinvent.org/impact-assessment
# https://github.com/QSD-Group/EXPOsan/blob/main/exposan/saf/systems.py

# Original biobinder factors and comments; GREET 2024 where indicated.
gwp_dict_biobinder_reference = {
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

# GREET 2023, unless otherwise noted
# Ecoinvent 3.10, cutoff, market group for transport, freight, lorry, unspecified, GLO
# https://ecoquery.ecoinvent.org/3.10/cutoff/dataset/17617/impact_assessment
gwp_trans = 0.152/1e3 # 0.152 kg CO2e/tonne/km

gwp_dict_saf_reference = {
    'feedstock': 0,
    'landfill': 400/1e3, # nearly 400 kg CO2e/tonne, Nordahl et al., 2020
    'composting': -41/1e3, # -41 kg CO2e/tonne, Nordahl et al., 2020
    'anaerobic_digestion': (-36-2)/2, # -36 to -2 kg CO2e/tonne, Nordahl et al., 2020
    # Ecoinvent 3.10, cutoff, market group for transport, freight, lorry, unspecified, GLO
    # https://ecoquery.ecoinvent.org/3.10/cutoff/dataset/17617/impact_assessment
    'trans_feedstock': gwp_trans*78, # 78 km, Snowden-Swan PNNL 32731
    'trans_biocrude': gwp_trans*100*1.6, # 100 miles, Snowden-Swan PNNL 32731
    'H2': 11.0469, # Mix: Central Plants: Compressed G.H2 production (100% from Natural Gas)
    'H2_electrolysis': 0.9514, # Central Plants: Compressed G.H2 production from Electrolysis with HGTR
    'HCcatalyst': 6.1901, # Feng et al., 2024
    'natural_gas': 0.3877+44/16, # NA NG from Shale and Conventional Recovery, with CO2 after combustion
    'process_water': 0,
    'electricity': 0.4181, # kg CO2e/kWh Non Distributed - U.S. Mix
    'steam': 86.3928/1e3, # 86.3928 g CO2e/MJ, Mix: Natural Gas and Still Gas
    'cooling': 0.066033, # kg CO2e/MJ, Feng et al., 2024
    'gasoline': 2.3722, # kg CO2e/gal, 0.8415 kg CO2e/kg, no combustion emission, Gasoline Blendstock from Crude oil for Use in US Refineries
    'jet': 1.4599, # kg CO2e/gal, 0.4809 kg CO2e/kg, no combustion emission, Conventional Jet Fuel from Crude Oil
    'diesel': 2.0696, # kg CO2e/gal, 0.6535 kg CO2e/kg, no combustion emission, Conventional Diesel from Crude Oil for US Refineries
    'N': -3.46, # 3.46 kg CO2e/kg N, Mix: Nitrogen Average
    'P': -1.6379*142/(31*2), # 1.6379 kg CO2e/kg P2O5, Mix: Phosphate (P2O5) from MAP and DAP
    'K': -0.4830*94/(39*2), # 0.4830 kg CO2e/kg K2O, Potassium Oxide Production
    'COD': 1.7, # Li et al., 2023
    'wastewater': 0.2851/1e3, # Industrial Wastewater Treatment
    'HTcatalyst': 6.1901,
    'solids': gwp_trans*78, # only account for transportation
}

# Reference audit: AD=-19 is commented kg/tonne but lacks /1000; do not use as kg/kg.
# SAF gasoline/jet/diesel entries are kg CO2e/US gal; older biobinder diesel is a negative kg/kg credit.
# SAF solids factor is haul-only; WWT comments mix volume/mass and active HTL flex applies COD.

def record_native_lca(result, lca, main_products, *, missing=(), notes=()):
    """Retain product reference flows and the native QSDsan LCA."""
    result.native_lca = lca
    references = []
    for stream in main_products:
        name = next(k for k,v in result.native_streams.items() if v is stream)
        component = ('H2' if result.technology == 'htg_hydrogen' else
                     'CH4' if result.technology in ('htg_methane','AD-rng') else None)
        label = ('hydrochar' if result.technology.startswith('htc') else
                 'final wet compost' if result.technology == 'Composting-ASP' else
                 'hydrogen' if component == 'H2' else
                 'methane in RNG' if result.technology == 'AD-rng' else
                 'methane' if component == 'CH4' else name.replace('_',' '))
        references.append(dict(stream_ID=stream.ID, reference_product=label,
            functional_unit='1 kg '+label, component=component,
            moisture_mass_fraction=(float(stream.imass['Water'])/stream.F_mass
                if stream.F_mass and 'Water' in stream.chemicals.IDs else 0.)))
    if result.technology == 'AD-chp':
        references = [dict(stream_ID=None, reference_product='net exported electricity',
            functional_unit='1 kWh net exported electricity', component=None,
            service='electricity')]
    result.design['lca_setup'] = dict(
        scenario='product', indicator='GWP', reference_products=references,
        main_product_streams=[s.ID for s in main_products],
        missing_items=list(missing), notes=list(notes), construction=False,
        method='GREET 2026 AR6/GWP100 with documented ecoinvent/literature proxies',
        operating_hours=lca.system.operating_hours,
        uptake_convention='Biogenic stack CO2 balanced by biomass uptake; fossil CO2 and CH4/N2O characterized',
        product_allocation='Native mass allocation; selected main-product displacement excluded from product CI',
        deferred_scenarios=('wet_waste_comparison','CCS','policy_CI'))
    return lca


def native_product_gwp(result):
    """Return kg CO2e/kg reference product, separately for each selected cut."""
    lca = result.native_lca
    setup = result.design['lca_setup']
    if setup['missing_items']:
        raise ValueError('Incomplete LCA: '+', '.join(setup['missing_items']))
    registry = {s.ID: s for s in result.native_streams.values()}
    if result.technology == 'AD-chp':
        annual_product = lca.system.get_electricity_production()-lca.system.get_electricity_consumption()
        if annual_product <= 0:
            raise ValueError('Positive net electricity export required for CHP product CI')
        return lca.get_total_impacts(operation_only=True,annual=True)['GWP']/annual_product
    products = tuple(registry[r['stream_ID']] for r in setup['reference_products'])
    impacts = lca.get_allocated_impacts(streams=products, operation_only=True, annual=True)
    scores = {}
    for reference,stream in zip(setup['reference_products'],products):
        mass = float(stream.imass[reference['component']]) if reference['component'] else stream.F_mass
        annual_product = mass*lca.system.operating_hours
        if annual_product <= 0:
            raise ValueError('Positive annual reference-product mass required: '+stream.ID)
        annual_gwp = impacts['GWP'] if len(products) == 1 else impacts[stream.ID]['GWP']
        scores[reference['reference_product']] = annual_gwp/annual_product
    return next(iter(scores.values())) if len(scores) == 1 else scores


def require_factors(keys, overrides=None):
    """Return finite factors; reject missing values rather than assuming zero."""
    values=dict(gwp_dict)
    values.update(overrides or {})
    missing=[k for k in keys if k not in values or values[k] is None]
    if missing:raise ValueError('Missing source-verified GWP factors: '+', '.join(sorted(set(missing))))
    if any(not isfinite(float(values[k])) for k in keys):raise ValueError('Nonfinite GWP factor')
    return {k:float(values[k]) for k in keys}


# Boundary stages describe physical inventory, not tax-credit cash flows.
# R&D GREET 2026 research factors are not automatically regulator-approved
# 45VH2/45ZCF/CA-GREET factors. GWP factors have no 2020-dollar adjustment.
_plant = ('feedstock','transport_in','utilities','materials',
          'process_emissions','waste_treatment')
_policy_gate = (*_plant,'approved_counterfactual','coproduct_treatment',
                'capture','co2_transport','co2_storage')
_wheels = (*_policy_gate,'fuel_distribution','refueling','fuel_use')

gwp_boundary_dict = {
    'htl_reference': {
        'scope':'Waste-receipt/production plus selected avoided disposal and upstream product substitution',
        'stages':(*_plant,'avoided_disposal','product_displacement'),
        'required_stages':_plant,
        'CI_unit':'kg CO2e/tonne wet feed',
        'method_model':'Research comparison; common GWP100 method across all technologies',
        'source':'https://github.com/QSD-Group/EXPOsan/blob/main/exposan/biobinder/systems.py',
        'requirements':'Construction excluded; matched waste origin/logistics; no automatic durable-char or product-use credit',
    },
    '45v_hydrogen': {
        'scope':'Well-to-hydrogen-production-gate',
        'stages':_policy_gate,'required_stages':_plant,
        'CI_unit':'kg CO2e/kg H2',
        'method_model':'Applicable 45VH2-GREET version or approved provisional emissions rate',
        'source':'https://www.energy.gov/cmei/greet',
        'requirements':'Approved production boundary/pressure, electricity sourcing rules, approved coproduct and counterfactual treatment; downstream delivery excluded',
    },
    '45z_hydrogen': {
        'scope':'45VH2 well-to-gate plus 45ZCF gate-to-wheels',
        'stages':_wheels,'required_stages':(*_plant,'fuel_distribution','refueling','fuel_use'),
        'CI_unit':'kg CO2e/MMBtu LHV',
        'method_model':'45VH2-GREET production result plus applicable 45ZCF-GREET hydrogen delivery/use model',
        'source':'https://www.energy.gov/documents/45zcf-greet-rev-september-2026-amended-user-manual',
        'requirements':'Section 2.4.3: production at 300 psia, modeled 700 bar/-40 C, 200-mile truck delivery and station conditioning; use prescribed model rather than silently assuming plant-gate sale',
        'feedstock_rule':'Separate approved feedstock/product allocation; non-manure negative-rate restriction applied per allocated fuel, not to the aggregate first',
    },
    '45z_liquid_fuels': {
        'scope':'Well-to-wheels transportation liquid fuel',
        'stages':_wheels,'required_stages':(*_plant,'fuel_distribution','fuel_use'),
        'CI_unit':'kg CO2e/MMBtu LHV',
        'method_model':'Applicable 45ZCF-GREET pathway/emissions table or approved determination',
        'source':'https://www.irs.gov/irb/2026-41_irb',
        'requirements':'Fuel-year version, qualified product, coproduct allocation; 2026 onward ILUC excluded; do not subtract displaced fossil fuel from pathway CI',
        'feedstock_rule':'Negative CI restricted to qualifying animal-manure fuel; separate feedstock allocation and farm history required',
    },
    '45z_rng': {
        'scope':'Well-to-wheels RNG for transportation',
        'stages':_wheels,'required_stages':(*_plant,'fuel_distribution','refueling','fuel_use'),
        'CI_unit':'kg CO2e/MMBtu LHV',
        'method_model':'Applicable 45ZCF-GREET specific RNG pathway',
        'source':'https://www.energy.gov/documents/45zcf-greet-rev-september-2026-amended-user-manual',
        'requirements':'Pipeline/vehicle conditioning and losses; post-2025 dairy/swine and farm-specific prior manure management; generic all-manure pathway is not a substitute',
        'feedstock_rule':'Mixed feed requires approved product allocation; wet-feed manure share alone does not establish approved CI',
    },
    'rfs_liquid_fuels': {
        'scope':'EPA full fuel lifecycle, including significant indirect effects',
        'stages':(*_wheels,'land_use_change'),
        'required_stages':(*_plant,'fuel_distribution','fuel_use','land_use_change'),
        'CI_unit':'g CO2e/MJ LHV',
        'method_model':'EPA-approved feedstock/process/fuel pathway analysis',
        'source':'https://www.epa.gov/renewable-fuel-standard/lifecycle-analysis-greenhouse-gas-emissions-under-renewable-fuel-standard',
        'requirements':'D3/D7/D5 etc are approval/category determinations; an LCA result does not automatically generate RINs or prove cellulosic fraction',
    },
    'rfs_rng': {
        'scope':'EPA full RNG lifecycle through transportation use',
        'stages':(*_wheels,'land_use_change'),
        'required_stages':(*_plant,'fuel_distribution','refueling','fuel_use','land_use_change'),
        'CI_unit':'g CO2e/MJ LHV',
        'method_model':'EPA-approved biogas/CNG/LNG pathway',
        'source':'https://www.epa.gov/renewable-fuel-standard/what-fuel-pathway',
        'requirements':'Feedstock-specific D3/D5 eligibility; transport use/chain of custody; indirect-effect stage may be explicitly zero only under approved waste pathway',
    },
    'ca_lcfs': {
        'scope':'Well-to-wheels for the California fuel application',
        'stages':(*_wheels,'land_use_change'),
        'required_stages':(*_plant,'fuel_distribution','fuel_use','land_use_change'),
        'CI_unit':'g CO2e/MJ LHV',
        'method_model':'CARB-approved CA-GREET/calculator, pathway and application-specific EER',
        'source':'https://ww2.arb.ca.gov/resources/documents/apply-lcfs-fuel-pathway',
        'requirements':'Destination, pipeline/truck distance, refueling, methane loss, EER and approved manure baseline; benchmark/EER credit calculation is outside pathway LCA',
    },
    'or_cfp': {
        'scope':'Well-to-wheels for Oregon fuel use',
        'stages':(*_wheels,'land_use_change'),
        'required_stages':(*_plant,'fuel_distribution','fuel_use','land_use_change'),
        'CI_unit':'g CO2e/MJ LHV',
        'method_model':'Oregon DEQ-approved pathway/calculator and EER',
        'source':'https://www.oregon.gov/deq/ghgp/cfp/pages/cfp-overview.aspx',
        'requirements':'Jurisdiction-specific approved rules; do not substitute California benchmark or model version automatically',
    },
    'wa_cfs': {
        'scope':'Well-to-wheels for Washington fuel use',
        'stages':(*_wheels,'land_use_change'),
        'required_stages':(*_plant,'fuel_distribution','fuel_use','land_use_change'),
        'CI_unit':'g CO2e/MJ LHV',
        'method_model':'Washington Ecology-approved pathway/calculator and EER',
        'source':'https://ecology.wa.gov/air-climate/reducing-greenhouse-gas-emissions/clean-fuel-standard',
        'requirements':'Destination-specific pathway and approved coproduct/counterfactual treatment',
    },
    'nm_ctfp': {
        'scope':'Well-to-wheels for New Mexico transportation fuel',
        'stages':(*_wheels,'land_use_change'),
        'required_stages':(*_plant,'fuel_distribution','fuel_use','land_use_change'),
        'CI_unit':'g CO2e/MJ LHV',
        'method_model':'Applicable New Mexico approved pathway/calculator and EER',
        'source':'https://www.env.nm.gov/clean-transportation-fuel-program/',
        'requirements':'Confirm effective reporting rules and pathway; no eligibility inferred from broad program description',
    },
    '45q_geological_storage': {
        'scope':'Captured qualified CO2 through transport, injection and secure storage/MRV',
        'stages':('utilities','materials','process_emissions','waste_treatment','capture','co2_transport','co2_storage'),
        'required_stages':('capture','co2_transport','co2_storage'),
        'CI_unit':None,
        'method_model':'Qualified tonnes securely stored; not a universal fuel-CI threshold',
        'source':'https://www.law.cornell.edu/cfr/text/26/1.45Q-3',
        'requirements':'Metered qualified captured/stored tonnes, leakage/MRV and credit rules; optional environmental LCA does not replace qualified-tonnage determination',
    },
    '45q_utilization': {
        'scope':'Project-specific utilization lifecycle versus approved reference system',
        'stages':(*_wheels,'product_displacement','land_use_change','application','carbon_storage'),
        'required_stages':('capture','co2_transport','application'),
        'CI_unit':None,
        'method_model':'IRS-approved ISO 14040/14044 utilization LCA',
        'source':'https://www.irs.gov/irb/2024-34_IRB',
        'requirements':'Approved reference system and net permanently isolated/displaced CO2; not simply captured mass times an assumed removal factor',
    },
    'verified_carbon_removal': {
        'scope':'Project and baseline through verified durable storage, including reversals',
        'stages':(*_policy_gate,'application','carbon_storage','fuel_distribution'),
        'required_stages':(*_plant,'application','carbon_storage'),
        'CI_unit':None,
        'method_model':'Selected carbon-removal methodology, additionality/permanence and third-party verification',
        'source':'https://puro.earth/methodologies',
        'requirements':'Char burned as fuel cannot simultaneously be durable carbon removal; sale price or tax credit does not establish physical storage',
    },
}

# These functions are financial helpers in deploy/_incentives.py. Mapping a
# boundary does not enable a credit, change eligibility, or alter its TEA years.
incentive_boundary_dict = {
    'section45v_support':('45v_hydrogen',),
    'section45z_support':('45z_liquid_fuels',),
    'section45z_gaseous_support':('45z_hydrogen','45z_rng'),
    'rin_support':('rfs_liquid_fuels',),
    'rng_rin_support':('rfs_rng',),
    'clean_fuel_support':('ca_lcfs','or_cfp','wa_cfs','nm_ctfp'),
    'section45q_support':('45q_geological_storage','45q_utilization'),
    'verified_carbon_support':('verified_carbon_removal',),
    'capital_grant':(), 'investment_credit':(), 'set_financing':(),
    'production_support':(),
}


def boundary_case(name):
    """Return an independent boundary case without changing process settings."""
    from copy import deepcopy
    if name not in gwp_boundary_dict:raise KeyError('Unknown LCA boundary: '+name)
    return deepcopy(gwp_boundary_dict[name])


def create_qsdsan_lca(system, inventory, *, boundary='htl_reference', lifetime,
                     complete_stages, method, factor_overrides=None, ID=None):
    """Build native stream items and callable utility/other items in qs.LCA.

    Material records contain factor, stage, linked_stream (a SanStream), and
    optional flow_getter/functional_unit. A component getter returns activity
    units/hour, e.g. kg COD/hour, not the whole wastewater mass.
    Nonstream records contain quantity as an annual scalar or callable.
    Native-utility records set native_utility to electricity, steam or cooling;
    their quantities are read directly from system utility methods, not snapshots.
    One linked impact item per stream; construct separate systems for cases
    requiring different factors on the same material stream.
    """
    profile=boundary_case(boundary)
    if not method:raise ValueError('An explicit GWP method/version is required')
    if not isfinite(lifetime) or lifetime<=0:raise ValueError('Positive lifetime required')
    absent=set(profile['required_stages'])-set(complete_stages)
    if absent:raise ValueError('Incomplete boundary stages: '+', '.join(sorted(absent)))
    included=[];excluded=[]
    for name,record in inventory.items():
        if record['stage'] not in profile['stages']:
            excluded.append(name);continue
        key=record['factor']
        if key not in gwp_dict:raise KeyError('Unknown factor: '+key)
        included.append((name,record))
    factors=require_factors([r['factor'] for _,r in included],factor_overrides)
    import qsdsan as qs
    tag=ID or system.ID+'_'+boundary
    GWP=qs.ImpactIndicator(tag+'_GWP',alias=tag+'_GlobalWarmingPotential',
        method=method,category='environmental impact',unit='kg CO2-eq')
    quantities={};streams=set();native_utilities=set()
    def lifetime_quantity(quantity):
        def get():
            annual=quantity() if callable(quantity) else quantity
            if not isfinite(annual):raise ValueError('Nonfinite annual activity')
            return annual*lifetime
        return get
    for name,record in included:
        key=record['factor'];stream=record.get('linked_stream')
        unit=record.get('functional_unit',record.get('unit',gwp_units[key].split()[0]))
        if stream is not None:
            if not isinstance(stream,qs.SanStream):
                raise TypeError('Create material streams as qs.SanStream/WasteStream before linking LCA items')
            if stream in streams or stream.stream_impact_item is not None:
                raise ValueError('Stream already has an impact item: '+stream.ID)
            streams.add(stream)
            qs.StreamImpactItem(ID=tag+'_'+name,linked_stream=stream,
                functional_unit=unit,flow_getter=record.get('flow_getter'),
                **{GWP.ID:factors[key]})
        else:
            item=qs.ImpactItem(ID=tag+'_'+name,functional_unit=unit,**{GWP.ID:factors[key]})
            utility=record.get('native_utility')
            if utility:
                if utility in native_utilities:raise ValueError('Duplicate native utility: '+utility)
                if (utility=='electricity' and native_utilities.intersection(('electricity_import','electricity_export')) or
                    utility in ('electricity_import','electricity_export') and 'electricity' in native_utilities):
                    raise ValueError('Use either net electricity or separate import/export items')
                native_utilities.add(utility)
                if utility=='electricity':
                    quantities[item.ID]=lambda: (system.get_electricity_consumption()-system.get_electricity_production())*lifetime
                elif utility=='electricity_import':
                    quantities[item.ID]=lambda: system.get_electricity_consumption()*lifetime
                elif utility=='electricity_export':
                    quantities[item.ID]=lambda: -system.get_electricity_production()*lifetime
                elif utility=='steam':
                    quantities[item.ID]=lambda: system.get_heating_duty()/1000*lifetime
                elif utility=='cooling':
                    quantities[item.ID]=lambda: system.get_cooling_duty()/1000*lifetime
                else:raise ValueError('Unknown native utility: '+utility)
            else:quantities[item.ID]=lifetime_quantity(record['quantity'])
    # Native LCA accounts for stream flows using uptime and for utilities using
    # their lifetime callable quantities. Annual utility methods already include
    # operating hours: no second multiplication by uptime or operating hours.
    # https://qsdsan.readthedocs.io/en/latest/api/LCA.html
    lca=qs.LCA(system=system,lifetime=lifetime,indicators=(GWP,),
        simulate_system=False,uptime_ratio=system.operating_hours/(365*24),
        **quantities)
    for stream in streams:
        if stream not in lca.lca_streams:lca.lca_streams.append(stream)
    audit=dict(boundary=boundary,profile=profile,method=method,
        included_activities=[name for name,_ in included],excluded_activities=excluded,
        stream_items=[stream.ID for stream in streams],
        native_utility_items=sorted(native_utilities),
        annualized_exactly_once=True,regulatory_approval_inferred=False,
        indicator_ID=GWP.ID)
    return lca,audit


def carbon_intensity(lca, audit, *, annual_product_kg=None, annual_product_MJ_LHV=None,
                     annual_wet_feed_tonnes=None, allocated_impact_fraction=1.):
    """Compute diagnostic CI only; apply program allocation/counterfactual rules separately."""
    if not 0<=allocated_impact_fraction<=1:raise ValueError('Allocation fraction must be in [0,1]')
    profile=audit['profile'];unit=profile['CI_unit']
    kg=lca.get_total_impacts(annual=True)[audit['indicator_ID']]*allocated_impact_fraction
    if unit=='kg CO2e/kg H2':denominator=annual_product_kg;scale=1.
    elif unit=='g CO2e/MJ LHV':denominator=annual_product_MJ_LHV;scale=1000.
    elif unit=='kg CO2e/MMBtu LHV':denominator=annual_product_MJ_LHV;scale=1055.05585262
    elif unit=='kg CO2e/tonne wet feed':denominator=annual_wet_feed_tonnes;scale=1.
    else:raise ValueError('This incentive requires verified tonnes/removal or a project-specific LCA, not a generic fuel CI')
    if denominator is None or not isfinite(denominator) or denominator<=0:
        raise ValueError('Positive annual product/feed denominator required')
    # CI[g/MJ]=annual_kgCO2e*1000/annual_MJ_LHV.
    # CI[kg/MMBtu]=annual_kgCO2e*1055.05585262/annual_MJ_LHV.
    # https://www.nist.gov/pml/special-publication-811
    return dict(value=kg*scale/denominator,unit=unit,boundary=audit['boundary'],
        approved_for_incentives=False,
        note='Diagnostic only; no automatic manure floor, coproduct allocation, pathway approval or credit eligibility')


# Existing alternative-module annual inventory keys. None denotes a required
# route/composition choice, not a zero factor. These bindings are not applied
# automatically to existing system constructors or incentive cash flows.
gwp_inventory_bindings = {
    'feedstock_kg':'feedstock',
    'feed_transport_tkm':'trans_feedstock',
    'electricity_import_kwh':'electricity',
    'electricity_export_kwh':'electricity_displaced',
    'heat_import_mj':'steam',
    'heat_export_mj':'heat_displaced',
    'cooling_mj':'cooling',
    'water_kg':'process_water',
    'natural_gas_kg':'natural_gas_supply',  # Explicit fossil_co2_kg carries combustion.
    'diesel_l':'diesel_total_L',
    'methane_kg':'biogenic_methane',
    'methane_emission_kg':None,  # Stack fossil/biogenic methane split must be identified.
    'n2o_kg':'n2o',
    'fossil_co2_kg':'fossil_co2',
    'biogenic_co2_kg':'biogenic_co2',
    'ammonia_kg':'ammonia_indirect',
    'nitrogen_gas_kg':'nitrogen_gas',
    'residue_kg':'solid_disposal',  # Override for ash/digestate/compost rejects.
    'liquid_kg':'wastewater_mass',  # Derive from selected COD or volume treatment basis.
    'catalyst_kg':'htg_catalyst',
    'adsorbent_kg':'adsorbent_blend',
    'hydrogen_PSA_adsorbent_kg':'PSA_adsorbent',
    'methane_PSA_adsorbent_kg':'methane_PSA_adsorbent',
    'TSA_adsorbent_kg':'TSA_adsorbent',
    'membrane_m2':'gas_membrane',
    'guard_media_kg':'sulfur_guard_media',
    'stabilizer_catalyst_kg':'stabilizer_catalyst',
    'hydrotreater_catalyst_kg':'HTcatalyst',
    'hydrocracker_catalyst_kg':'HCcatalyst',
    'cooling_chemicals_kg':'cooling_chemicals',
    'boiler_chemicals_kg':'boiler_chemicals',
    'sulfiding_agent_kg':'dimethyl_sulfide',
    'scrubber_lime_kg':'lime',
    'hydrogen_catalyst_basis_kg_H2':'hydrogen_catalyst_basis_H2',
    'hydrogen_plant_catalyst_kg':'hydrogen_plant_catalyst',
    'bulking_kg':'bulking',
    'inoculum_kg':'inoculum',
}


def inventory_from_result(result, *, factor_selection=None):
    """Prepare alternative-model annual inventory for a selected boundary.

    Missing transport activity is derived from undiluted incoming waste and
    its actual configured distance, not from slurry after dilution/drying.
    AD marketable digestate uses the net direct-use case on dry cake mass.
    Other product delivery, fuel use, fertilizer substitution, manure
    counterfactuals and storage require explicit records.
    Rebuild snapshot-based Result objects after changing the process.
    """
    quantities=dict(result.inventory_annual)
    units=getattr(result,'process_units',None) or {}
    if (quantities.get('hydrogen_catalyst_basis_kg_H2', 0.)
            and 'hydrogen_catalyst_basis_kg_H2' not in (factor_selection or {})):
        streams = getattr(result, 'native_streams', {})
        if all(name in streams for name in ('reformer_offgas', 'natural_gas')):
            # PNNL-24176 Table A.1 replacement rate already annualizes the three-year fill.
            # Replacement kg/year=(1.8/11753)*combined reformer-feed CH4 kg/h*hours/year.
            # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-24176.pdf
            methane = sum(float(streams[name].imass['CH4'])
                          for name in ('reformer_offgas', 'natural_gas'))
            if not isfinite(methane) or methane < 0:
                raise ValueError('Hydrogen-plant methane feed must be finite and nonnegative')
            quantities.pop('hydrogen_catalyst_basis_kg_H2')
            quantities['hydrogen_plant_catalyst_kg'] = methane * (1.8/11753.) * result.hours
    if ('adsorbent_kg' in quantities and 'product_dryer' in units
            and 'adsorbent_kg' not in (factor_selection or {})):
        # HTG annual replacement: one PSA bed inventory/year; TSA inventory/5 years.
        # Separate media preserve the native total while applying each recipe's CF.
        def bed_inventory(name,key):
            unit=units.get(name)
            return float(unit.design_results.get(key,0.)) if unit is not None else 0.
        media=dict(hydrogen_PSA_adsorbent_kg=bed_inventory('hydrogen_PSA','Adsorbent inventory kg'),
            methane_PSA_adsorbent_kg=bed_inventory('nitrogen_rejection','Adsorbent inventory kg'),
            TSA_adsorbent_kg=bed_inventory('product_dryer','TSA adsorbent inventory kg')/5.)
        original=float(quantities['adsorbent_kg'])
        if any(not isfinite(v) or v<0 for v in media.values()):
            raise ValueError('HTG media replacement masses must be finite and nonnegative')
        if abs(sum(media.values())-original)>max(1e-6,abs(original)*1e-8):
            raise ValueError('Native PSA/TSA inventories differ from the annual replacement snapshot')
        quantities.pop('adsorbent_kg')
        quantities.update(media)
    quantities.setdefault('feedstock_kg',result.capacity_tpd*1000/24*result.hours)
    if 'feed_transport_tkm' not in quantities:
        transport=result.design.get('feedstock_transport',{})
        distance=transport.get('distance_km',result.economics.feedstock_transport_distance_km)
        quantities['feed_transport_tkm']=quantities['feedstock_kg']/1000*distance
    bindings=dict(gwp_inventory_bindings,**(factor_selection or {}))
    records={}
    for name,quantity in quantities.items():
        # SO2 remains an air-emission inventory; GWP linkage accepts an explicit method-specific factor.
        if name=='sulfur_dioxide_kg' and name not in bindings:continue
        if not quantity:continue
        key=bindings.get(name)
        if key is None:raise ValueError('Explicit factor/material choice required for '+name)
        if key not in gwp_dict:raise KeyError('Unknown GWP factor '+key)
        group=gwp_groups[key]
        stage=('feedstock' if name=='feedstock_kg' else
               'transport_in' if name=='feed_transport_tkm' else
               'process_emissions' if group=='Direct emissions' else
               'waste_treatment' if group=='Waste treatment' else
               'materials' if group in ('Catalysts and purification media','Chemicals and biological inputs') else
               'utilities')
        record=dict(factor=key,quantity=quantity,stage=stage,
                    unit=gwp_units[key].split()[0])
        utility={'electricity_import_kwh':'electricity_import',
                 'electricity_export_kwh':'electricity_export',
                 'heat_import_mj':'steam','cooling_mj':'cooling'}.get(name)
        if utility:record['native_utility']=utility
        stream_names={'feedstock_kg':'feedstock','natural_gas_kg':'natural_gas',
                      'liquid_kg':'wastewater','sulfiding_agent_kg':'sulfiding_agent',
                      'scrubber_lime_kg':'scrubber_lime',
                      'bulking_kg':'bulking_agent','inoculum_kg':'inoculum'}
        stream=getattr(result,'native_streams',{}).get(stream_names.get(name,''))
        if stream is not None and hasattr(stream,'stream_impact_item'):
            if abs(stream.F_mass*result.hours-quantity)<=max(1e-6,abs(quantity)*1e-8):
                record['linked_stream']=stream
        records[name]=record
    if result.technology in ('AD-chp', 'AD-rng'):
        # S1 raw-digestate net use transferred to marketable separated cake dry matter.
        # Net use includes 10-km delivery, application and fertilizer replacement.
        # https://doi.org/10.1016/j.scitotenv.2021.152764
        cake = result.streams_kg_h['digestate_cake']
        dry_kg_year = cake['DryMatter'] * result.feedstock.marketable_fraction * result.hours
        if dry_kg_year:
            records['digestate_direct_use'] = dict(
                factor='digestate_direct_use_net', quantity=dry_kg_year,
                stage='product_displacement', unit='kg',
                scope='Net digestate use: delivery, application and fertilizer replacement',
                basis='Raw-digestate S1 proxy transferred to marketable cake dry matter')
    return records
