
import os
import pandas as pd
import numpy as np
from exposan.biogenic_refinery_context.models import create_model
from exposan.biogenic_refinery_context import results_path

# File configuration
INPUT_EXCEL = 'Flow + Biosolids Combined Data (Major-Facilities).xlsx'
SHEET_NAME = 'Combined Sheet (Major-Only)'
TONS_COL = 'Amount of Biosolids Generated'

# Define all the columns we need
columns_to_keep = [
    'NPDES ID2',
    TONS_COL,
    'All PSRP',
    'All Other',
    'All PFRP',
    'All PTO'
]

# Load input Excel
this_dir = os.path.dirname(__file__)
input_path = os.path.join(this_dir, INPUT_EXCEL)
df = pd.read_excel(input_path, sheet_name=SHEET_NAME)

# Keep only the necessary columns
df = df[columns_to_keep].dropna(subset=[TONS_COL])
df = df[df[TONS_COL] > 0]

results = []
mpath = os.path.join (results_path,'biosolids_contextual_scenario_results.xlsx')

writer = pd.ExcelWriter(os.path.join(results_path, 'monte_carlo_results.xlsx'))

# Create and configure model
model = create_model(model_ID='A')
system = model.system
u = system.flowsheet.unit

count = 0

N = 100  # Number of Latin Hypercube samples
samples = model.sample(N, rule='L')
model.load_samples(samples)

    
for _, row in df.iterrows():
    facility = row['NPDES ID2']
    u.A1.biosolids_generated = tpy = row[TONS_COL]
    u.A2.biosolids_generated = u.A3.biosolids_generated = u.A4.biosolids_generated = \
        u.A5.biosolids_generated = u.A6.biosolids_generated = u.A7.biosolids_generated = u.A8.biosolids_generated = tpy

    # Biosolids treatment processes reported for this facility
    management_cols = ['All PSRP', 'All Other', 'All PFRP', 'All PTO']
    management_processes = []
    for col in management_cols:
        val = row.get(col, '')
        if pd.notna(val) and val.strip() != '':
        # If the value is a string, split it
            val_str = str(val).lower()
            processes = [proc.strip() for proc in val_str.split(',') if proc.strip()]
            management_processes.extend(processes)
            # Remove duplicates
    management_processes = list({proc for proc in management_processes})
    
    AC = np.random.uniform(0.34, 0.42)  
    FC = np.random.uniform(0.025, 0.1)
    MC = np.random.uniform(.985, .995)
    VM = 1 - AC - FC
    
    if 'thickening' in management_processes:
        MC = np.random.uniform(0.94, 0.98)           #metcalf & Eddy, 2013
    if 'airdry' in management_processes:
        MC = 0.6 * MC                                 #40% reduction, Elbaz et al., 2020, Metcalf & Eddy, 2013
    if 'heatdry' in management_processes:
        MC = np.random.uniform(0.09, 0.11)           # Per 503.40 EPA, Pathogens and Vector Attraction, 2023

    # Digestion: adjust dry-basis composition for volatile solids reduction (VSR)
    VSR = None
    if 'anaerobic' in management_processes and 'aerobic' not in management_processes:
        VSR = np.random.uniform(0.38, 0.5)
    elif 'aerobic' in management_processes and 'anaerobic' not in management_processes:
        VSR = np.random.uniform(0.45, 0.5)
    elif 'anaerobic' in management_processes and 'aerobic' in management_processes:
        VSR = np.random.uniform(0.50, 0.60)

    if VSR is not None:
        # VSR = fraction of raw volatile matter REMOVED by digestion.
        # Ash and fixed carbon masses are conserved; dry-basis fractions are recomputed.
        # (Previous version treated VSR as the fraction remaining, which over-removed VM
        # and reversed the ordering of the combined-digestion case.)
        raw_tpy = tpy / (1 - VSR * VM)          # dry tons/yr of raw solids before digestion
        AC_mass = AC * raw_tpy                  # conserved
        FC_mass = FC * raw_tpy                  # conserved
        VM_mass = (1 - VSR) * VM * raw_tpy      # volatile matter remaining after digestion
        total = AC_mass + FC_mass + VM_mass     # equals tpy
        AC, FC, VM = AC_mass/total, FC_mass/total, VM_mass/total
    
    u.A1.MC = MC
    u.A1.VM_db = VM
    u.A1.AC = AC
    u.A1.FC = FC
    
    # Simulate system with updated input
    system.simulate()

    # ===== Monte Carlo sampling =====    
    model.evaluate()
    
    count += 1
    print(count)
    
    # ===== Collect detailed metrics for each facility =====   
    metric_values = {}
    for metric in model.metrics:
        for col in model.table.columns:
            if metric.name in col[-1]:  # Match just the name part
                values = model.table[col]
                break
        else:
            raise KeyError(f"Metric '{metric.name}' not found in model.table.")
        
        mean = np.mean(values)
        median = np.median(values)
        lower = np.percentile(values, 5)
        upper = np.percentile(values, 95)
        metric_values[metric.name] = (metric.units, mean, median, lower, upper)

    # Store only summarized results for each facility (units in the column headers)
    result = {'NPDES ID2': facility, 'Biosolids_tpy [dry ton biosolids/yr]': tpy}
    for name, (units, mean, median, lower, upper) in metric_values.items():
        result[f'{name} [{units}] (mean)'] = mean
        result[f'{name} [{units}] (median)'] = median
        result[f'{name} [{units}] (5th pct)'] = lower
        result[f'{name} [{units}] (95th pct)'] = upper

    results.append(result)


    # Save detailed metrics to Excel
    df_metrics = model.table
    sheetname = facility[:31]  # Max Excel sheet name length = 31
    df_metrics.to_excel(writer, sheet_name=sheetname)

writer.close()

# Save summarized results to excel
export_data_df = pd.DataFrame(results)
export_data_df.to_excel(mpath)
    

