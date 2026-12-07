'''
Quick check of the net carbon footprint updates (baseline values, no Monte Carlo).
Put this file in exposan/biogenic_refinery_context/ and run it.

Expected output (1,000 dry t/yr, ash 38%, fixed carbon 6%):
    MC 0.96  -> drying GHG 4.16, net (as reported) 3.67, net (dewatered) -0.25
    MC 0.75  -> drying GHG 0.24, net (as reported) -0.25, net (dewatered) -0.25
    MC 0.10  -> drying GHG 0.00, net (as reported) -0.49, net (dewatered) -0.49
    Annual labor = $26,094/yr, hauling distance = 100 km
'''

import warnings
warnings.filterwarnings('ignore')

from exposan.biogenic_refinery_context.models import create_model
from exposan.biogenic_refinery_context import drying_GHG_per_kg, net_GWP_per_kg

model = create_model('A')
sys = model.system
u = sys.flowsheet.unit

def set_facility(tpy, MC, AC=0.38, FC=0.06):
    for unit in (u.A1, u.A2, u.A3, u.A4, u.A5, u.A6, u.A7, u.A8):
        unit.biosolids_generated = tpy
    u.A1.MC = MC
    u.A1.AC = AC
    u.A1.FC = FC
    u.A1.VM_db = 1 - AC - FC
    sys.simulate()

for MC in (0.96, 0.75, 0.10):
    set_facility(1000, MC)
    print(f'MC {MC:.2f}  ->  '
          f'feed MC {u.A8.MC_feedstock:.3f} | '
          f'drying GHG {drying_GHG_per_kg(model):.2f} | '
          f'net (as reported) {net_GWP_per_kg(model):.2f} | '
          f'net (dewatered) {net_GWP_per_kg(model, dewatered=True):.2f}  kg CO2-eq/kg dry solids')

print(f'Annual labor = ${sys.TEA.annual_labor:,.0f}/yr, '
      f'hauling distance = {u.A11.single_truck.distance:.0f} km')
