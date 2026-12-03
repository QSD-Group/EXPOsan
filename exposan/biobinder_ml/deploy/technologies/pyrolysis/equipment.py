# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Appendix B line items, normalized by PNNL to 2011 USD before scaling."""
from biosteam.units.decorators import cost
from .process_settings import REPORT, CEPCI_2011, CEPCI_2020

# Tag, description, published new-stream size, published units, purchase and
# installed 2011 USD, exponent, original quotation year, quotation basis.
# For installed packages the normalized installed cost is used with BM=1.
EQUIPMENT = {
 'pyrolysis': (
 ('CFB', 'Two CFB pyrolyzers, combustors, cyclones, quench and auxiliaries', 2000, 'dry t/day', 53993101,161979303,.7,2009,'installed'),
 ),
 'filtration': (
 ('F151','Ten pyrolysis oil filters',381840,'gpd',6086265,8520771,.7,2013,'bare'),
 ('S158','Filtrate screw feeder',5302,'lb/hr',35109,44777,.7,2011,'bare'),
 ),
 'heat_recovery': (
 ('E180','Steam generator, char burner exhaust',138,'ft2',13632,132694,.7,2011,'bare'),
 ('E181','BFW heater, char burner exhaust',746,'ft2',174180,679739,.7,2011,'bare'),
 # Appendix B reports zero MW for C101. Retain its cost as a throughput
 # correlation; do not divide by the printed zero or invent a motor rating.
 ('C101','Char exhaust cooling compressor, steam drive',2000,'dry t/day',3064142,3463590,.7,2011,'bare'),
 ),
 'upgrading': (
 ('P200a','Three feed pumps',128,'gpm',336524,454308,.65,2011,'bare'),
 ('R205S','Stabilizer',2060,'ft3/hr',8867286,24385037,.65,2011,'bare'),
 ('R205H','First stage hydrotreater',2060,'ft3/hr',3190320,8773379,.65,2011,'bare'),
 ('R215','Four second stage hydrotreaters',2060,'ft3/hr',20054726,55150496,.65,2011,'bare'),
 ('P210','Two sulfiding agent pumps',50,'lb/hr',11886,21308,.65,2011,'bare'),
 ('V203','Stabilizer product flash',161729,'lb/hr',58528,176608,.65,2011,'bare'),
 ('V230','Second stage three phase separator',183465,'lb/hr',2187941,3058694,.65,2011,'bare'),
 ('V232','Hydrotreated oil flash',53505,'lb/hr',509187,806459,.65,2011,'bare'),
 ('C231','Expander',688,'acfm',1172748,1309327,.65,2011,'bare'),
 ('E205','Stabilized oil cooler',25,'MMBtu/hr',131840,696838,.65,2011,'bare'),
 ('E215','First feed-product exchanger',27.70,'MMBtu/hr',287244,963185,.65,2011,'bare'),
 ('E221','Second feed-product exchanger',51.72,'MMBtu/hr',1211822,3197431,.65,2011,'bare'),
 ('E228','HT oil product heat recovery',32.08,'MMBtu/hr',140842,907673,.65,2011,'bare'),
 ('E229','HT oil product cooler',21.51,'MMBtu/hr',240326,928347,.65,2011,'bare'),
 ('E294','PSA feed heater',3.03,'MMBtu/hr',28779,67451,.65,2011,'bare'),
 ('E298','Blowdown cooler',1.27,'MMBtu/hr',19342,72003,.65,2011,'bare'),
 ('H222','Startup fired heater',8.62,'MMBtu/hr',401292,455831,.65,2011,'bare'),
 ('E227','Air cooler',40,'MMBtu/hr',331935,429479,.65,2011,'bare'),
 ('E293','Light column feed heater',4,'MMBtu/hr',19875,153059,.65,2011,'bare'),
 ('E2900','Light column reboiler',3,'MMBtu/hr',32559,94816,.65,2011,'bare'),
 ('E2901','Light column condenser',2,'MMBtu/hr',27727,92555,.65,2011,'bare'),
 ('T290','Light column',53350,'lb/hr',224987,328219,.65,2011,'bare'),
 ('V290','Light column reflux drum',58,'gpm',20135,85572,.65,2011,'bare'),
 ('P206','Three stabilized product pumps',258,'gpm',425797,591858,.65,2011,'bare'),
 ('V222','Hydrotreater PSA',53172,'lb/hr',1350900,4052701,.65,2013,'installed'),
 ('C251','PSA offgas compressor',1,'MW',1486379,1662885,.65,2011,'bare'),
 ('C208','Stabilizer gas compressor',4,'MW',2109092,2297626,.65,2011,'bare'),
 ('C252','Makeup hydrogen compressor',2,'MW',1468256,1600481,.65,2011,'bare'),
 ('C254','Hydrogen recycle compressor',4,'MW',1862169,2037400,.65,2011,'bare'),
 ),
 'finishing': (
 ('T310','Naphtha splitter',49674,'lb/hr',326253,567287,.65,2011,'bare'),
 ('T320','Product splitter',38001,'lb/hr',496474,829438,.65,2011,'bare'),
 ('E3100','Naphtha reboiler',9.40,'MMBtu/hr',59120,146038,.65,2011,'bare'),
 ('E3200','Product fired reboiler',14,'MMBtu/hr',423991,546948,.65,2011,'bare'),
 ('E3101','Naphtha air condenser',10.24,'MMBtu/hr',261859,382314,.65,2011,'bare'),
 ('E3201','Product air condenser',13.52,'MMBtu/hr',208481,289788,.65,2011,'bare'),
 ('V310','Naphtha reflux drum',83,'gpm',29587,146808,.65,2011,'bare'),
 ('V320','Product reflux drum',16,'gpm',15743,105813,.65,2011,'bare'),
 ('P332','Two naphtha bottom pumps',16,'gpm',11470,30890,.65,2011,'bare'),
 ('P333','Two product bottom pumps',16,'gpm',11674,53242,.65,2011,'bare'),
 ('E315','Gasoline product cooler',1,'MMBtu/hr',68436,89127,.65,2011,'bare'),
 ('E325','Diesel product cooler',2.98,'MMBtu/hr',185527,254726,.65,2011,'bare'),
 ),
 'hydrocracking': (
 ('HCK','Hydrocracker with heater, exchangers, flashes and compressor',551,'bpd',5021074,15063222,.65,2005,'installed'),
 ),
 'hydrogen': (
 ('SMR','Steam reformer, shift, PSA and associated OSBL',44.5,'MMscfd H2',36012778.46,69144535,.65,2007,'installed'),
 ),
 'balance_of_plant': (
 ('CTW','Field erected cooling tower with pumps',4902,'gpm',162449,255045,.78,2011,'installed'),
 ('AIR','Plant air compressor',2000,'dry t/day',47934,143803,.34,2002,'bare'),
 ('DUMP','Hydraulic truck dump and scale',2000,'dry t/day',120298,360893,.6,1998,'bare'),
 ('FWP','Firewater pump',2000,'dry t/day',27883,83650,.79,1997,'bare'),
 ('DP','Diesel pump',2000,'dry t/day',9244,27732,.79,1997,'bare'),
 ('IAD','Instrument air dryer',2000,'dry t/day',12361,37083,.6,2002,'bare'),
 ('AIRV','Plant air receiver',2000,'dry t/day',10368,31105,.72,2002,'bare'),
 ('FWT','Firewater storage',2000,'dry t/day',251707,755121,.51,1997,'bare'),
 ),
 'oil_storage': (
 ('OILT','Pyrolysis oil storage',1056846,'gal',589084,1767252,.65,2005,'bare'),
 ),
 'product_storage': (
 ('GAST','Gasoline storage',577518,'gal',410635,1231905,.65,2005,'bare'),
 ('DIST','Diesel storage',528283,'gal',387527,1162581,.65,2005,'bare'),
 ('SULT','Sulfiding agent storage',167,'gpd',68152,169036,.65,2011,'bare'),
 ),
}

UNIT_MAP = {'dry t/day':'ton/day', 'gpd':'gal/day', 'gpm':'gal/min',
            'ft3/hr':'ft3/hr', 'lb/hr':'lb/hr', 'acfm':'ft3/min',
            'MMBtu/hr':'MMBtu/hr', 'MW':'MW', 'ft2':'ft2', 'bpd':'bbl/day',
            'MMscfd H2':'m3/day', 'gal':'gal'}


def equipment_costs(group):
    """Attach each Appendix B line to one process unit using native decorators."""
    def decorate(cls):
        cls.appendix_group = group
        cls.appendix_items = EQUIPMENT[group]
        cls._units = dict(getattr(cls, '_units', {}))
        for tag,name,size,units,purchase,installed,n,year,kind in EQUIPMENT[group]:
            # A normalized package is already installed; multiplying by its
            # displayed installation factor would charge installation twice.
            amount = installed if kind == 'installed' else purchase
            bm = 1. if kind == 'installed' else installed/purchase
            cls._units[tag] = UNIT_MAP[units]
            cls = cost(tag, ID=tag+' '+name, S=size, units=UNIT_MAP[units],
                       cost=amount, CE=CEPCI_2011, n=n, BM=bm)(cls)
        return cls
    return decorate


def cost_audit(unit):
    """Return individually reviewable sizing, quote years and scaling factors."""
    rows = []
    for tag,name,size,units,purchase,installed,n,year,kind in unit.appendix_items:
        actual = float(unit.design_results[tag])
        key = tag+' '+name
        rows.append(dict(tag=tag, name=name, owner=unit.ID,
            source=REPORT, locator='Appendix B, pp. 61-63',
            original_quote_year=year, original_cost_basis=kind,
            normalized_cost_year=2011, normalized_purchase_usd=purchase,
            normalized_installed_usd=installed, reference_size=size,
            size=actual, size_unit=units, scale_ratio=actual/size, exponent=n,
            reference_cepci=CEPCI_2011, target_cepci=CEPCI_2020, target_year=2020,
            installed_usd=float(unit.installed_costs[key]),
            purchase_usd=float(unit.purchase_costs[key]),
            bare_module_factor=float(unit.F_BM[key])))
    return rows


EXCLUDED_ITEMS = {
 'WWT': 'Appendix B aerobic WWT (3,215,268 installed 2011 USD): offsite disposal boundary uses QSDsan disposal mixers and Table 14 fees.',
 'Ammonia/hydrazine pumps and tanks, flare': 'Included in the Appendix B steam reformer package; no additional line-item charge.',
 'H508/R510/E513/E516/E517/V520/V530/C522': 'Included in the Appendix B hydrocracker package; no additional line-item charge.',
 'Steam drivers and condenser': 'Assigned to the steam-reformer associated-OSBL package; Appendix B has no independent base-case quotation. No additional turbine/condenser cost is added.',
}
