# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Source/version register; source reproduction and engineering extensions differ."""
REFERENCES={
 'K23':dict(url='https://doi.org/10.1016/j.biteb.2023.101643',
     locator='Eqs1-26,Tables3-5',status='Literal first-order carbon networks; lignin gas inconsistency unresolved'),
 'K26':dict(url='https://doi.org/10.1016/j.biteb.2026.103077',
     supplement='https://ars.els-cdn.com/content/image/1-s2.0-S2589014X26005359-mmc1.docx',
     status='Final article abstract and experimental supplement inspected; exact holistic equations and fitted scenario parameters unavailable; implementation disabled'),
 'D17':dict(url='https://doi.org/10.3390/en10020211',
     supplement='https://mdpi-res.com/d_attachment/energies/energies-10-00211/article_deploy/energies-10-00211-s001.pdf',
     locator='Fig2,Tables1,4-6,AppendixA,SupplementTableS1',
     status='Equipment/power design source and historical BM benchmark; shared financial framework retained'),
 'F23':dict(url='https://doi.org/10.3390/su152316349',locator='§3.1',status='Food structural proxy; acid-insoluble residue not assumed pure lignin'),
 'S23':dict(url='https://doi.org/10.1016/j.watres.2023.119920',locator='Table2,primary sludge',status='Screening subtype proxy; mg/gVS converted with VS/TS=.435'),
 'G25':dict(url='https://doi.org/10.1186/s40643-025-00955-9',locator='Structural39/29/32 ratio',status='Does not establish whole-feed structural share'),
 'M23':dict(url='https://doi.org/10.3390/fermentation9060551',locator='§2.1,Table1',status='125/170/80mg/g dry manure'),
 'HHV':dict(url='https://doi.org/10.1016/S0016-2361(01)00186-7',status='Channiwala-Parikh screening HHV; not measured char calorimetry'),
 'BST':dict(url='https://biosteam.readthedocs.io/en/latest/tutorial/Inheriting_from_Unit.html',status='Installed native algorithms/versions recorded in validation artifacts'),
}
