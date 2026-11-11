"""List program 1027 WFI01 L1 rows (one per exposure) to see its passes."""
import sys; sys.path.insert(0, '.')
import roman_mast
from roman_mast import _query_criteria_paginated
m = roman_mast.connect()
cols = ['fileSetName', 'optical_element', 'exposure_type', 'exposure_time', 'exposure_start_time',
        'ma_table_name', 'ma_table_number', 'nresultants', 'rcs_active', 'rcs_led', 'rcs_counts', 'rcs_bank']
try:
    r = _query_criteria_paginated(m, {'program': 1027, 'detector': 'WFI01', 'product_type': 'UNCAL'}, select_cols=cols)
except Exception as e:
    print('cols failed', e); r = _query_criteria_paginated(m, {'program': 1027, 'detector': 'WFI01', 'product_type': 'UNCAL'})
    print(r.colnames)
r.sort('exposure_start_time')
r.write('notes/work_gain/1027_wfi01_uncal.csv', format='csv', overwrite=True)
print(r.colnames, len(r))
