"""Download 1027 L1 files by fileSetName: python notes/work_gain/dl.py DEST FSN ..."""
import sys; sys.path.insert(0, '.')
import roman_mast, roman_l1_batch
m = roman_mast.connect()
for f in sys.argv[2:]:
    print(roman_l1_batch._download(m, f + '_uncal.asdf', sys.argv[1]), flush=True)
