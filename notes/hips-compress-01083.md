# Compress HiPS folders under 01083

Target: `s3-east2/mrizzo/01083/mosaics/filter_*_n24/filter_*_n24_hips/` (5 folders, F062 F106 F146 F158 F213; ~37,400 files each).

Method: `tar -czf <filter>_n24_hips.tar.gz -C <filter>_n24 <filter>_n24_hips`, one per filter, run in parallel, archive written next to the folder. Originals are kept until the archives are verified.

Lessons:
- `du` over the HiPS trees takes minutes on this mount; count files with `find` instead, or run long scans in the background.
