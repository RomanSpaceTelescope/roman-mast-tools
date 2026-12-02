import sys, glob, os, asdf
RA, DEC = 250.76759258663205, 36.509679961435864
for f in sorted(glob.glob(sys.argv[1] + "/**/*wfi09*_cal.asdf", recursive=True)):
    with asdf.open(f) as af:
        r = af["roman"]; w = r["meta"]["wcs"]
        x, y = w.invert(RA, DEC, with_bounding_box=False)
        print(os.path.basename(f)[:40], r["meta"]["instrument"]["optical_element"],
              f"{float(x):8.1f} {float(y):8.1f}", r["meta"]["exposure"]["effective_exposure_time"] if "effective_exposure_time" in r["meta"]["exposure"] else "", flush=True)
