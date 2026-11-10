"""Gaia DR3 gaia_source in a box (ESA TAP, async job). python -I gaia_field.py RA DEC W H OUT.csv"""
import io, sys, time
import requests
import pandas as pd
ra, dec, w, h = map(float, sys.argv[1:5]); out = sys.argv[5]
q = (f"SELECT source_id, ra, dec, ra_error, dec_error, pmra, pmdec, pmra_error, pmdec_error, parallax, parallax_error, "
     f"phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, ruwe, phot_variable_flag, astrometric_params_solved "
     f"FROM gaiadr3.gaia_source WHERE CONTAINS(POINT('ICRS', ra, dec), BOX('ICRS', {ra}, {dec}, {w}, {h})) = 1")
url = 'https://gea.esac.esa.int/tap-server/tap/async'
for attempt in range(5):
    try:
        r = requests.post(url, data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', PHASE='RUN', QUERY=q),
                          timeout=120, allow_redirects=False)
        job = r.headers['Location']
        while True:
            ph = requests.get(job + '/phase', timeout=60).text.strip()
            print(time.strftime('%H:%M:%S'), ph, flush=True)
            if ph in ('COMPLETED', 'ERROR', 'ABORTED'):
                break
            time.sleep(10)
        if ph != 'COMPLETED':
            raise RuntimeError(requests.get(job + '/error', timeout=60).text[:500])
        d = pd.read_csv(io.StringIO(requests.get(job + '/results/result', timeout=600).text))
        d.to_csv(out, index=False)
        print(len(d), 'rows ->', out)
        break
    except Exception as e:
        print('attempt', attempt, type(e).__name__, e, flush=True)
        time.sleep(30)
else:
    sys.exit(1)
