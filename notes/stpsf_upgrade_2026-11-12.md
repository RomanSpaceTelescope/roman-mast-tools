# stpsf upgrade 2.2.0 → 2.3.1 (2026-11-12)

Written for: a graduate student who uses roman-phot and wants to know what changed in the PSF library.

## What was done

```
flow:  PyPI stpsf 2.2.0 ──pip──▶ 2.3.1 (code)
       box.com stpsf-data 2.3.0 ──tar──▶ /home/mrizzo/stpsf-data   (data, was 2.2.0)
                                      old data kept at /home/mrizzo/stpsf-data-2.2.0-backup
```

Commands sent (login node; no compute job, only a 60-line PSF smoke test):

```bash
cd /home/mrizzo/roman-mast-tools
/home/mrizzo/.conda/envs/roman-mast-tools/bin/pip install --upgrade "stpsf==2.3.1"

# data package: stpsf 2.3.1 refuses to run with data 2.2.0
mkdir -p /home/mrizzo/stpsf-data-new && cd /home/mrizzo/stpsf-data-new
curl -sSL --max-time 900 -o stpsf-data-2.3.0.tar.gz \
     "https://stsci.box.com/shared/static/6bddlzcocmty1fsvfgpxrbo2s836z90j.gz"   # 184 MB
tar -xzf stpsf-data-2.3.0.tar.gz && cat stpsf-data/version.txt                   # -> 2.3.0
mv /home/mrizzo/stpsf-data /home/mrizzo/stpsf-data-2.2.0-backup
mv stpsf-data /home/mrizzo/stpsf-data && rm -rf /home/mrizzo/stpsf-data-new

# smoke test (must source env.sh: it sets STPSF_PATH)
source ~/env.sh
python -I -u -c "import stpsf; w=stpsf.WFI(); w.filter='F106'; \
  p=w.calc_psf(fov_pixels=32, oversample=1, nlambda=3, add_distortion=False); print(p[0].data.sum())"
```

Result: `stpsf 2.3.1`, PSF computed, extensions `OVERSAMP, DET_SAMP, OVERDIST, DET_DIST`.

Note: the box.com URL in the stpsf 2.3.1 code (`kqfolg…gz`) returns HTTP 404. The versioned 2.3.0 link from the docs works.

## What changed in stpsf 2.3.x that matters here

- `add_distortion` no longer affects Roman: all WFI PSFs include distortion natively. The repo's only call (`roman_photometry.py:1019`) does not pass the argument, so no code change is needed.

## Open issue: aperture-correction disk cache is not versioned

`roman_photometry.py:896` (`_apcorr_disk_cache_path`) keys the cache on
`(filter, detector, r_pix, grid_size, image_shape, oversample, fov_pixels)`. The stpsf version is not in the key, so EE grids made with 2.2.0 will still be reused. Under `$ROMAN_APCORR_CACHE_DIR` or `~/.cache/roman-mast-tools/apcorr/`.

Not done yet (needs a decision): clear or move that cache so it is rebuilt with 2.3.1, or add the stpsf version to the key. Check `slurm/warm_cache.sbatch` as well, since it pre-fills the cache.

## Cleanup

`/home/mrizzo/stpsf-data-2.2.0-backup` (217 MB) can be deleted once the new data is confirmed in production.
