# Archive of p1054 zoom_color tiles (2026-11-17)

**Goal:** compress `s3-east2/mrizzo/01054/mosaics/gapfilled/zoom_color` into one archive.

**Contents:** 250,862 files, of which 250,859 are JPEG tiles (`tiles/`), plus
`index.html`, `aladin_overlay.js`, and `pixel_clarity_color.json`.

**Command (SLURM job 12970):**
```
sbatch --job-name=zip_zoom_color --time=04:00:00 --mem=4G --cpus-per-task=4 \
  --output=notes/zip_zoom_color_%j.out --wrap "cd <gapfilled> && \
  tar -cf - zoom_color | pigz -p 4 > zoom_color.tar.gz.partial || \
  tar -czf zoom_color.tar.gz.partial zoom_color; \
  mv zoom_color.tar.gz.partial zoom_color.tar.gz"
```

**Notes:**
- The original directory is kept. The archive is written under a `.partial` name and renamed only on success.
- JPEG data is already compressed, so gzip saves very little. The archive is mainly a single-file container.
- The archive is not browsable as a zoom viewer. Extract it before serving `index.html`.
